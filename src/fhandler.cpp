/*
 * This program is licensed granted by STATE UNIVERSITY OF CAMPINAS – UNICAMP (the “University”)
 * for use of HIGH PERFORMANCE COLLISION CROSS SECTION - HPCCS (“the Software”) through this website
 * https://github.com/cepid-cces/hpccs (the ”Website”).
 *
 * By downloading the Software through the Website, you (the “Licensee”) are confirming that you agree
 * that your use of the Software is subject to the academic license terms.
 *
 * For more information about HPCCS please contact: skaf@iqm.unicamp.br (Munir Skaf)
 * or leandro.zanotto@gmail.com (Leandro Zanotto).
 *
 */

/*
 * Input: config/config.in (readConfig), the table of L-J parameters of the gas and the PQR file
 * (fcoordinates).
 *
 * Corrections in this file (item numbers: see readthedocs/corrections.rst):
 * - Item 1.5: the PQR fields x y z charge radius are read from the end of the line, so the chain
 *   ID and the insertion code are optional. Before, a chain letter made the read fail and the
 *   atom kept the coordinates of the previous line, without any message. HETATM records are
 *   read, only the first model is used, and an invalid line stops the program with its number.
 * - Item 1.6: the element is identified by 4 ordered rules (identifyElement), so that ions and
 *   metals (Na, Cl, Zn, Fe, Ca) are no longer read as N, C, Z, F and C. An element that is not
 *   in the table is an error; before, the atom was left with uninitialized parameters.
 * - Item 1.7: config.in is validated and the documented defaults are applied. Only the first
 *   parameter line counts; before, the last line of the file silently replaced it.
 * - Item 1.11: elements without L-J parameters (epsilon or sigma = 0) are reported.
 */

#include <fstream>
#include <string>
#include <sstream>
#include <algorithm>
#include <headers/fhandler.hpp>
#include <headers/atomMLJ.hpp>
#include <headers/constants.hpp>
#include <headers/globals.hpp>
#include <headers/molecule.hpp>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <map>
#include <cctype>
#include <cerrno>
#include <climits>
#if defined(__INTEL_COMPILER)
#include <aligned_new>
#else
#include <new>
#endif
using namespace std;

/*
 * One ATOM/HETATM record of the PQR file (item 1.5).
 */
struct PQRAtom {
	std::string name;      // atom name (e.g. CA, OXT, NA)
	std::string residue;   // residue name (e.g. GLY, HOH)
	bool hetatm;
	double x, y, z, charge;
};

// Converts the whole string to double; false if it is not a number
static bool toDouble(const std::string &s, double &v){
	char *end;
	v = strtod(s.c_str(), &end);
	return end != s.c_str() && *end == '\0';
}

/*
 * Parses one ATOM/HETATM line of a PQR file (item 1.5).
 *
 * PQR is whitespace-separated, but the number of fields varies: the chain
 * ID is optional and there may be an insertion code. The last five fields
 * are always "x y z charge radius", so they are read from the END of the
 * line. The record name may be glued to the serial number when the serial
 * is large (e.g. "HETATM12345"); in that case every field moves one place left.
 *
 * Returns false if the line does not have the expected fields.
 */
static bool parsePQRLine(const std::string &line, PQRAtom &atom){
	std::istringstream ss(line);
	std::vector<std::string> tok;
	for (std::string t; ss >> t; ) tok.push_back(t);
	if (tok.empty()) return false;

	const std::string &rec = tok[0];
	atom.hetatm = (rec.compare(0, 6, "HETATM") == 0);
	bool glued = atom.hetatm ? rec.size() > 6 : rec.size() > 4;   // serial glued to the record
	size_t shift = glued ? 1 : 0;

	// record, serial, name, residue, resSeq + x y z charge radius
	if (tok.size() + shift < 10) return false;
	atom.name = tok[2 - shift];
	atom.residue = tok[3 - shift];

	size_t n = tok.size();
	double radius;
	return toDouble(tok[n-5], atom.x) && toDouble(tok[n-4], atom.y) &&
	       toDouble(tok[n-3], atom.z) && toDouble(tok[n-2], atom.charge) &&
	       toDouble(tok[n-1], radius);
}

// True for ATOM and HETATM records (also when glued to the serial number)
static bool isAtomRecord(const std::string &line, bool &hetatm){
	std::istringstream ss(line);
	std::string rec;
	if (!(ss >> rec)) return false;
	hetatm = (rec.compare(0, 6, "HETATM") == 0);
	if (hetatm) return true;
	if (rec == "ATOM") return true;
	// "ATOM" glued to a numeric serial (e.g. "ATOM100000")
	return rec.size() > 4 && rec.compare(0, 4, "ATOM") == 0 &&
	       rec.find_first_not_of("0123456789", 4) == std::string::npos;
}

// Keeps only the letters of a name ("HG1" -> "HG", "Na+" -> "Na", "H5'" -> "H")
static std::string lettersOnly(const std::string &s){
	std::string out;
	for (char c : s) if (std::isalpha((unsigned char)c)) out += c;
	return out;
}

static std::string toUpper(std::string s){
	for (char &c : s) c = std::toupper((unsigned char)c);
	return s;
}

// Element symbol in canonical form: first letter upper case, the rest lower case
static std::string canonical(const std::string &s){
	std::string out = s;
	for (size_t k = 0; k < out.size(); k++)
		out[k] = (k == 0) ? std::toupper((unsigned char)out[k]) : std::tolower((unsigned char)out[k]);
	return out;
}

/*
 * Identifies the chemical element of an atom from its PQR atom name and
 * residue name (item 1.6). PQR files have no element column, so the rules
 * below are applied in order:
 *
 *  1. Mixed case written explicitly ("Na", "Cl", "Fe", "Na+"): the first two
 *     letters are the element (AMBER/H++ style).
 *  2. Atom name equal to the residue name ("NA NA", "CL CL", "CA CA", "K K"):
 *     an ion; the whole name is the element.
 *  3. HETATM whose name starts with CL, BR, FE, ZN, MG, MN, CU or SE
 *     (e.g. FE in a heme, CL1 in a ligand): two-letter element. CD, CO, NI and
 *     HG are left out on purpose: in modified residues they are usually
 *     carbon, nitrogen or hydrogen names (e.g. CD1).
 *  4. Otherwise the first letter (biomolecule convention: CA = C-alpha,
 *     HG = H-gamma, OD1 = O, SG = S).
 *
 * Returns the element in canonical form, or "" if the name has no letters.
 * The caller checks that the element exists in the parameter table.
 */
static std::string identifyElement(const std::string &name, const std::string &residue, bool hetatm,
                                   const std::map<std::string, int> &table){
	std::string letters = lettersOnly(name);
	if (letters.empty()) return "";

	// 1. explicit mixed case
	if (letters.size() >= 2 && std::isupper((unsigned char)letters[0]) && std::islower((unsigned char)letters[1])){
		std::string el = canonical(letters.substr(0, 2));
		if (table.count(el)) return el;
	}

	std::string up = toUpper(letters);

	// 2. ion: atom name equal to residue name
	if (up == toUpper(lettersOnly(residue))){
		std::string el = canonical(up);
		if (table.count(el)) return el;
	}

	// 3. two-letter elements common in HETATM ligands and cofactors
	if (hetatm && up.size() >= 2){
		static const char *twoLetter[] = {"CL", "BR", "FE", "ZN", "MG", "MN", "CU", "SE"};
		std::string first2 = up.substr(0, 2);
		for (const char *el : twoLetter)
			if (first2 == el) return canonical(first2);
	}

	// 4. first letter
	return canonical(up.substr(0, 1));
}

/*
 * Strict number parsing: the whole token must be a number ("10", "298.0").
 * "10abc", "1e" or "" are rejected. Integers must fit in an int.
 */
static bool parseIntStrict(const std::string &s, int &value){
	if (s.empty()) return false;
	char *end = nullptr;
	errno = 0;
	long v = std::strtol(s.c_str(), &end, 10);
	if (*end != '\0' || errno == ERANGE || v < INT_MIN || v > INT_MAX) return false;
	value = static_cast<int>(v);
	return true;
}

static bool parseDoubleStrict(const std::string &s, double &value){
	if (s.empty()) return false;
	char *end = nullptr;
	errno = 0;
	double v = std::strtod(s.c_str(), &end);
	if (*end != '\0' || errno == ERANGE || !std::isfinite(v)) return false;
	value = v;
	return true;
}

/*
 * Reads config/config.in (item 1.7). The parameters are the first non-empty line that does
 * not start with '#', with the fields separated by tabs or spaces:
 *
 *   1 conformations  2 itn  3 inp  4 imp  5 ipr  6 temperature (K)  7 gas (1 = He, 2 = N2)
 *   8 N2 model (optional, item 1.9): 0 = MOBCAL (default), 1 = consistent potential with
 *     kT = 500 K, 2 = consistent potential with kT = k * temperature. Only used with gas 2.
 *   9 L-J cutoff in A (optional, item P4): 0 = exact sum over every atom (default); > 0 sums
 *     exactly the atoms within this distance and replaces distant groups of atoms by
 *     multipoles (octree, see molframe.hpp).
 *
 * Defaults documented in the README, applied when a field is missing or below 1:
 *   conformations 1, itn 10, inp 20, imp 500; ipr 1000 if missing or negative (0 is valid);
 *   temperature 300 K if missing. A temperature <= 0 written in the file is an error, and gas
 *   has no default: it must be given (its value is validated in main).
 * The effective values are printed. Returns false, after printing the reason, on error.
 */
bool readConfig(const char *path, int &numberOfConformations){
	ifstream in(path);
	if (!in.is_open()){
		cerr << "Error: cannot open " << path << " (it must contain one line: conformations itn inp imp ipr temperature gas)\n";
		return false;
	}
	std::vector<std::string> tok;
	std::string line;
	int lineNo = 0, paramLine = 0, extraLines = 0;
	while (getline(in, line)){
		lineNo++;
		std::istringstream ss(line);
		std::string first;
		if (!(ss >> first) || first[0] == '#') continue;      // blank line or comment
		if (paramLine){ extraLines++; continue; }
		paramLine = lineNo;
		tok.push_back(first);
		for (std::string t; ss >> t; ) tok.push_back(t);
	}
	if (!paramLine){
		cerr << "Error: " << path << " has no parameter line (expected: conformations itn inp imp ipr temperature gas)\n";
		return false;
	}

	static const char *names[7] = {"conformations", "itn", "inp", "imp", "ipr", "temperature", "gas"};
	std::vector<std::string> defaults;     // fields that received the default value
	int iv[7] = {0, 0, 0, 0, 0, 0, 0};
	double tval = 0.0;
	bool present[7];
	for (int k = 0; k < 7; k++){
		present[k] = k < (int)tok.size();
		if (!present[k]) continue;
		bool ok = (k == 5) ? parseDoubleStrict(tok[k], tval) : parseIntStrict(tok[k], iv[k]);
		if (!ok){
			cerr << "Error: " << path << " line " << paramLine << ": field " << (k + 1) << " (" << names[k]
			     << ") is not a valid " << ((k == 5) ? "number" : "integer") << ": \"" << tok[k] << "\"\n";
			return false;
		}
	}

	// fields 1-4: default when missing or < 1
	static const int def[4] = {1, 10, 20, 500};
	for (int k = 0; k < 4; k++){
		if (!present[k] || iv[k] < 1){
			defaults.push_back(std::string(names[k]) + (present[k] ? " (was " + tok[k] + ")" : " (missing)"));
			iv[k] = def[k];
		}
	}
	// field 5: ipr = 0 is valid (unrotated configuration)
	if (!present[4] || iv[4] < 0){
		defaults.push_back(std::string("ipr") + (present[4] ? " (was " + tok[4] + ")" : " (missing)"));
		iv[4] = 1000;
	}
	// field 6: temperature
	if (!present[5]){
		defaults.push_back("temperature (missing)");
		tval = 300.0;
	} else if (tval <= 0.0){
		cerr << "Error: " << path << " line " << paramLine << ": temperature must be > 0 K, got " << tok[5] << "\n";
		return false;
	}
	// field 7: gas has no default
	if (!present[6]){
		cerr << "Error: " << path << " line " << paramLine << ": field 7 (gas) is missing; use 1 for He or 2 for N2\n";
		return false;
	}

	numberOfConformations = iv[0];
	itn = iv[1]; inp = iv[2]; imp = iv[3]; ipr = iv[4];
	temperature = tval;
	gas = iv[6];

	cout << "Parameters (" << path << "): conformations = " << numberOfConformations
	     << ", itn = " << itn << ", inp = " << inp << ", imp = " << imp << ", ipr = " << ipr
	     << ", temperature = " << temperature << " K, gas = " << gas << "\n";
	if (!defaults.empty()){
		cout << "Default value used for:";
		for (size_t k = 0; k < defaults.size(); k++) cout << (k ? ", " : " ") << defaults[k];
		cout << "\n";
	}
	// field 8 (optional): N2 orientation model, item 1.9
	n2model = 0;
	if (tok.size() > 7){
		if (!parseIntStrict(tok[7], n2model) || n2model < 0 || n2model > 2){
			cerr << "Error: " << path << " line " << paramLine << ": field 8 (N2 model) must be 0, 1 or 2, got \"" << tok[7] << "\"\n";
			return false;
		}
		if (gas != 2 && n2model != 0)
			cerr << "Warning: field 8 (N2 model) = " << n2model << " is ignored with gas = " << gas << "\n";
	}
	n2xkT = ((n2model == 2) ? temperature : 500.0) * xk;
	if (gas == 2){
		static const char *n2names[3] = {"0 (MOBCAL: weighted average of the 3 orientations, kT = 500 K)",
		                                 "1 (consistent potential -kT ln[(1/3) sum exp(-V/kT)], kT = 500 K)",
		                                 "2 (consistent potential -kT ln[(1/3) sum exp(-V/kT)], kT = k*T)"};
		cout << "N2 model = " << n2names[n2model] << "\n";
	}
	// field 9 (optional): L-J cutoff in A, item P4 (its minimum is checked in setupPotentialData)
	ljcutoff = 0.0;
	if (tok.size() > 8){
		if (!parseDoubleStrict(tok[8], ljcutoff) || ljcutoff < 0.0){
			cerr << "Error: " << path << " line " << paramLine << ": field 9 (L-J cutoff, A) must be a number >= 0, got \"" << tok[8] << "\"\n";
			return false;
		}
	}
	if (tok.size() > 9)
		cerr << "Warning: " << path << " line " << paramLine << " has " << tok.size() << " fields; only the first 9 are used\n";
	if (extraLines)
		cerr << "Warning: " << path << ": " << extraLines << " more non-empty line(s) after line " << paramLine << " ignored\n";
	if (numberOfConformations > 1)
		cerr << "Warning: conformations = " << numberOfConformations << ", but only the first conformation (model) is calculated\n";
	return true;
}

int fcoordinates(const char *filename){

	/*
	 * This function will read the PQR file and fill the Atom
	 * objects creating a list with ATOMs.
	 * Status = 1 - Cant Open File (a message is printed)
	 * Status = 2 - Success the vectors are filled
	 * Status = 3 - Invalid PQR file (a message is printed)
	 * Status = 4 - Invalid or missing config/config.in (a message is printed)
	 */

	std::string string, atomName;
	ifstream infile;
	int status;
	int numberOfConformations;
	double mass, epsilon, sigma;
	unsigned int i = 0;
	m2 = 0.0;

	/*
	 * The configuration comes first, because the gas chooses the parameter table
	 * (AtomsMLJHe.csv or AtomsMLJN2.csv).
	 */

	// item 1.7: validated reading of config/config.in with the documented defaults
	if (!readConfig("config/config.in", numberOfConformations))
		return 4;

	/*
	 * Parameter table (element, mass, epsilon, sigma) for the chosen gas.
	 * Stored in a vector with an index by element symbol, so the table can
	 * have any number of lines (it used to be a fixed array of 110).
	 */
	const char *tableFile = (gas == 2) ? "config/AtomsMLJN2.csv" : "config/AtomsMLJHe.csv";
	std::vector<AtomMLJ> atomMLJ;
	std::map<std::string, int> elementIndex;

	infile.open(tableFile);
	if (!infile.is_open()){
		cerr << "Error: cannot open parameter table " << tableFile << "\n";
		return 3;
	}
	while(getline(infile,string)){
		istringstream sstream(string);
		if (!(sstream >> atomName)) continue;            // blank line
		if (!(sstream >> mass >> epsilon >> sigma)){
			cerr << "Error: invalid line in " << tableFile << ": " << string << "\n";
			infile.close();
			return 3;
		}
		AtomMLJ a;
		a.setAtomName(canonical(atomName));
		a.setMass(mass);
		a.setSigma(sigma);
		a.setEpsilon(epsilon);
		a.setEox4(4.0 * epsilon);
		a.setRo6lj(pow(sigma,6));
		a.setRo12lj(pow(sigma,12));
		a.setDro6(6.0 * a.getRo6lj());
		a.setDro12(12.0 * a.getRo12lj());
		elementIndex[canonical(atomName)] = atomMLJ.size();
		atomMLJ.push_back(a);
	}
	infile.close();


	/*
	 * Item 1.5: read the PQR file once, keeping the ATOM and HETATM records.
	 * Only the first model is used: reading stops at the first ENDMDL or at
	 * the second MODEL record, and the number of ignored models is reported.
	 */
	std::vector<PQRAtom> atoms;
	int nhetatm = 0, nwater = 0, nmodels = 0;
	bool modelDone = false;
	romax = 0.0;

	infile.open(filename);
	if (!infile.is_open()){
		cerr << "Error: cannot open PQR file " << filename << "\n";
			return 1;
	}

	unsigned long lineNumber = 0;
	while (getline(infile, string)){
		++lineNumber;
		std::istringstream ss(string);
		std::string rec;
		ss >> rec;

		if (rec == "MODEL"){
			++nmodels;
			if (nmodels > 1) modelDone = true;
			continue;
		}
		if (rec == "ENDMDL"){
			if (nmodels == 0) nmodels = 1;
			modelDone = true;
			continue;
		}

		bool het;
		if (!isAtomRecord(string, het) || modelDone) continue;

		PQRAtom atom;
		if (!parsePQRLine(string, atom)){
			cerr << "Error: invalid PQR record at line " << lineNumber << " of " << filename << ":\n"
			     << "  " << string << "\n"
			     << "Expected: ATOM/HETATM serial name residue [chain] resSeq [iCode] x y z charge radius\n"
			     << "If numeric fields are glued together (e.g. -100.123-200.456), regenerate the file\n"
			     << "with PDB2PQR using --whitespace.\n";
			infile.close();
					return 3;
		}
		if (atom.hetatm){
			++nhetatm;
			if (atom.residue == "HOH" || atom.residue == "WAT") ++nwater;
		}
		atoms.push_back(atom);
	}
	infile.close();

	if (atoms.empty()){
		cerr << "Error: no ATOM/HETATM records found in " << filename << "\n";
			return 3;
	}

	numberOfAtoms = atoms.size();
	molecule = new Molecule(numberOfAtoms);

	/*
	 * Element of each atom and its parameters (item 1.6). Atoms whose element
	 * is not in the table stop the program: before, they were left with
	 * uninitialized mass and LJ parameters.
	 */
	double totalCharge = 0.0;
	std::map<std::string, int> elementCount;
	std::vector<unsigned int> unknown;
	for (unsigned int i = 0; i < numberOfAtoms; i++){
		molecule->fx[i] = atoms[i].x;
		molecule->fy[i] = atoms[i].y;
		molecule->fz[i] = atoms[i].z;
		molecule->charge[i] = atoms[i].charge;
		totalCharge += atoms[i].charge;

		std::string el = identifyElement(atoms[i].name, atoms[i].residue, atoms[i].hetatm, elementIndex);
		std::map<std::string, int>::const_iterator it = elementIndex.find(el);
		if (it == elementIndex.end()){
			unknown.push_back(i);
			continue;
		}
		AtomMLJ &p = atomMLJ[it->second];
		molecule->xmass[i] = p.getMass();
		molecule->eox4[i] = p.getEox4();
		molecule->ro6lj[i] = p.getRo6lj();
		molecule->ro12lj[i] = p.getRo12lj();
		molecule->dro6[i] = p.getDro6();
		molecule->dro12[i] = p.getDro12();
		if (p.getSigma() > romax) romax = p.getSigma();
		elementCount[el]++;
	}

	if (!unknown.empty()){
		cerr << "Error: " << unknown.size() << " atom(s) with an element not found in " << tableFile << ":\n";
		for (size_t k = 0; k < unknown.size() && k < 10; k++){
			const PQRAtom &a = atoms[unknown[k]];
			cerr << "  atom " << (unknown[k] + 1) << ": name " << a.name << ", residue " << a.residue << "\n";
		}
		if (unknown.size() > 10) cerr << "  ... and " << (unknown.size() - 10) << " more\n";
		cerr << "Add the element to the table or rename the atoms (e.g. NA -> Na for sodium).\n";
		delete molecule;
		molecule = NULL;
		return 3;
	}

	// Summary of what was read: a quick sanity check for the user
	cout << "PQR file: " << numberOfAtoms << " atoms read (" << (numberOfAtoms - nhetatm) << " ATOM, "
	     << nhetatm << " HETATM";
	if (nwater > 0) cout << ", of which " << nwater << " water";
	cout << "), total charge = " << totalCharge << "\n";
	cout << "Elements:";
	for (std::map<std::string, int>::const_iterator it = elementCount.begin(); it != elementCount.end(); ++it)
		cout << " " << it->first << " " << it->second;
	cout << "\n";

	// Item 1.11: elements without LJ parameters for this gas interact only through their charge
	for (std::map<std::string, int>::const_iterator it = elementCount.begin(); it != elementCount.end(); ++it){
		AtomMLJ &p = atomMLJ[elementIndex[it->first]];
		if (p.getEpsilon() == 0.0 || p.getSigma() == 0.0){
			cout << "Warning: " << it->second << " atom(s) of element " << it->first
			     << " have no LJ parameters in " << tableFile
			     << " (epsilon or sigma = 0); they interact only through their charge\n";
		}
	}

	if (nmodels > 1){
		cout << "Warning: the file has " << nmodels << " models; only the first one was used ("
		     << (nmodels - 1) << " ignored)\n";
	}
	status = 2;

		if (status != 1){
		for (i = 0; i < numberOfAtoms; i++){
			fxo += molecule->fx[i] * molecule->xmass[i];
			fyo += molecule->fy[i] * molecule->xmass[i];
			fzo += molecule->fz[i] * molecule->xmass[i];
			m2 += molecule->xmass[i];
		}

		fxo /= m2;
		fyo /= m2;
		fzo /= m2;

		for (i = 0; i < numberOfAtoms; i++){
			molecule->fx[i] = (molecule->fx[i] - fxo) * 1.0e-10;
			molecule->ox[i] = molecule->fx[i];
			molecule->fy[i] = (molecule->fy[i] - fyo) * 1.0e-10;
			molecule->oy[i] = molecule->fy[i];
			molecule->fz[i] = (molecule->fz[i] - fzo) * 1.0e-10;
			molecule->oz[i] = molecule->fz[i];
		}
		}

	return status;
}


