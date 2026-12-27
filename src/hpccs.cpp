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
 * Main program: reads the input, sets the constants of the gas, runs mobil2() and writes the
 * results to the screen and to output.out.
 *
 * Corrections in this file (item numbers: see readthedocs/corrections.rst):
 * - Item 1.1: m1 (gas mass) and dipol are set after fcoordinates() has read config.in. Before,
 *   gas was still 0 at this point and the He values were always used, so the mobility in N2
 *   was calculated with the mass of He. A gas other than 1 or 2 is now an error.
 * - Items 1.8 and 1.10: the return code of mobil2() is checked. When it fails, no result is
 *   printed and output.out is not written.
 * - Items 1.3 and 1.4: the counters of lost, repeated, step-limit and not-started trajectories
 *   are reported separately.
 * - Item 1.7: the parameters used in the calculation are written to output.out.
 */

#include <fstream>
#include <headers/globals.hpp>
#include <headers/constants.hpp>
#include <headers/fhandler.hpp>
#include <headers/mobil2.hpp>
#include <iostream>
#include <iomanip>
#include <omp.h>
#include <cmath>
using namespace std;
// Usage: hpccs file.pqr (run from the repository root: config/ is read with a relative path)
int main (int argc, char **argv){

	double start = omp_get_wtime();
	int status, k;
	double percent;

	samples = 1;

	/*
	 * Read config.in, the L-J table and the PQR file, and fill the list of atoms (mass, L-J
	 * parameters, charge and coordinates). This must come before the constants below, which
	 * depend on the gas (item 1.1).
	 */
	status = fcoordinates(argv[1]);

	// 2 = success; 1 = cannot open the file; 3 = invalid PQR file; 4 = invalid config.in.
	// fcoordinates already printed the reason.
	if (status != 2){
		delete molecule;   // NULL when the file was not read
		return 1;
	}

	// Item 1.1: constants of the gas, set only now that gas has been read.
	// dipol: ion-induced dipole constant, from the polarizability of the gas (He 0.204956e-30 m3,
	// N2 1.641e-30 m3; the N2 potential uses its own value, N2_DIPOLZZ in potentialN2.cpp).
	// m1: mass of the gas in u.
	if (gas == 1){
		dipol = (0.204956e-30 / (2.0 * 4.0 * pi * xeo)) * (xe * xe);
		// Mass constants
		m1 = 4.0026;
	}
	else if (gas == 2){
		dipol = (1.641e-30 / (2.0 * 4.0 * pi * xeo)) * (xe * xe);
		// Mass constants
		m1 = 28.0134;
	}else{
		cerr << "Error: gas must be 1 (He) or 2 (N2) in config/config.in\n";
		return 1;
	}

	// Mobility constant and reduced mass (kg), with the masses of the gas (m1) and the ion (m2)
	mconst = sqrt(18.0 * pi) / 16.0;
	mconst *= sqrt(xn * 1.0e3) * sqrt((1.0 / m1) + (1.0 / m2));
	mconst *= xe / sqrt(xk);
	mconst /= dens;
	mu = ((m1 * m2) / (m1 + m2)) / (xn * 1.0e3);

    if (status == 2){
  	  for (int i = 0; i < samples; i++){

  		  // 0 = success; 1 = b2max search failed; 2 = orientation failed;
  		  // 3 = too many trajectories excluded (energy not conserved);
  		  // 4 = invalid L-J cutoff (config.in field 9);
  		  // 5 = no trajectory was deflected (no interaction with the gas)
  		  if (mobil2() != 0){
  			  cerr << "Error: mobility calculation failed, no result written\n";
  			  delete molecule;
  			  return 1;
  		  }
  		  //print out summary



  		  percent = (trajlost * 100.0) / (itn * inp * imp);

  	//	  cout << "Input file name -> " << "\t" << 	filename;
  	//	  cout << "Using a uniform charge distribution" << "\n";
  	//	  cout << "Using a calculated (non-uniform) charge distribution" << "\n";
  	//	  cout << "Using no charge - only LJ interactions" << "\n";
  	//	  cout << "Temperature" << t << "\n";
  	//	  cout << "Using Mersene Twister with seed integer" << "\n";
  	//	  cout << "Mobility calculation by MOBIL2 (trajectory method)" << "\n";
  	//	  cout << sw1 << "\t" << sw2 << "\t" << dtsf1 << "\t" << dtsf2 << "\n";
  	//	  cout << "Number of complete cycles (itn) = " << "\t" << itn << "\n";
  	//	  cout << "Number of velocity points (inp) = " << "\t" << inp << "\n";
  	//	  cout << "Number of random points (imp) = " << "\t" << imp << "\n";
  	//	  cout << "Total number of points = " << "\t" << itn * inp * imp << "\n";
  		  cout << "\n" << "=================================================" << "\n";
  		  cout << "===   Zanotto, L. et al. (2017) submitted to  ===" << "\n";
  		  cout << "===   Journal of Computational Chemistry.     ===" << "\n";
  		  cout << "=================================================" << "\n";
  		  cout << "coordinate set = " << i << "\n";
  		  cout << "Average (second order) TM mobility = " << "\t" << scientific << mob << "\n";
  		  cout << "Inverse average (second order) # TM mobility = " << "\t" << scientific << 1.0/mob << "\n";
  		  cout << "Average TM cross section = " << scientific << cs * 1.e20 << "\n";
  		  cout << "Standard deviation (percent) = " << fixed << sdevpc << "\n";
  		  cout << "Total number of Trajectories " << itn * inp * imp << "\n";
  		  cout << fixed << "Number of lost trajectories  = " << trajlost << "\t" << setprecision(2) << " = " << percent << "%" << "\n";
  		  cout << "Number of trajectories not started = " << trajnotstarted << "\n";
  		  cout << "Number of trajectories at step limit (angle = pi/2) = " << trajsteplimit << "\n";
  		  cout << "Number of trajectories repeated with smaller time step = " << trajretried << "\n";
  		  cout << "Summary" << "Program -> " << argv[1] <<  "\n";
  		  double end = omp_get_wtime();
  		  cout << "Total Time: " << (end - start) << "s";
  		 ofstream myfile;
  		 myfile.open ("output.out");

  		 myfile << "=================================================" << "\n";
  		 myfile << "===   Zanotto, L. et al. (2017) submitted to  ===" << "\n";
  		 myfile << "===   Journal of Computational Chemistry.     ===" << "\n";
  		 myfile << "=================================================" << "\n";
  		 myfile << "coordinate set = " << i << "\n";
  		 myfile << "Parameters: itn = " << itn << ", inp = " << inp << ", imp = " << imp
  		        << ", temperature = " << fixed << setprecision(2) << temperature << " K, gas = "
  		        << (gas == 1 ? "He" : "N2") << " (m1 = " << setprecision(4) << m1 << " u)";
  		 if (gas == 2) myfile << ", N2 model = " << n2model << " (kT = " << setprecision(2) << n2xkT / xk << " K)";
  		 // item P4: exact sum or cutoff + octree (config.in field 9)
  		 if (ljcutoff > 0.0) myfile << ", L-J cutoff = " << setprecision(2) << ljcutoff << " A (octree)";
  		 else myfile << ", exact potential (no cutoff)";
  		 myfile << "\n";
  		 myfile.unsetf(ios::floatfield); myfile << setprecision(6);
  		 myfile << "Average (second order) TM mobility = " << "\t" << scientific << mob << "\n";
  		 myfile << "Inverse average (second order) # TM mobility = " << "\t" << scientific << 1.0/mob << "\n";
  		 myfile << "Average TM cross section = " << scientific << cs * 1.e20 << "\n";
  		 myfile << "Standard deviation (percent) = " << fixed << sdevpc << "\n";
  		 myfile << "Total number of Trajectories " << itn * inp * imp << "\n";
  		 myfile << fixed << "Number of lost trajectories  = " << trajlost << "\t" << setprecision(2) << " = " << percent << "%" << "\n";
  		 myfile << "Number of trajectories not started = " << trajnotstarted << "\n";
  		 myfile << "Number of trajectories at step limit (angle = pi/2) = " << trajsteplimit << "\n";
  		 myfile << "Number of trajectories repeated with smaller time step = " << trajretried << "\n";
  		 myfile << "Total Time: " <<  setprecision(2) << end - start << "s";
  		 myfile.close();
  	  }
    }

    delete molecule;

    return 0;
  }



