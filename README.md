High Performance Collision Cross Section Calculation – HPCCS

Citation: Zanotto, L., Heerdt, G., Souza, P. C. T., Araujo, G. & Skaf, M. S. (in press). High Performance Collision Cross Section Calculation - HPCCS. Journal of Computational Chemistry, 2018, DOI: 10.1002/jcc.25199.

This program is licensed granted by STATE UNIVERSITY OF CAMPINAS – UNICAMP (the “University”) for use of HIGH PERFORMANCE COLLISION CROSS SECTION - HPCCS (“the Software”) through this website https://github.com/cepid-cces/hpccs (the ”Website”). By downloading the Software through the Website, you (the “Licensee”) are confirming that you agree that your use of the Software is subject to the academic license terms. For more information about HPCCS please contact: skaf@iqm.unicamp.br (Munir Skaf) or leandro.zanotto@gmail.com (Leandro Zanotto).

•	How To Compile HPCCS:
Requires CMake 3.16 or newer and a compiler with OpenMP. In the repository root run
cmake -B build
cmake --build build -j
Works with Intel and GCC compilers (GCC or Clang by default; for Intel oneAPI first run source /opt/intel/oneapi/setvars.sh, then CXX=icpx cmake -B build (setvars.sh is needed only to build: the path of libiomp5.so is stored in the executable); the classic icpc, removed from oneAPI in 2024, is also accepted). Tested with GCC 7.2, 13 and 15 and Intel icpx 2025.2. The old advice to use GCC 7.2 no longer applies: the arrays are now 64-byte aligned by the code itself (posix_memalign), whatever the compiler. Prefer a GCC newer than your CPU: an older GCC does not recognize it in -march=native and tunes for another one (on an i7-11700K, GCC 7.2 picks knl and is about 50 % slower in N2 than GCC 13 or 15; it is about 7 % faster in He only because it uses 512-bit vectors, which a recent GCC also does with -DCMAKE_CXX_FLAGS=-mprefer-vector-width=512, at the cost of N2 becoming about 35 % slower).
The default build (Release) uses -O3 -ffast-math -march=native (GCC/Clang) or -O2 -fp-model fast -xHost (Intel). If you change the flags, keep at least -fno-math-errno: without it the N2 potential is about 3 times slower (each sqrt has to keep errno). The He potential is vectorized with or without these flags.
Options (pass them to cmake -B build):
-DHPCCS_LTO=ON enables link-time optimization (-flto in GCC, -ipo in Intel). It gave no measurable gain in our tests (< 1 %) and changes the rounding, so it is off by default.
-DHPCCS_NATIVE=OFF builds a portable binary (without -march=native / -xHost).
-DHPCCS_FAST_MATH=OFF removes -ffast-math / -fp-model fast (keeps -fno-math-errno).
The executable is build/hpccs.

•	Configuration:
In HPCCS configuration file description, all parameters must be in one single line of config/config.in, separated by tabs (spaces also work). Blank lines and lines starting with # are ignored; if there is more than one parameter line, only the first one is used (a warning is printed). The program stops with an error message if config/config.in is missing, has no parameter line, or has a field that is not a number.

1. Number of Conformations (generally 1). Default value is 1 if this field uses a number < 1. Currently only the first conformation (model) of the PQR file is calculated; a warning is printed if this value is > 1.
2. Number of complete cycles for average mobility calculation in MOBIL2 (itn). Default value is 10 if this field uses a number < 1 or is not set.
3. Number of points in velocity integration in MOBIL2 (inp). Default value is 20 if this field uses a number < 1 or is not set.
4. Number of points in Monte Carlo integrations of impact parameter and orientation in MOBIL2 (imp). Default value is 500 if this field uses a number < 1 or is not set.
5. Number of rotations in average potential calculation (ipr). If ipr=0 an unrotated configuration is used. Otherwise ipr random rotations are employed. Default value is 1000 if it is negative or not set. Note: this value is read but not used by the current version.
6. Temperature in K. It must be > 0 (a value <= 0 is an error). Since the fields are read in order and the gas (field 7) is required, the temperature must always be written; the default of 300 K only applies to a line that stops after field 5, which is then rejected because the gas is missing.
7. Which gas: 1 for Helium, 2 for Nitrogen. Required; any other value is an error.
8. N2 model (optional, only used with gas 2): how the potential of the 3 N2 orientations is combined. 0 = MOBCAL (default if not set): Boltzmann-weighted average of the 3 orientations with kT = 500 K. 1 = consistent potential -kT ln[(1/3) sum exp(-V/kT)] with kT = 500 K; the force is the same as in 0 and is the exact gradient of this potential, so the energy is conserved by the model. 2 = as 1, with kT = k * temperature (field 6). Any other value is an error.
9. L-J cutoff in Angstrom (optional; 0 or not set = exact sum over every atom, the default). With a value > 0 the potential uses an octree: the atoms near the gas (every atom closer than the cutoff) are summed exactly and distant groups of atoms are replaced by multipoles (charge and dispersion up to the quadrupole), with smooth blending so that the force stays the exact gradient of the potential. The error in the potential is about 1e-4 to 1e-3 kT (He) and 1e-3 kT (N2) with 12 A. It is faster only for large molecules (tens of thousands of atoms; N2 also from about a thousand atoms); for small molecules the exact sum is faster. 12 is a good value. It must be at least 2 x the largest sigma (+ 0.55 A in N2) + 0.1 A; a smaller or negative value is an error.

Fields 1 to 5 and 8 must be integers and fields 6 and 9 numbers. The values actually used, and the fields that received a default value, are printed at the start of the run; the parameters are also written to output.out.

The file config.in will be like this:
1       10      20      500     1000    298.0   2



•	Running:
To run, from the repository root (the program reads the config/ folder), enter ./build/hpccs filename.pqr

It is not possible to move the hpccs file to another directory because it needs the configuration and other files in the source directory.

•	Making the PQR File
PDB2PQR is a Python software package that provides a utility for converting protein files in PDB format to PQR format. For more information about PDB2PQR tool you can visit: http://pdb2pqr.sourceforge.net/.

H++ is a server that given a (PDB) structure file on input, H++ outputs the completed structure in several common formats (PDB, PQR, AMBER inpcrd/prmtop) and provides a set of tools for analysis of electrostatic-related molecular properties. For more information about H++ server see: http://biophysics.cs.vt.edu/.



