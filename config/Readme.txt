MobcalHPC Configuration file description

All parameters must be in one single line, separated by tabs (spaces also work).
Blank lines and lines starting with # are ignored. If there is more than one parameter
line, only the first one is used (a warning is printed). The program stops with an
error if this file is missing, has no parameter line or has a field that is not a number.

1 - Number of Conformations. Default value is 1 if this field uses a number < 1.
    Only the first conformation (model) of the PQR file is calculated; a warning is
    printed if this value is > 1.
2 - Number of complete cycles for average mobility calculation in MOBIL2 (itn).
    Default value is 10 if this field uses a number < 1 or is not set.
3 - Number of points in velocity integration in MOBIL2 (inp). Default value is 20 if
    this field uses a number < 1 or is not set.
4 - Number of points in Monte Carlo integrations of impact parameter
    and orientation in MOBIL2 (imp). Default value is 500 if
    this field uses a number < 1 or is not set.
5 - Number of rotations in average potential calculation (ipr). If ipr=0
    an unrotated configuration is used. Otherwise ipr random rotations
    are employed. Default value is 1000 if it is negative or not set.
    Read but not used by the current version.
6 - Temperature in K. Must be > 0. As the gas (field 7) is required, the temperature
    must always be written.
7 - Which gas: 1 for Helium, 2 for Nitrogen. Required.
8 - N2 model (optional, only used with gas 2). How the potential of the 3 N2
    orientations is combined:
    0 = MOBCAL (default if not set): weighted average of the 3 orientations, kT = 500 K.
    1 = consistent potential -kT ln[(1/3) sum exp(-V/kT)], kT = 500 K. The force is
        the same as in 0 and is the exact gradient of this potential, so the energy is
        conserved by the model.
    2 = as 1, with kT = k * temperature (field 6).
    Any other value is an error.
9 - L-J cutoff in Angstrom (optional). 0 or not set = exact sum over every atom (default).
    With a value > 0 the potential uses an octree: every atom closer than the cutoff
    (and the atoms of nearby groups) is summed exactly; distant groups of atoms are
    replaced by multipoles (charge and dispersion up to the quadrupole), blended smoothly,
    so the force is still the exact gradient of the potential. Error in the potential:
    about 1e-4 to 1e-3 kT (He) and 1e-3 kT (N2) with 12 A. Faster only for large
    molecules (tens of thousands of atoms; in N2 from about a thousand atoms); for small
    molecules the exact sum is faster. 12 is a good value. Minimum: 2 x largest sigma
    (+ 0.55 A in N2) + 0.1 A; a smaller or negative value is an error.

Fields 1 to 5 and 8 must be integers and fields 6 and 9 numbers. The values used (and the defaults applied) are printed
at the start of the run and the parameters are written to output.out.

=============================Compiling==================================
Requires CMake 3.16 or newer. In the repository root enter:

    cmake -B build
    cmake --build build -j

Works with Intel and GCC (GCC or Clang by default; for Intel oneAPI run
source /opt/intel/oneapi/setvars.sh and then CXX=icpx cmake -B build).
The default build uses -O3 -ffast-math -march=native (GCC/Clang) or -O2 -fp-model fast
-xHost (Intel). If you change the flags, keep at least -fno-math-errno: without it the N2
potential is about 3 times slower (each sqrt has to keep errno). The He potential is
vectorized with or without these flags.
Options (pass them to cmake -B build):
  -DHPCCS_LTO=ON         link-time optimization (-flto in GCC, -ipo in Intel). It gave no
                         measurable gain in our tests (< 1 %) and changes the rounding, so
                         it is off by default.
  -DHPCCS_NATIVE=OFF     portable binary (without -march=native / -xHost).
  -DHPCCS_FAST_MATH=OFF  without -ffast-math / -fp-model fast (keeps -fno-math-errno).

========================================================================


=================Running===================

From the repository root (the program reads the config/ folder) enter
./build/hpccs filename.pqr

===========================================

