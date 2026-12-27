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

#include <headers/molecule.hpp>

#ifndef SRC_HEADERS_GLOBALS_HPP_
#define SRC_HEADERS_GLOBALS_HPP_

// Mass of the ion (u), sum of the masses of its atoms
extern double m2;

// Mobility constants modified once a long the software
extern double mconst;
extern  double mu;

//Atoms
extern Molecule *molecule;

extern  double romax;

//Angles
extern double theta, phi, agamma;

extern int ifailc;

extern int samples;

extern double mob;

extern double cs;


extern  unsigned int numberOfAtoms;

// Temperature
extern double temperature;

// Number of complete cycles for average mobility calculation in
// MOBIL2. Default value is 10.
extern int itn;

// Number of points in velocity integration in MOBIL2. Default
// value is 20.
extern int inp;

// Number of points in Monte Carlo integrations of impact parameter
// and orientation in MOBIL2. Default value is 500.
extern  int imp;

// Number of rotations in average potential calculation. Read and validated (item 1.7), but not
// used by the current version.
extern int ipr;

// Which gas: 1 = He, 2 = N2. Any other value is an error (checked in main, item 1.1).
extern  int gas;

// Item 1.9: how the 3 N2 orientations are combined (config.in field 8, optional).
//   0 = MOBCAL (default): V = sum w_i V_i, force -sum w_i grad V_i, kT = 500 K
//   1 = consistent: V = -kT ln[(1/3) sum exp(-V_i/kT)], whose exact gradient is the force above; kT = 500 K
//   2 = consistent, with kT = k * temperature from config.in
extern int n2model;

// kT (J) used in the Boltzmann weights of the N2 orientations
extern double n2xkT;

// Item P4: L-J cutoff in A (config.in field 9, optional). 0 = exact sum over every atom (default).
// With rc > 0 every atom closer than rc is summed exactly and distant groups of atoms are
// replaced by multipoles for the field and the dispersion (octree, see molframe.hpp).
extern double ljcutoff;

// Constant of the ion-induced dipole potential, from the polarizability of the gas. Set in main
// after the gas is read (item 1.1). Used by the He potential only.
extern  double dipol;

// Mass of the gas (u): He 4.0026, N2 28.0134. Set in main after the gas is read (item 1.1).
extern double m1;

// Monte Carlo trajectories excluded because they did not conserve energy, even after the
// repetitions with a smaller time step (item 1.3)
extern  int trajlost;

// Trajectories not started (potential too small at every start position, item 1.2): they pass
// far from the molecule and count with angle 0
extern  int trajnotstarted;

// Trajectories repeated with a smaller time step after an energy failure (item 1.3)
extern  int trajretried;

// Trajectories that reached the step limit (angle = pi/2, item 1.4)
extern  int trajsteplimit;

extern double sdevpc;

extern double fxo, fyo, fzo;

#endif /* SRC_HEADERS_GLOBALS_HPP_ */
