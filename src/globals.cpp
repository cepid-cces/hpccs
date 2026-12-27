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
 * Definition of the global variables; their meaning is documented in headers/globals.hpp.
 */

#include <headers/globals.hpp>

// Mass constants
double m2;

// Mobility constants modified once a long the software
double mconst;
double mu;

//Atoms
Molecule *molecule;

double romax;

//Angles
double theta, phi, agamma;

double pot, dpotx, dpoty, dpotz, dmax;

int ifailc;

int samples;

double mob;

double cs;


unsigned int numberOfAtoms;

double temperature;

int itn;

int inp;

int imp;

int ipr;

int gas;

int n2model = 0;

double n2xkT = 0.0;

double ljcutoff = 0.0;

double dipol;

// Mass constants
double m1;

int trajlost;

int trajnotstarted;

int trajretried;

int trajsteplimit;

double sdevpc;

double fxo, fyo, fzo;
