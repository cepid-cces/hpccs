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
 * Trajectory calculation (see src/gsang.cpp). Item 1.3: the Monte Carlo versions report their
 * outcome in status, so that mobil2() can repeat or exclude a trajectory; dtscale is the factor
 * of the time step in a repetition.
 */


#ifndef SRC_HEADERS_GSANG_HPP_
#define SRC_HEADERS_GSANG_HPP_

// Outcome of one trajectory, returned through the status argument
enum TrajStatus {
	TRAJ_OK = 0,        // finished and conserved energy
	TRAJ_ENERGY_FAIL,   // energy not conserved within 1%
	TRAJ_STEP_LIMIT,    // step limit reached; angle = pi/2 (MOBCAL convention)
	TRAJ_NOT_STARTED    // potential too small at every start position; angle = 0
};

// dtscale multiplies the time step (1.0 = default)
double gsangHe(double v,double x,double rnt, double rnp, double rng, unsigned int totalAtoms, double dtscale, int *status);

double gsangN2(double v,double x,double rnt, double rnp, double rng, unsigned int totalAtoms, double dtscale, int *status);

double gsangHe(const double v,const double x);

double gsangN2(const double v,const double x);
#endif /* SRC_HEADERS_GSANG_HPP_ */
