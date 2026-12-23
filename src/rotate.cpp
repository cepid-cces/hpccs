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

#include <headers/constants.hpp>
#include <headers/globals.hpp>
#include <cmath>

/*
 * Rotation of the molecule by 3 successive turns (Euler angles, z-x-z convention):
 *   1. about z by theta:            (x, y) -> (x cos t - y sin t, x sin t + y cos t)
 *   2. in the (z, y) plane by phi:  (z, y) -> (z cos p - y sin p, z sin p + y cos p)
 *   3. about z by gamma:            (x, y) -> (x cos g - y sin g, x sin g + y cos g)
 *
 * Item P3-A: the original code did each turn by converting every atom to polar coordinates and
 * back (3 sqrt, 3 acos, 3 cos and 3 sin per atom). The rotation is the same for every atom, so
 * the 3x3 matrix is built once (by turning the unit vectors of the axes) and each atom costs 9
 * multiplications. The result is the same up to rounding (the matrix is more accurate: acos
 * loses precision near +-1).
 */

namespace {

// The 3 turns applied to one point
inline void turn(double ct, double st, double cp, double sp, double cg, double sg,
                 double &x, double &y, double &z){
	const double x1 = ct * x - st * y, y1 = st * x + ct * y;     // about z by theta
	const double z2 = cp * z - sp * y1, y2 = sp * z + cp * y1;   // in the (z, y) plane by phi
	x = cg * x1 - sg * y2;                                       // about z by gamma
	y = sg * x1 + cg * y2;
	z = z2;
}

// Rotates ox, oy, oz into fx, fy, fz
void rotateMatrix(double th, double ph, double ga, const double *ox, const double *oy, const double *oz,
                  double *fx, double *fy, double *fz){
	const double ct = cos(th), st = sin(th), cp = cos(ph), sp = sin(ph), cg = cos(ga), sg = sin(ga);
	// columns of the matrix: images of the unit vectors
	double m[3][3];
	for (int c = 0; c < 3; c++){
		double x = (c == 0), y = (c == 1), z = (c == 2);
		turn(ct, st, cp, sp, cg, sg, x, y, z);
		m[0][c] = x; m[1][c] = y; m[2][c] = z;
	}
	for (unsigned int iatom = 0; iatom < numberOfAtoms; iatom++){
		const double x = ox[iatom], y = oy[iatom], z = oz[iatom];
		fx[iatom] = m[0][0] * x + m[0][1] * y + m[0][2] * z;
		fy[iatom] = m[1][0] * x + m[1][1] * y + m[1][2] * z;
		fz[iatom] = m[2][0] * x + m[2][1] * y + m[2][2] * z;
	}
}

} // namespace

// Random orientation of a Monte Carlo trajectory (rnt, rnp, rng uniform in [0, 1)).
// phi = asin(2 rnp - 1) + pi/2 gives orientations uniformly distributed on the sphere.
void rotate(double rnt, double rnp, double rng, double *fx, double *fy, double *fz){
	const double rtheta = rnt * 2.0 * pi;
	const double rphi = asin((rnp * 2.0) - 1.0) + (pi / 2.0);
	const double rgamma = rng * 2.0 * pi;
	rotateMatrix(rtheta, rphi, rgamma, molecule->ox, molecule->oy, molecule->oz, fx, fy, fz);
}

// Rotation by the global angles theta, phi and agamma into molecule->fx, fy, fz
// (used to orient the molecule along the x axis in mobil2)
void rotate(){
	rotateMatrix(theta, phi, agamma, molecule->ox, molecule->oy, molecule->oz,
	             molecule->fx, molecule->fy, molecule->fz);
}
