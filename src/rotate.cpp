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
#include <headers/molecule.hpp>
#include <headers/molframe.hpp>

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

// The rotation matrix is built in molframe.cpp (frameFromAngles), with the 3 turns above.
// Item P3-B: the trajectories no longer rotate the molecule (see molframe.hpp); only the
// orientation along x in mobil2 still writes rotated coordinates (molecule->fx, fy, fz).

// Rotation by the global angles theta, phi and agamma into molecule->fx, fy, fz
void rotate(){
	MolFrame f;
	frameFromAngles(theta, phi, agamma, f);
	for (unsigned int iatom = 0; iatom < numberOfAtoms; iatom++){
		const double x = molecule->ox[iatom], y = molecule->oy[iatom], z = molecule->oz[iatom];
		molecule->fx[iatom] = f.R[0][0] * x + f.R[0][1] * y + f.R[0][2] * z;
		molecule->fy[iatom] = f.R[1][0] * x + f.R[1][1] * y + f.R[1][2] * z;
		molecule->fz[iatom] = f.R[2][0] * x + f.R[2][1] * y + f.R[2][2] * z;
	}
}
