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
 * L-J + ion-induced dipole + ion-quadrupole potential between the molecule and N2.
 *
 * N2 model (MOBCAL-N2): two N sites at +-bond/2 from the N2 center, partial charge pc on each
 * site and -2pc at the center (pc_center on each of the two site terms), and polarizability at the
 * center. The potential is calculated with N2 aligned along x, y and z (isamp = 0, 1, 2) and the
 * 3 orientations are combined with Boltzmann weights w_i = exp(-V_i/kT) / sum exp(-V_j/kT).
 * Item 1.9: with n2model = 0 (MOBCAL) V = sum w_i V_i, but the force -sum w_i grad V_i misses the
 * term sum V_i grad w_i, so it is not the gradient of V. With n2model = 1 or 2,
 * V = -kT ln[(1/3) sum exp(-V_i/kT)] (the 1/3 makes V -> 0 far from the molecule), whose exact
 * gradient is sum w_i grad V_i: force and potential are consistent.
 *
 * Item P2: the original code ran 6 full loops over the atoms (3 orientations x 2 N sites) and in
 * each one recalculated the terms that depend only on the N2 center (distance to the center, the
 * electric field and its derivatives, the center charge term). Now there is a single loop over the
 * atoms: the center terms are calculated once per atom and only the site terms (L-J and the site
 * charge) 6 times. Powers of 1/r are obtained by multiplication (one sqrt and one division per
 * distance). The result is the same up to rounding.
 */

namespace {

const double N2_BOND = 1.0976e-10;
const double N2_PC = -0.4825;                 // partial charge of each N site
const double N2_PC_CENTER = -N2_PC;           // center charge counted in each of the 2 site terms
// polarizability (parallel = perpendicular: isotropic, as in MOBCAL-N2)
const double N2_DIPOLZZ = 1.710e-30 / (2.0 * 4.0 * pi * xeo) * xe * xe;
const double N2_DIPOLXX = N2_DIPOLZZ;
const double COULOMB_K = (xe * xe) / (4.0 * pi * xeo);

// Site k = 2*isamp + ibatom: N2 along axis isamp, site at (2*(ibatom+1) - 3) * bond/2.
const double SITE_OFF = N2_BOND / 2.0;
const double OX[6] = {-SITE_OFF, SITE_OFF, 0.0, 0.0, 0.0, 0.0};
const double OY[6] = {0.0, 0.0, -SITE_OFF, SITE_OFF, 0.0, 0.0};
const double OZ[6] = {0.0, 0.0, 0.0, 0.0, -SITE_OFF, SITE_OFF};

/*
 * Potential of the 3 orientations (pot_mol) and, with FORCE, its gradient (dpot_mol[isamp][axis])
 * and the smallest gas site - atom distance (*dmax, which starts at 2*romax).
 */
template <bool FORCE>
inline void n2Orientations(const double x, const double y, const double z,
                           const double *fx, const double *fy, const double *fz,
                           double pot_mol[3], double dpot_mol[3][3], double *dmax){
	// center terms: field at the N2 center (rx, ry, rz), its derivatives (sum1..sum6),
	// center charge term and its gradient
	double rx = 0.0, ry = 0.0, rz = 0.0;
	double sum1 = 0.0, sum2 = 0.0, sum3 = 0.0, sum4 = 0.0, sum5 = 0.0, sum6 = 0.0;
	double qc = 0.0, dqcx = 0.0, dqcy = 0.0, dqcz = 0.0;
	// site terms (6 sites): L-J, site charge term and their gradients
	double e00[6] = {0.0}, dex[6] = {0.0}, dey[6] = {0.0}, dez[6] = {0.0};
	double qs[6] = {0.0}, dqsx[6] = {0.0}, dqsy[6] = {0.0}, dqsz[6] = {0.0};
	double dmaxx = FORCE ? *dmax : 0.0;

	const double *eox4 = molecule->eox4, *ro12lj = molecule->ro12lj, *ro6lj = molecule->ro6lj;
	const double *dro6 = molecule->dro6, *dro12 = molecule->dro12, *charge = molecule->charge;

	for (unsigned int iatom = 0; iatom < numberOfAtoms; iatom++){
		const double xc = x - fx[iatom];
		const double yc = y - fy[iatom];
		const double zc = z - fz[iatom];
		const double q = charge[iatom];
		const double ck = q * COULOMB_K;

		// --- center: once per atom
		const double rc2 = xc * xc + yc * yc + zc * zc;
		const double rci = 1.0 / sqrt(rc2);
		const double rci2 = rci * rci;
		const double rci3 = rci2 * rci;
		const double r3i = q * rci3;                       // charge / rc^3
		rx += xc * r3i;
		ry += yc * r3i;
		rz += zc * r3i;
		qc += N2_PC_CENTER * ck * rci;
		if (FORCE){
			const double r5i = -3.0 * q * rci3 * rci2;     // -3 charge / rc^5
			sum1 += r3i + xc * xc * r5i;
			sum2 += xc * yc * r5i;
			sum3 += xc * zc * r5i;
			sum4 += r3i + yc * yc * r5i;
			sum5 += yc * zc * r5i;
			sum6 += r3i + zc * zc * r5i;
			const double t = N2_PC_CENTER * ck * rci3;
			dqcx -= t * xc;
			dqcy -= t * yc;
			dqcz -= t * zc;
		}

		// --- the 6 N sites
		const double a4 = eox4[iatom], a12 = ro12lj[iatom], a6 = ro6lj[iatom];
		for (int k = 0; k < 6; k++){
			const double xx = xc + OX[k];
			const double yy = yc + OY[k];
			const double zz = zc + OZ[k];
			const double r2 = xx * xx + yy * yy + zz * zz;
			const double r = sqrt(r2);
			const double ri = 1.0 / r;
			const double ri2 = ri * ri;
			const double ri6 = ri2 * ri2 * ri2;
			const double ri12 = ri6 * ri6;
			e00[k] += a4 * (a12 * ri12 - a6 * ri6);
			qs[k] += N2_PC * ck * ri;
			if (FORCE){
				if (r < dmaxx) dmaxx = r;
				const double ri8 = ri6 * ri2;
				const double de = a4 * (dro6[iatom] * ri8 - dro12[iatom] * ri12 * ri2);
				dex[k] += de * xx;
				dey[k] += de * yy;
				dez[k] += de * zz;
				const double t = N2_PC * ck * ri * ri2;
				dqsx[k] -= t * xx;
				dqsy[k] -= t * yy;
				dqsz[k] -= t * zz;
			}
		}
	}

	// combine: each orientation = sum of its 2 site terms; the center terms enter both
	for (int isamp = 0; isamp < 3; isamp++){
		const double dpolx = (isamp == 0) ? N2_DIPOLZZ : N2_DIPOLXX;
		const double dpoly = (isamp == 1) ? N2_DIPOLZZ : N2_DIPOLXX;
		const double dpolz = (isamp == 2) ? N2_DIPOLZZ : N2_DIPOLXX;
		const double pol = 0.5 * (dpolx * rx * rx + dpoly * ry * ry + dpolz * rz * rz);
		const int k0 = 2 * isamp, k1 = k0 + 1;
		pot_mol[isamp] = (e00[k0] - pol + qc + qs[k0]) + (e00[k1] - pol + qc + qs[k1]);
		if (FORCE){
			const double px = 0.5 * (dpolx * 2.0 * rx * sum1 + dpoly * 2.0 * ry * sum2 + dpolz * 2.0 * rz * sum3);
			const double py = 0.5 * (dpolx * 2.0 * rx * sum2 + dpoly * 2.0 * ry * sum4 + dpolz * 2.0 * rz * sum5);
			const double pz = 0.5 * (dpolx * 2.0 * rx * sum3 + dpoly * 2.0 * ry * sum5 + dpolz * 2.0 * rz * sum6);
			dpot_mol[isamp][0] = (dex[k0] - px + dqcx + dqsx[k0]) + (dex[k1] - px + dqcx + dqsx[k1]);
			dpot_mol[isamp][1] = (dey[k0] - py + dqcy + dqsy[k0]) + (dey[k1] - py + dqcy + dqsy[k1]);
			dpot_mol[isamp][2] = (dez[k0] - pz + dqcz + dqsz[k0]) + (dez[k1] - pz + dqcz + dqsz[k1]);
		}
	}
	if (FORCE) *dmax = dmaxx;
}

/*
 * Boltzmann combination of the 3 orientations (see n2model, item 1.9). Returns the potential and,
 * if dpot is given, the gradient sum w_i grad V_i.
 */
inline double n2Combine(const double pot_mol[3], const double dpot_mol[3][3], double *dpot){
	const double xkT = n2xkT;      // 500 K (MOBCAL) or k*T, see n2model (item 1.9)
	double pot_min = 1.0e+8;
	for (int i = 0; i < 3; i++) if (pot_min >= pot_mol[i]) pot_min = pot_mol[i];
	double w[3], Ptfn = 0.0;
	for (int i = 0; i < 3; i++){ w[i] = exp(-(pot_mol[i] - pot_min) / xkT); Ptfn += w[i]; }
	double pot = 0.0;
	if (dpot){ dpot[0] = dpot[1] = dpot[2] = 0.0; }
	for (int i = 0; i < 3; i++){
		const double weight = w[i] / Ptfn;
		pot += weight * pot_mol[i];
		if (dpot){
			dpot[0] += weight * dpot_mol[i][0];
			dpot[1] += weight * dpot_mol[i][1];
			dpot[2] += weight * dpot_mol[i][2];
		}
	}
	// item 1.9: -kT ln[(1/3) sum exp(-V_i/kT)] has exactly the gradient sum w_i grad V_i
	if (n2model != 0) pot = pot_min - xkT * log(Ptfn / 3.0);   // /3: V -> 0 far from the molecule
	return pot;
}

} // namespace

// Potential only, molecule given by fx, fy, fz (rotated coordinates)
double dljpotN2(const double x, const double y, const double z, double *fx, double *fy, double *fz){
	double pot_mol[3], dpot_mol[3][3];
	n2Orientations<false>(x, y, z, fx, fy, fz, pot_mol, dpot_mol, nullptr);
	return n2Combine(pot_mol, dpot_mol, nullptr);
}

// Potential only, unrotated molecule
double dljpotN2(const double x, const double y, const double z){
	double pot_mol[3], dpot_mol[3][3];
	n2Orientations<false>(x, y, z, molecule->fx, molecule->fy, molecule->fz, pot_mol, dpot_mol, nullptr);
	return n2Combine(pot_mol, dpot_mol, nullptr);
}

// Potential, gradient and smallest distance, unrotated molecule
void dljpotN2(const double x, const double y, const double z, double *pot, double *dmax, double *dpotx, double *dpoty, double *dpotz){
	double pot_mol[3], dpot_mol[3][3], d[3];
	*dmax = 2.0 * romax;
	n2Orientations<true>(x, y, z, molecule->fx, molecule->fy, molecule->fz, pot_mol, dpot_mol, dmax);
	*pot = n2Combine(pot_mol, dpot_mol, d);
	*dpotx = d[0];
	*dpoty = d[1];
	*dpotz = d[2];
}

// Potential, gradient and smallest distance, molecule given by fx, fy, fz (rotated coordinates)
void dljpotN2(const double x, const double y, const double z, double *pot, double *dmax, double *dpotx, double *dpoty, double *dpotz, double *fx, double *fy, double *fz){
	double pot_mol[3], dpot_mol[3][3], d[3];
	*dmax = 2.0 * romax;
	n2Orientations<true>(x, y, z, fx, fy, fz, pot_mol, dpot_mol, dmax);
	*pot = n2Combine(pot_mol, dpot_mol, d);
	*dpotx = d[0];
	*dpoty = d[1];
	*dpotz = d[2];
}
