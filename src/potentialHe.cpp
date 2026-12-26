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
#include <headers/molframe.hpp>
#include <cmath>

/*
 * L-J + ion-induced dipole potential between the molecule and He.
 *
 * Item P3-B: the atoms stay in the molecule frame (pd, built by setupPotentialData); the gas
 * position p (lab) is taken to the molecule frame, q = R^T p, and the gradient is returned in
 * the lab frame (R * gradient).
 * Item P4: with pd.cutoff, the octree: the atoms of the nodes near the gas (every atom closer than
 * rc included) are summed exactly; distant nodes are replaced by pseudo-particles that reproduce
 * their multipoles up to the quadrupole (charge, for the field, and c6, for the dispersion tail),
 * with a smooth blend in between.
 * Without cutoff every term is summed exactly over every atom.
 * Item P1: dmax (smallest gas-atom distance, starting at 2*romax) is found in the same loop.
 */

namespace {

template <bool FORCE>
inline void heCore(const double qx, const double qy, const double qz,
                   double *pot, double g[3], double *dmax){
	double rx = 0.0, ry = 0.0, rz = 0.0;
	double sum1 = 0.0, sum2 = 0.0, sum3 = 0.0, sum4 = 0.0, sum5 = 0.0, sum6 = 0.0;
	double e00 = 0.0, de00x = 0.0, de00y = 0.0, de00z = 0.0;
	double dmaxx = 2.0 * romax;
	const unsigned int n = pd.n;
	const double *px = pd.x.data(), *py = pd.y.data(), *pz = pd.z.data(), *pq = pd.q.data();
	const double *eox4 = pd.eox4.data(), *ro12 = pd.ro12.data(), *ro6 = pd.ro6.data();
	const double *dro6 = pd.dro6.data(), *dro12 = pd.dro12.data();

	if (!pd.cutoff){
		// exact: every term over every atom (rx, ry, rz = field; sum1..sum6 = its derivatives).
		// Item P5: omp simd with reductions (vectorized also without -ffast-math); the smallest
		// distance is kept as r^2 (reduction min) and its square root taken once at the end.
		double r2min = dmaxx * dmaxx;
		#pragma omp simd reduction(+:rx,ry,rz,sum1,sum2,sum3,sum4,sum5,sum6,e00,de00x,de00y,de00z) reduction(min:r2min)
		for (unsigned int i = 0; i < n; i++){
			const double xx = qx - px[i], yy = qy - py[i], zz = qz - pz[i];
			const double r2 = xx * xx + yy * yy + zz * zz;
			const double ri = 1.0 / sqrt(r2);
			const double ri2 = ri * ri;
			const double ri3 = ri2 * ri;
			const double ri6 = ri3 * ri3;
			const double ri12 = ri6 * ri6;
			e00 += eox4[i] * (ro12[i] * ri12 - ro6[i] * ri6);
			const double r3i = pq[i] * ri3;
			rx += xx * r3i;
			ry += yy * r3i;
			rz += zz * r3i;
			if (FORCE){
				r2min = (r2 < r2min) ? r2 : r2min;   // not fmin: without -ffast-math it does not vectorize
				const double de = eox4[i] * (dro6[i] * ri6 * ri2 - dro12[i] * ri12 * ri2);
				de00x += de * xx;
				de00y += de * yy;
				de00z += de * zz;
				const double r5i = -3.0 * r3i * ri2;
				sum1 += r3i + xx * xx * r5i;
				sum2 += xx * yy * r5i;
				sum3 += xx * zz * r5i;
				sum4 += r3i + yy * yy * r5i;
				sum5 += yy * zz * r5i;
				sum6 += r3i + zz * zz * r5i;
			}
		}
		*pot = e00 - dipol * (rx * rx + ry * ry + rz * rz);
		if (FORCE){
			g[0] = de00x - dipol * (2.0 * rx * sum1 + 2.0 * ry * sum2 + 2.0 * rz * sum3);
			g[1] = de00y - dipol * (2.0 * rx * sum2 + 2.0 * ry * sum4 + 2.0 * rz * sum5);
			g[2] = de00z - dipol * (2.0 * rx * sum3 + 2.0 * ry * sum5 + 2.0 * rz * sum6);
			*dmax = (r2min < dmaxx * dmaxx) ? sqrt(r2min) : dmaxx;   // no atom closer than 2*romax: 2*romax
		}
		return;
	}

	/*
	 * cutoff: octree. Every node that can hold an atom closer than rc is opened (dopen >= rc + node
	 * radius), so the atoms of the opened leaves get the exact L-J and field; the distant nodes give
	 * their field and the dispersion tail -c6/r^6 through the pseudo-particles. (The switching
	 * function is not needed for He: the exact L-J of an atom and its far form are the same.)
	 */
	const double q[3] = {qx, qy, qz};
	FarAcc<1> far;
	// sources first .. first+cnt-1 (atoms: exact L-J; pseudo-particles: c12 = 0, so -c6/r^6) and
	// field; smallest distance in r2min
	double r2min = dmaxx * dmaxx;
	auto kern = [&](const SrcPtr &src, const int first, const int cnt, FarAcc<1> &acc){
		const double *tx = src.x, *ty = src.y, *tz = src.z, *tq = src.q, *tc6 = src.c6, *tc12 = src.c12;
		double ex = 0.0, ey = 0.0, ez = 0.0, jxx = 0.0, jxy = 0.0, jxz = 0.0, jyy = 0.0, jyz = 0.0, jzz = 0.0;
		double f = 0.0, gx = 0.0, gy = 0.0, gz = 0.0, rm = r2min;
		#pragma omp simd reduction(+:ex,ey,ez,jxx,jxy,jxz,jyy,jyz,jzz,f,gx,gy,gz) reduction(min:rm)
		for (int i = first; i < first + cnt; i++){
			const double xx = qx - tx[i], yy = qy - ty[i], zz = qz - tz[i];
			const double r2 = xx * xx + yy * yy + zz * zz;
			const double ri = 1.0 / sqrt(r2);
			const double ri2 = ri * ri;
			const double r3i = tq[i] * ri2 * ri;
			ex += xx * r3i; ey += yy * r3i; ez += zz * r3i;
			const double ri6 = ri2 * ri2 * ri2, ri12 = ri6 * ri6;
			f += tc12[i] * ri12 - tc6[i] * ri6;
			if (FORCE){
				rm = (r2 < rm) ? r2 : rm;
				const double r5i = -3.0 * r3i * ri2;
				jxx += r3i + xx * xx * r5i; jxy += xx * yy * r5i; jxz += xx * zz * r5i;
				jyy += r3i + yy * yy * r5i; jyz += yy * zz * r5i; jzz += r3i + zz * zz * r5i;
				const double de = 6.0 * tc6[i] * ri6 * ri2 - 12.0 * tc12[i] * ri12 * ri2;
				gx += de * xx; gy += de * yy; gz += de * zz;
			}
		}
		r2min = rm;
		acc.E[0] += ex; acc.E[1] += ey; acc.E[2] += ez;
		acc.f[0] += f;
		if (FORCE){
			acc.J[0][0] += jxx; acc.J[0][1] += jxy; acc.J[0][2] += jxz;
			acc.J[1][0] += jxy; acc.J[1][1] += jyy; acc.J[1][2] += jyz;
			acc.J[2][0] += jxz; acc.J[2][1] += jyz; acc.J[2][2] += jzz;
			acc.g[0][0] += gx; acc.g[0][1] += gy; acc.g[0][2] += gz;
		}
	};
	farField<1>(q, far, kern);
	const double *E = far.E;
	*pot = far.f[0] - dipol * (E[0] * E[0] + E[1] * E[1] + E[2] * E[2]);
	if (FORCE){
		for (int j = 0; j < 3; j++){
			const double dpol = 2.0 * (E[0] * far.J[0][j] + E[1] * far.J[1][j] + E[2] * far.J[2][j]);
			g[j] = far.g[0][j] - dipol * dpol;
		}
		*dmax = (r2min < dmaxx * dmaxx) ? sqrt(r2min) : dmaxx;   // no atom closer than 2*romax: 2*romax
	}
}

// lab -> molecule frame: q = R^T p
inline void toMol(const MolFrame &F, const double x, const double y, const double z, double q[3]){
	for (int j = 0; j < 3; j++) q[j] = F.R[0][j] * x + F.R[1][j] * y + F.R[2][j] * z;
}

} // namespace

// Potential only, molecule with orientation F
double dljpotHe(const double x, const double y, const double z, const MolFrame &F){
	double q[3], pot;
	toMol(F, x, y, z, q);
	heCore<false>(q[0], q[1], q[2], &pot, nullptr, nullptr);
	return pot;
}

// Potential only, molecule oriented along x (b2max search)
double dljpotHe(const double x, const double y, const double z){
	return dljpotHe(x, y, z, orientFrame);
}

// Potential, gradient (lab frame) and smallest distance, molecule with orientation F
void dljpotHe(const double x, const double y, const double z, double *pot, double *dmax, double *dpotx, double *dpoty, double *dpotz, const MolFrame &F){
	double q[3], g[3];
	toMol(F, x, y, z, q);
	heCore<true>(q[0], q[1], q[2], pot, g, dmax);
	*dpotx = F.R[0][0] * g[0] + F.R[0][1] * g[1] + F.R[0][2] * g[2];
	*dpoty = F.R[1][0] * g[0] + F.R[1][1] * g[1] + F.R[1][2] * g[2];
	*dpotz = F.R[2][0] * g[0] + F.R[2][1] * g[1] + F.R[2][2] * g[2];
}

// Potential, gradient and smallest distance, molecule oriented along x (b2max search)
void dljpotHe(const double x, const double y, const double z, double *pot, double *dmax, double *dpotx, double *dpoty, double *dpotz){
	dljpotHe(x, y, z, pot, dmax, dpotx, dpoty, dpotz, orientFrame);
}
