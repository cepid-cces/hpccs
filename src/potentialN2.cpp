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
 * L-J + ion-induced dipole + ion-quadrupole potential between the molecule and N2.
 *
 * N2 model (MOBCAL-N2): two N sites at +-bond/2 from the N2 center, partial charge pc on each
 * site and -2pc at the center (pc_center on each of the two site terms), and polarizability at the
 * center. The potential is calculated with N2 aligned along the lab x, y and z axes (isamp = 0, 1,
 * 2) and the 3 orientations are combined with Boltzmann weights w_i = exp(-V_i/kT) / sum exp(-V_j/kT).
 * Item 1.9: with n2model = 0 (MOBCAL) V = sum w_i V_i, but the force -sum w_i grad V_i misses the
 * term sum V_i grad w_i, so it is not the gradient of V. With n2model = 1 or 2,
 * V = -kT ln[(1/3) sum exp(-V_i/kT)] (the 1/3 makes V -> 0 far from the molecule), whose exact
 * gradient is sum w_i grad V_i: force and potential are consistent.
 *
 * Item P2: a single loop over the atoms; the terms that depend only on the N2 center (field, its
 * derivatives, center charge) are calculated once per atom and only the site terms 6 times.
 *
 * Item P3-B: the atoms stay in the molecule frame (pd). The gas center goes to the molecule frame,
 * q = R^T p, and the lab axes of the N2 orientations become the rows of R. The field is taken back
 * to the lab frame for the polarization, so an anisotropic polarizability still works.
 *
 * Item P4: with pd.cutoff, the L-J and the exact charge terms (center and sites) are summed only
 * over the atoms whose distance r to the N2 center is below rc (cells), multiplied by the switching
 * function S(r). Beyond, weighted by 1 - S(r), the charge terms are replaced by their quadrupole
 * expansion (the monopoles of the sites and of the center cancel, 2 pc + 2 pc_center = 0, and
 * 1/|c+s| + 1/|c-s| - 2/|c| = (3 (c.s)^2 - c^2 s^2) / c^5 + O(s^4/c^7)) and the site L-J by its
 * expansion 2 c12/c^12 - c6 (2/c^6 - 6 s^2/c^8 + 48 (c.s)^2/c^10). These far terms and the electric
 * field (every atom) come from the octree: exact atoms near the gas, pseudo-particles (multipoles
 * up to the quadrupole) for distant nodes, with a smooth blend in between.
 */

namespace {

const double N2_BOND = 1.0976e-10;
const double N2_PC = -0.4825;                 // partial charge of each N site
const double N2_PC_CENTER = -N2_PC;           // center charge counted in each of the 2 site terms
// polarizability (parallel = perpendicular: isotropic, as in MOBCAL-N2)
const double N2_DIPOLZZ = 1.710e-30 / (2.0 * 4.0 * pi * xeo) * xe * xe;
const double N2_DIPOLXX = N2_DIPOLZZ;
const double COULOMB_K = (xe * xe) / (4.0 * pi * xeo);
const double SITE_OFF = N2_BOND / 2.0;

/*
 * Exact site terms of the atoms first .. last-1 (molecule frame), summed per orientation a, with
 * sites at c -/+ s_a from the atom (c = N2 center - atom, s_a = bond/2 along the lab axis a):
 *   P[a] = sum over the 2 sites of L-J + site charge term, times S(|c|) if SW;
 *   gradient of P[a] = V[a] + W[a] s_a (V: coefficient of c, W: of s_a), so that only scalars are
 *   accumulated and the loop vectorizes; |c -/+ s_a|^2 = c^2 + s^2 -/+ 2 c.s_a.
 * Also the center charge term (qc, gradient vc) and, if FIELD, the field E at the center and its
 * Jacobian (J, symmetric: xx xy xz yy yz zz). r2min: smallest site - atom distance squared.
 */
struct N2Sums {
	double P[3], V[3][3], W[3], qc, vc[3], E[3], J[6], r2min;
};

template <bool FORCE, bool SW, bool FIELD>
inline void n2SiteSum(const double q[3], const double s[3][3], const int first, const int last, N2Sums &o){
	const double *px = pd.x.data(), *py = pd.y.data(), *pz = pd.z.data(), *pq = pd.q.data();
	const double *eox4 = pd.eox4.data(), *ro12 = pd.ro12.data(), *ro6 = pd.ro6.data();
	const double *dro6 = pd.dro6.data(), *dro12 = pd.dro12.data();
	const double s2 = SITE_OFF * SITE_OFF;
	const double s0x = s[0][0], s0y = s[0][1], s0z = s[0][2];
	const double s1x = s[1][0], s1y = s[1][1], s1z = s[1][2];
	const double s2x = s[2][0], s2y = s[2][1], s2z = s[2][2];
	double P0 = 0.0, P1 = 0.0, P2 = 0.0, W0 = 0.0, W1 = 0.0, W2 = 0.0;
	double V0x = 0.0, V0y = 0.0, V0z = 0.0, V1x = 0.0, V1y = 0.0, V1z = 0.0, V2x = 0.0, V2y = 0.0, V2z = 0.0;
	double qc = 0.0, vcx = 0.0, vcy = 0.0, vcz = 0.0;
	double ex = 0.0, ey = 0.0, ez = 0.0, jxx = 0.0, jxy = 0.0, jxz = 0.0, jyy = 0.0, jyz = 0.0, jzz = 0.0;
	double rm = o.r2min;
	#pragma omp simd reduction(+:P0,P1,P2,W0,W1,W2,V0x,V0y,V0z,V1x,V1y,V1z,V2x,V2y,V2z,qc,vcx,vcy,vcz,ex,ey,ez,jxx,jxy,jxz,jyy,jyz,jzz) reduction(min:rm)
	for (int i = first; i < last; i++){
		const double xc = q[0] - px[i], yc = q[1] - py[i], zc = q[2] - pz[i];
		const double rc2 = xc * xc + yc * yc + zc * zc;
		const double rci = 1.0 / sqrt(rc2);
		const double rci2 = rci * rci;
		double S = 1.0, sw = 0.0;
		if (SW){ double dS2; switchingClamped(rc2, S, dS2); sw = 2.0 * dS2; }   // grad S = sw c
		if (FIELD){
			const double r3i = pq[i] * rci2 * rci;
			ex += xc * r3i; ey += yc * r3i; ez += zc * r3i;
			if (FORCE){
				const double r5i = -3.0 * r3i * rci2;
				jxx += r3i + xc * xc * r5i; jxy += xc * yc * r5i; jxz += xc * zc * r5i;
				jyy += r3i + yc * yc * r5i; jyz += yc * zc * r5i; jzz += r3i + zc * zc * r5i;
			}
		}
		const double ck = pq[i] * COULOMB_K;
		const double vcen = N2_PC_CENTER * ck * rci;
		qc += S * vcen;
		const double a4 = eox4[i], a12 = ro12[i], a6 = ro6[i], b6 = a4 * dro6[i], b12 = a4 * dro12[i];
		const double vq = N2_PC * ck;
		if (FORCE){
			const double uc = sw * vcen - S * vcen * rci2;
			vcx += uc * xc; vcy += uc * yc; vcz += uc * zc;
		}
		const double rr = rc2 + s2;
		// one site at squared distance R2: energy e and u = (1/r) de/dr
#define N2_SITE(R2, E, U)                                                              \
		const double E##ri2 = 1.0 / (R2);                                              \
		const double E##ri = sqrt(E##ri2);                                             \
		const double E##ri6 = E##ri2 * E##ri2 * E##ri2;                                \
		const double E##ri12 = E##ri6 * E##ri6;                                        \
		const double E = a4 * (a12 * E##ri12 - a6 * E##ri6) + vq * E##ri;               \
		const double U = (b6 * E##ri6 - b12 * E##ri12) * E##ri2 - vq * E##ri * E##ri2;
#define N2_ORIENT(SX, SY, SZ, PA, WA, VX, VY, VZ)                                      \
		{                                                                              \
			const double cs = xc * (SX) + yc * (SY) + zc * (SZ);                       \
			const double r2m = rr - 2.0 * cs, r2p = rr + 2.0 * cs;                     \
			N2_SITE(r2m, em, um)                                                       \
			N2_SITE(r2p, ep, up)                                                       \
			PA += S * (em + ep);                                                       \
			if (FORCE){                                                                \
				const double r2s = (r2m < r2p) ? r2m : r2p;                            \
				rm = (r2s < rm) ? r2s : rm;                                            \
				const double cv = S * (um + up) + sw * (em + ep);                      \
				VX += cv * xc; VY += cv * yc; VZ += cv * zc;                           \
				WA += S * (up - um);                                                   \
			}                                                                          \
		}
		N2_ORIENT(s0x, s0y, s0z, P0, W0, V0x, V0y, V0z)
		N2_ORIENT(s1x, s1y, s1z, P1, W1, V1x, V1y, V1z)
		N2_ORIENT(s2x, s2y, s2z, P2, W2, V2x, V2y, V2z)
#undef N2_ORIENT
#undef N2_SITE
	}
	o.P[0] += P0; o.P[1] += P1; o.P[2] += P2;
	o.W[0] += W0; o.W[1] += W1; o.W[2] += W2;
	o.V[0][0] += V0x; o.V[0][1] += V0y; o.V[0][2] += V0z;
	o.V[1][0] += V1x; o.V[1][1] += V1y; o.V[1][2] += V1z;
	o.V[2][0] += V2x; o.V[2][1] += V2y; o.V[2][2] += V2z;
	o.qc += qc; o.vc[0] += vcx; o.vc[1] += vcy; o.vc[2] += vcz;
	o.E[0] += ex; o.E[1] += ey; o.E[2] += ez;
	o.J[0] += jxx; o.J[1] += jxy; o.J[2] += jxz; o.J[3] += jyy; o.J[4] += jyz; o.J[5] += jzz;
	o.r2min = rm;
}

/*
 * Potential of the 3 orientations (pot_mol) and, with FORCE, its gradient in the lab frame
 * (dpot_lab[isamp][axis]) and the smallest gas site - atom distance (*dmax, from 2*romax).
 */
template <bool FORCE>
inline void n2Orientations(const double p[3], const MolFrame &F,
                           double pot_mol[3], double dpot_lab[3][3], double *dmax){
	const double (*R)[3] = F.R;
	// gas center in the molecule frame
	double q[3];
	for (int j = 0; j < 3; j++) q[j] = R[0][j] * p[0] + R[1][j] * p[1] + R[2][j] * p[2];
	// s_a = bond/2 along the lab axis a (row a of R); sites at the N2 center -/+ s_a
	double sv[3][3];
	for (int a = 0; a < 3; a++)
		for (int j = 0; j < 3; j++) sv[a][j] = SITE_OFF * R[a][j];

	// field at the N2 center (molecule frame) and its Jacobian J[a][b] = dE_a/dq_b
	double em[3] = {0.0, 0.0, 0.0}, tm[3][3] = {{0.0}};
	// far terms per orientation (cutoff only)
	double qf[3] = {0.0, 0.0, 0.0}, dqf[3][3] = {{0.0}};
	N2Sums ns = {};
	ns.r2min = 4.0 * romax * romax;

	if (!pd.cutoff){
		// exact: every term over every atom
		n2SiteSum<FORCE, false, true>(q, sv, 0, (int)pd.n, ns);
		em[0] = ns.E[0]; em[1] = ns.E[1]; em[2] = ns.E[2];
		tm[0][0] = ns.J[0]; tm[0][1] = tm[1][0] = ns.J[1]; tm[0][2] = tm[2][0] = ns.J[2];
		tm[1][1] = ns.J[3]; tm[1][2] = tm[2][1] = ns.J[4]; tm[2][2] = ns.J[5];
	} else {
		// cutoff, near: exact charge and L-J terms of the atoms of the neighbouring cells, weighted by
		// S(r) (0 beyond rc)
		int lo[3], hi[3];
		if (cellRange(q[0], q[1], q[2], lo, hi)){
			for (int cz = lo[2]; cz <= hi[2]; cz++)
			for (int cy = lo[1]; cy <= hi[1]; cy++){
				const int row = (cz * pd.ny + cy) * pd.nx;
				n2SiteSum<FORCE, true, false>(q, sv, pd.cellStart[row + lo[0]], pd.cellStart[row + hi[0] + 1], ns);
			}
		}

		// cutoff, far: field (every atom) and, weighted by 1 - S(r), the quadrupole expansion of the
		// charge terms and the 2nd-order expansion of the site L-J, from the octree
		const double s2 = SITE_OFF * SITE_OFF;
		const double s0x = sv[0][0], s0y = sv[0][1], s0z = sv[0][2];
		const double s1x = sv[1][0], s1y = sv[1][1], s1z = sv[1][2];
		const double s2x = sv[2][0], s2y = sv[2][1], s2z = sv[2][2];
		/*
		 * One source (charge qq, L-J c6 and c12, weight w with dw2 = dw/d(r^2)) at c from the N2
		 * center: field and, per orientation a, w (fq + fd) with
		 *   fq = pc K qq (3 (c.s)^2 - c^2 s^2) / c^5,
		 *   fd = -c6 (2/c^6 - 6 s^2/c^8 + 48 (c.s)^2/c^10) + 2 c12/c^12,
		 *   grad fq = pc K qq [(6 (c.s) s - 2 s^2 c) / c^5 - 5 (3 (c.s)^2 - c^2 s^2) c / c^7],
		 *   grad fd = -c6 [(-12/c^8 + 48 s^2/c^10 - 480 (c.s)^2/c^12) c + 96 (c.s) s / c^10] - 24 c12 c / c^14.
		 * The accumulation is written with scalars so that the loops below vectorize.
		 */
#define N2_FAR_SOURCE(XC, YC, ZC, QQ, C6, C12, W, DW2)                                              \
		{                                                                                          \
			const double xc = (XC), yc = (YC), zc = (ZC), qq = (QQ), c6 = (C6), c12 = (C12);          \
			const double w = (W), dw2 = (DW2);                                                     \
			const double rc2 = xc * xc + yc * yc + zc * zc;                                        \
			const double rci = 1.0 / sqrt(rc2);                                                    \
			const double rci2 = rci * rci;                                                         \
			const double r3i = qq * rci2 * rci;                                                    \
			ex += xc * r3i; ey += yc * r3i; ez += zc * r3i;                                        \
			const double ck = N2_PC * qq * COULOMB_K;                                              \
			const double ri5 = rci2 * rci2 * rci, ri6 = rci2 * rci2 * rci2;                        \
			const double ri8 = ri6 * rci2, ri10 = ri8 * rci2, ri12 = ri10 * rci2;                  \
			const double cs0 = xc * s0x + yc * s0y + zc * s0z;                                     \
			const double cs1 = xc * s1x + yc * s1y + zc * s1z;                                     \
			const double cs2 = xc * s2x + yc * s2y + zc * s2z;                                     \
			const double fb = -ck * rc2 * s2 * ri5 - c6 * (2.0 * ri6 - 6.0 * s2 * ri8) + 2.0 * c12 * ri12; \
			const double fa = 3.0 * ck * ri5 - 48.0 * c6 * ri10;                                   \
			const double ft0 = fb + fa * cs0 * cs0, ft1 = fb + fa * cs1 * cs1, ft2 = fb + fa * cs2 * cs2; \
			f0 += w * ft0; f1 += w * ft1; f2 += w * ft2;                                           \
			if (FORCE){                                                                            \
				const double r5i = -3.0 * r3i * rci2;                                              \
				jxx += r3i + xc * xc * r5i; jxy += xc * yc * r5i; jxz += xc * zc * r5i;            \
				jyy += r3i + yc * yc * r5i; jyz += yc * zc * r5i; jzz += r3i + zc * zc * r5i;      \
				/* kc = coefficient of c, ks = coefficient of s (per orientation) */               \
				const double kb = 3.0 * ck * s2 * ri5                                        \
				                  - c6 * (-12.0 * ri8 + 48.0 * s2 * ri10) - 24.0 * c12 * ri12 * rci2; \
				const double ka = -15.0 * ck * ri5 * rci2 + 480.0 * c6 * ri12;                     \
				const double kk = 6.0 * ck * ri5 - 96.0 * c6 * ri10;                               \
				const double kc0 = w * (kb + ka * cs0 * cs0) + 2.0 * dw2 * ft0, ks0 = w * kk * cs0; \
				const double kc1 = w * (kb + ka * cs1 * cs1) + 2.0 * dw2 * ft1, ks1 = w * kk * cs1; \
				const double kc2 = w * (kb + ka * cs2 * cs2) + 2.0 * dw2 * ft2, ks2 = w * kk * cs2; \
				g0x += kc0 * xc + ks0 * s0x; g0y += kc0 * yc + ks0 * s0y; g0z += kc0 * zc + ks0 * s0z; \
				g1x += kc1 * xc + ks1 * s1x; g1y += kc1 * yc + ks1 * s1y; g1z += kc1 * zc + ks1 * s1z; \
				g2x += kc2 * xc + ks2 * s2x; g2y += kc2 * yc + ks2 * s2y; g2z += kc2 * zc + ks2 * s2z; \
			}                                                                                      \
		}
#define N2_FAR_DECL                                                                                \
		double ex = 0.0, ey = 0.0, ez = 0.0;                                                       \
		double jxx = 0.0, jxy = 0.0, jxz = 0.0, jyy = 0.0, jyz = 0.0, jzz = 0.0;                   \
		double f0 = 0.0, f1 = 0.0, f2 = 0.0;                                                       \
		double g0x = 0.0, g0y = 0.0, g0z = 0.0, g1x = 0.0, g1y = 0.0, g1z = 0.0, g2x = 0.0, g2y = 0.0, g2z = 0.0;
#define N2_FAR_SIMD _Pragma("omp simd reduction(+:ex,ey,ez,jxx,jxy,jxz,jyy,jyz,jzz,f0,f1,f2,g0x,g0y,g0z,g1x,g1y,g1z,g2x,g2y,g2z)")
#define N2_FAR_STORE                                                                               \
		acc.E[0] += ex; acc.E[1] += ey; acc.E[2] += ez;                                            \
		acc.f[0] += f0; acc.f[1] += f1; acc.f[2] += f2;                                            \
		if (FORCE){                                                                                \
			acc.J[0][0] += jxx; acc.J[0][1] += jxy; acc.J[0][2] += jxz;                            \
			acc.J[1][0] += jxy; acc.J[1][1] += jyy; acc.J[1][2] += jyz;                            \
			acc.J[2][0] += jxz; acc.J[2][1] += jyz; acc.J[2][2] += jzz;                            \
			acc.g[0][0] += g0x; acc.g[0][1] += g0y; acc.g[0][2] += g0z;                            \
			acc.g[1][0] += g1x; acc.g[1][1] += g1y; acc.g[1][2] += g1z;                            \
			acc.g[2][0] += g2x; acc.g[2][1] += g2y; acc.g[2][2] += g2z;                            \
		}
		// sources first .. first+cnt-1 with weight w = 1 - S (0 inside ron, 1 beyond rc; the
		// pseudo-particles are all beyond rc and have c12 = 0)
		auto kern = [&](const SrcPtr &src, const int first, const int cnt, FarAcc<3> &acc){
			const double *tx = src.x, *ty = src.y, *tz = src.z, *tq = src.q, *tc6 = src.c6, *tc12 = src.c12;
			N2_FAR_DECL
			N2_FAR_SIMD
			for (int i = first; i < first + cnt; i++){
				const double dx = q[0] - tx[i], dy = q[1] - ty[i], dz = q[2] - tz[i];
				double S, dS2;
				switchingClamped(dx * dx + dy * dy + dz * dz, S, dS2);
				N2_FAR_SOURCE(dx, dy, dz, tq[i], tc6[i], tc12[i], 1.0 - S, -dS2)
			}
			N2_FAR_STORE
		};
#undef N2_FAR_SOURCE
#undef N2_FAR_DECL
#undef N2_FAR_SIMD
#undef N2_FAR_STORE
		FarAcc<3> far;
		farField<3>(q, far, kern);
		for (int a = 0; a < 3; a++){
			em[a] = far.E[a];
			qf[a] = far.f[a];
			for (int j = 0; j < 3; j++){ tm[a][j] = far.J[a][j]; dqf[a][j] = far.g[a][j]; }
		}
	}

	// field and its derivatives in the lab frame: E = R e, T = R t R^T
	double E[3], T[3][3], RT[3][3];
	for (int i = 0; i < 3; i++){
		E[i] = R[i][0] * em[0] + R[i][1] * em[1] + R[i][2] * em[2];
		for (int j = 0; j < 3; j++) RT[i][j] = R[i][0] * tm[0][j] + R[i][1] * tm[1][j] + R[i][2] * tm[2][j];
	}
	for (int i = 0; i < 3; i++)
		for (int j = 0; j < 3; j++) T[i][j] = RT[i][0] * R[j][0] + RT[i][1] * R[j][1] + RT[i][2] * R[j][2];

	for (int isamp = 0; isamp < 3; isamp++){
		const double dpol[3] = {(isamp == 0) ? N2_DIPOLZZ : N2_DIPOLXX,
		                        (isamp == 1) ? N2_DIPOLZZ : N2_DIPOLXX,
		                        (isamp == 2) ? N2_DIPOLZZ : N2_DIPOLXX};
		// polarization, counted in each of the 2 site terms as in the original code
		const double pol = 0.5 * (dpol[0] * E[0] * E[0] + dpol[1] * E[1] * E[1] + dpol[2] * E[2] * E[2]);
		pot_mol[isamp] = ns.P[isamp] + 2.0 * ns.qc + qf[isamp] - 2.0 * pol;
		if (FORCE){
			double gm[3];
			for (int j = 0; j < 3; j++)
				gm[j] = ns.V[isamp][j] + ns.W[isamp] * sv[isamp][j] + 2.0 * ns.vc[j] + dqf[isamp][j];
			for (int i = 0; i < 3; i++){
				// d pol / d p_i = sum_j dpol_j E_j T_ji
				const double dp = dpol[0] * E[0] * T[0][i] + dpol[1] * E[1] * T[1][i] + dpol[2] * E[2] * T[2][i];
				dpot_lab[isamp][i] = R[i][0] * gm[0] + R[i][1] * gm[1] + R[i][2] * gm[2] - 2.0 * dp;
			}
		}
	}
	if (FORCE) *dmax = (ns.r2min < 4.0 * romax * romax) ? sqrt(ns.r2min) : 2.0 * romax;   // default 2*romax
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

// Potential only, molecule with orientation F
double dljpotN2(const double x, const double y, const double z, const MolFrame &F){
	double pot_mol[3], dpot[3][3];
	const double p[3] = {x, y, z};
	n2Orientations<false>(p, F, pot_mol, dpot, nullptr);
	return n2Combine(pot_mol, dpot, nullptr);
}

// Potential only, molecule oriented along x (b2max search)
double dljpotN2(const double x, const double y, const double z){
	return dljpotN2(x, y, z, orientFrame);
}

// Potential, gradient (lab frame) and smallest distance, molecule with orientation F
void dljpotN2(const double x, const double y, const double z, double *pot, double *dmax, double *dpotx, double *dpoty, double *dpotz, const MolFrame &F){
	double pot_mol[3], dpot[3][3], d[3];
	const double p[3] = {x, y, z};
	n2Orientations<true>(p, F, pot_mol, dpot, dmax);
	*pot = n2Combine(pot_mol, dpot, d);
	*dpotx = d[0];
	*dpoty = d[1];
	*dpotz = d[2];
}

// Potential, gradient and smallest distance, molecule oriented along x (b2max search)
void dljpotN2(const double x, const double y, const double z, double *pot, double *dmax, double *dpotx, double *dpoty, double *dpotz){
	dljpotN2(x, y, z, pot, dmax, dpotx, dpoty, dpotz, orientFrame);
}
