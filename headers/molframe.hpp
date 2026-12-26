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

#ifndef HEADERS_MOLFRAME_HPP_
#define HEADERS_MOLFRAME_HPP_

#include <vector>
#include <cmath>
#include <cstdlib>
#include <new>

// Item P5: 64-byte aligned allocator (one cache line, the width of AVX-512) for the per-atom
// arrays read by the vectorized loops of the potential
template <class T>
struct AlignedAlloc {
	typedef T value_type;
	AlignedAlloc() {}
	template <class U> AlignedAlloc(const AlignedAlloc<U> &) {}
	T *allocate(std::size_t n){
		void *p = nullptr;
		if (posix_memalign(&p, 64, n * sizeof(T)) != 0) throw std::bad_alloc();
		return static_cast<T *>(p);
	}
	void deallocate(T *p, std::size_t){ free(p); }
	template <class U> bool operator==(const AlignedAlloc<U> &) const { return true; }
	template <class U> bool operator!=(const AlignedAlloc<U> &) const { return false; }
};
typedef std::vector<double, AlignedAlloc<double> > AVec;

/*
 * Item P3-B: the molecule is no longer rotated for each trajectory. Its coordinates stay fixed
 * in the molecule frame (molecule->ox, oy, oz, centered at the center of mass) and each
 * trajectory carries the rotation R that takes the molecule frame to the lab frame
 * (lab = R * molecule). The potential takes the gas position p (lab) to the molecule frame
 * (q = R^T p) and returns the gradient in the lab frame. The trajectory itself (start along y,
 * scattering angle) is unchanged.
 */
struct MolFrame {
	double R[3][3];
};

// Rotation by the Euler angles of rotate.cpp (z by theta, (z, y) plane by phi, z by gamma)
void frameFromAngles(double theta, double phi, double gamma, MolFrame &f);

// Random orientation of a Monte Carlo trajectory (rnt, rnp, rng uniform in [0, 1))
void frameFromRandom(double rnt, double rnp, double rng, MolFrame &f);

// Orientation along the x axis (set in mobil2), used by the b2max search
extern MolFrame orientFrame;

/*
 * Item P4: atom data in the molecule frame, built once in mobil2 (setupPotentialData).
 * Without cutoff (config.in field 9 = 0) every term is summed over every atom (x .. dro12).
 * With cutoff rc:
 *  - an octree over the atoms (tx .. tc12, tree order) gives the far field: the atoms of the
 *    nodes near the gas exactly, the distant nodes by 14 pseudo-particles that reproduce their
 *    charge and c6 = 4 eps sigma^6 up to the quadrupole moment, with a smooth blend in between.
 *    A node is only replaced if all its atoms are beyond rc;
 *  - He: the opened atoms get the exact L-J and field, the pseudo-particles the field and the
 *    dispersion tail -c6/r^6;
 *  - N2: the exact site terms (L-J and charges of the 2 N sites and of the center) are summed over
 *    the atoms of the cells of size rc around the gas, weighted by the switching function S(r)
 *    between ron = rc - 2 A and rc; the octree gives the field and, weighted by 1 - S(r), the
 *    expansions of the site terms in s / r (quadrupole charge term, 2nd-order L-J).
 */
// Octree node. Internal nodes (more than TREE_LEAF atoms) also have 14
// pseudo-particles that reproduce the charge and the c6 = 4 eps sigma^6 of their atoms up to the
// quadrupole moment (index ps into the tree-order arrays tx .. tc12, after the atoms; c12 = 0).
const int TREE_LEAF = 16;
const int NPSEUDO = 14;
struct TreeNode {
	double c[3] = {0.0, 0.0, 0.0}, h = 0.0;       // center and half-size of the cube
	int first = 0, count = 0;                     // atoms [first, first + count) in tree order
	int child[8] = {0}, nchild = 0;
	int ps = -1;                                  // first pseudo-particle (internal nodes only)
	double dopen = 0.0, dfar = 0.0;               // blend: exact below dopen, pseudo above dfar
	double dopen2 = 0.0, dfar2 = 0.0;
};

struct PotData {
	unsigned int n = 0;
	AVec x, y, z, q, eox4, ro12, ro6, dro6, dro12;
	bool cutoff = false;
	double rc = 0.0, ron = 0.0, rc2 = 0.0, ron2 = 0.0, swd = 1.0;   // swd = (rc^2 - ron^2)^3
	double h = 1.0, x0 = 0.0, y0 = 0.0, z0 = 0.0;                   // cell size and grid origin
	int nx = 1, ny = 1, nz = 1;
	std::vector<int> cellStart;                                     // nx*ny*nz + 1 entries
	// far field (cutoff only): octree; tx .. tc12 hold the atoms in tree order (0 .. n-1) and then
	// the pseudo-particles of the internal nodes
	std::vector<TreeNode> nodes;
	AVec tx, ty, tz, tq, tc6, tc12;
};
extern PotData pd;

// Builds pd from the molecule (call after the orientation in mobil2). Returns false on error.
bool setupPotentialData();

// Switching function on r2 = r^2: S = 1 below ron, 0 above rc, C1 in between (CHARMM form),
// dS2 = dS / d(r^2). Written without branches (r^2 clamped to [ron^2, rc^2]) for SIMD loops.
inline void switchingClamped(const double r2, double &S, double &dS2){
	// clamp with ternaries, not fmin/fmax: without -ffast-math those do not vectorize (item P5)
	const double r2lo = (r2 > pd.ron2) ? r2 : pd.ron2;
	const double r2c = (r2lo < pd.rc2) ? r2lo : pd.rc2;
	const double a = pd.rc2 - r2c, b = r2c - pd.ron2;
	S = a * a * (pd.rc2 + 2.0 * r2c - 3.0 * pd.ron2) / pd.swd;
	dS2 = -6.0 * a * b / pd.swd;
}

// Range of cells around the point (qx, qy, qz) that can hold atoms closer than rc.
// Returns false if the point is so far from the molecule that there are none.
inline bool cellRange(const double qx, const double qy, const double qz, int lo[3], int hi[3]){
	const double c[3] = {(qx - pd.x0) / pd.h, (qy - pd.y0) / pd.h, (qz - pd.z0) / pd.h};
	const int nmax[3] = {pd.nx - 1, pd.ny - 1, pd.nz - 1};
	for (int d = 0; d < 3; d++){
		if (c[d] < -1.0 || c[d] > nmax[d] + 2.0) return false;
		const int i = (int)floor(c[d]);
		lo[d] = (i - 1 < 0) ? 0 : i - 1;
		hi[d] = (i + 1 > nmax[d]) ? nmax[d] : i + 1;
		if (lo[d] > hi[d]) return false;
	}
	return true;
}

/*
 * Far-field accumulator: electric field E (mol frame), its Jacobian J[i][j] = dE_i/dq_j, and NS
 * potential terms f with gradients g (mol frame). With the blend below E is not exactly a gradient
 * field, so J is kept in full (not symmetric) and is the exact derivative of the E that is used.
 */
template <int NS>
struct FarAcc {
	double E[3], J[3][3], f[NS], g[NS][3];
	void zero(){
		for (int i = 0; i < 3; i++){ E[i] = 0.0; for (int j = 0; j < 3; j++) J[i][j] = 0.0; }
		for (int s = 0; s < NS; s++){ f[s] = 0.0; g[s][0] = g[s][1] = g[s][2] = 0.0; }
	}
	// this += w A + (1 - w) B, with the gradient of the weight w (gw) in the derivatives
	void addBlend(const FarAcc &A, const FarAcc &B, const double w, const double gw[3]){
		for (int i = 0; i < 3; i++){
			E[i] += w * A.E[i] + (1.0 - w) * B.E[i];
			for (int j = 0; j < 3; j++) J[i][j] += w * A.J[i][j] + (1.0 - w) * B.J[i][j] + (A.E[i] - B.E[i]) * gw[j];
		}
		for (int s = 0; s < NS; s++){
			f[s] += w * A.f[s] + (1.0 - w) * B.f[s];
			for (int j = 0; j < 3; j++) g[s][j] += w * A.g[s][j] + (1.0 - w) * B.g[s][j] + (A.f[s] - B.f[s]) * gw[j];
		}
	}
};

// Sources (atoms or pseudo-particles) as arrays: position, charge, c6 and c12
struct SrcPtr {
	const double *x, *y, *z, *q, *c6, *c12;
};

// Per-thread buffer where the traversal gathers the sources, so that a single long loop
// (vectorized) evaluates them
struct SrcBuf {
	AVec x, y, z, q, c6, c12;
	size_t n = 0;
	void reserve(const size_t m){
		if (x.size() >= m) return;
		x.resize(m); y.resize(m); z.resize(m); q.resize(m); c6.resize(m); c12.resize(m);
	}
	void add(const int first, const int count){
		reserve(n + count);
		for (int i = 0; i < count; i++){
			const int j = first + i;
			x[n + i] = pd.tx[j]; y[n + i] = pd.ty[j]; z[n + i] = pd.tz[j];
			q[n + i] = pd.tq[j]; c6[n + i] = pd.tc6[j]; c12[n + i] = pd.tc12[j];
		}
		n += count;
	}
	SrcPtr ptr() const { return {x.data(), y.data(), z.data(), q.data(), c6.data(), c12.data()}; }
};

inline SrcPtr treeSources(){
	return {pd.tx.data(), pd.ty.data(), pd.tz.data(), pd.tq.data(), pd.tc6.data(), pd.tc12.data()};
}

/*
 * Barnes-Hut traversal with a smooth blend. A node far from q (d > dfar) is replaced by its
 * pseudo-particles; a node close to q (d < dopen) is opened (children, or its atoms if it is a
 * leaf); in between both are calculated and mixed with the smoothstep weight w(d), so that the
 * potential and the force stay continuous. dopen >= rc + node radius: a node is only replaced if
 * all its atoms are beyond the cutoff (so every pseudo-particle is beyond rc too).
 * kern(src, first, count, acc) adds the sources first .. first+count-1 of src to acc.
 * With buf, the sources that enter with weight 1 are gathered in buf (evaluated later in one
 * loop); without it (inside a blend) they are evaluated at once.
 */
template <int NS, class Kern>
void farTraverse(const int ni, const double q[3], FarAcc<NS> &out, Kern &kern, SrcBuf *buf){
	const TreeNode &nd = pd.nodes[ni];
	const double dx = q[0] - nd.c[0], dy = q[1] - nd.c[1], dz = q[2] - nd.c[2];
	const double d2 = dx * dx + dy * dy + dz * dz;
	const bool pseudo = (nd.ps >= 0 && d2 > nd.dopen2);
	if (pseudo && d2 < nd.dfar2){
		FarAcc<NS> A, B;
		A.zero(); B.zero();
		kern(treeSources(), nd.ps, NPSEUDO, A);
		for (int c = 0; c < nd.nchild; c++) farTraverse<NS>(nd.child[c], q, B, kern, (SrcBuf *)nullptr);
		const double d = sqrt(d2), L = nd.dfar - nd.dopen;
		const double t = (d - nd.dopen) / L;
		const double w = t * t * (3.0 - 2.0 * t);
		const double dw = 6.0 * t * (1.0 - t) / (L * d);
		const double gw[3] = {dw * dx, dw * dy, dw * dz};
		out.addBlend(A, B, w, gw);
		return;
	}
	if (pseudo || nd.nchild == 0){
		const int first = pseudo ? nd.ps : nd.first, count = pseudo ? NPSEUDO : nd.count;
		if (buf) buf->add(first, count);
		else kern(treeSources(), first, count, out);
		return;
	}
	for (int c = 0; c < nd.nchild; c++) farTraverse<NS>(nd.child[c], q, out, kern, buf);
}

// Far field at q: traversal from the root, then one loop over the gathered sources
template <int NS, class Kern>
void farField(const double q[3], FarAcc<NS> &out, Kern &kern){
	thread_local SrcBuf buf;
	buf.n = 0;
	out.zero();
	farTraverse<NS>(0, q, out, kern, &buf);
	kern(buf.ptr(), 0, (int)buf.n, out);
}

#endif /* HEADERS_MOLFRAME_HPP_ */
