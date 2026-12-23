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
#include <headers/molecule.hpp>
#include <headers/molframe.hpp>
#include <iostream>
#include <cmath>
#include <algorithm>

using namespace std;

MolFrame orientFrame;
PotData pd;

namespace {
// The 3 turns of rotate.cpp applied to one point
inline void turn(double ct, double st, double cp, double sp, double cg, double sg,
                 double &x, double &y, double &z){
	const double x1 = ct * x - st * y, y1 = st * x + ct * y;     // about z by theta
	const double z2 = cp * z - sp * y1, y2 = sp * z + cp * y1;   // in the (z, y) plane by phi
	x = cg * x1 - sg * y2;                                       // about z by gamma
	y = sg * x1 + cg * y2;
	z = z2;
}
}

void frameFromAngles(double th, double ph, double ga, MolFrame &f){
	const double ct = cos(th), st = sin(th), cp = cos(ph), sp = sin(ph), cg = cos(ga), sg = sin(ga);
	// columns of R: images of the unit vectors
	for (int c = 0; c < 3; c++){
		double x = (c == 0), y = (c == 1), z = (c == 2);
		turn(ct, st, cp, sp, cg, sg, x, y, z);
		f.R[0][c] = x; f.R[1][c] = y; f.R[2][c] = z;
	}
}

// phi = asin(2 rnp - 1) + pi/2 gives orientations uniformly distributed on the sphere
void frameFromRandom(double rnt, double rnp, double rng, MolFrame &f){
	frameFromAngles(rnt * 2.0 * pi, asin((rnp * 2.0) - 1.0) + (pi / 2.0), rng * 2.0 * pi, f);
}

namespace {

// Opening parameters of the far field: a node of radius a is replaced by its pseudo-particles
// beyond dfar = (1 + TREE_BLEND) * dopen, with dopen = max(a / TREE_THETA, rc + a).
const double TREE_THETA = 0.35;
const double TREE_BLEND = 0.15;

// Unit pseudo-particle positions: 6 face centers and 8 corners of the cube
const double PU[NPSEUDO][3] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1},
	{-1, -1, -1}, {-1, -1, 1}, {-1, 1, -1}, {-1, 1, 1}, {1, -1, -1}, {1, -1, 1}, {1, 1, -1}, {1, 1, 1}};

// P = B^T (B B^T)^-1 (14 x 10): minimum-norm weights that reproduce the moments
// [1, x, y, z, xx, yy, zz, xy, xz, yz] of the unit pseudo-particles
double PM[NPSEUDO][10];

void momentRow(const double u[3], double b[10]){
	b[0] = 1.0; b[1] = u[0]; b[2] = u[1]; b[3] = u[2];
	b[4] = u[0] * u[0]; b[5] = u[1] * u[1]; b[6] = u[2] * u[2];
	b[7] = u[0] * u[1]; b[8] = u[0] * u[2]; b[9] = u[1] * u[2];
}

void buildPseudoMatrix(){
	double B[NPSEUDO][10], G[10][20];
	for (int k = 0; k < NPSEUDO; k++) momentRow(PU[k], B[k]);
	for (int i = 0; i < 10; i++)
		for (int j = 0; j < 10; j++){
			G[i][j] = 0.0;
			for (int k = 0; k < NPSEUDO; k++) G[i][j] += B[k][i] * B[k][j];
			G[i][10 + j] = (i == j) ? 1.0 : 0.0;
		}
	// Gauss-Jordan inverse with partial pivoting
	for (int c = 0; c < 10; c++){
		int piv = c;
		for (int i = c + 1; i < 10; i++) if (fabs(G[i][c]) > fabs(G[piv][c])) piv = i;
		for (int j = 0; j < 20; j++) std::swap(G[c][j], G[piv][j]);
		const double d = G[c][c];
		for (int j = 0; j < 20; j++) G[c][j] /= d;
		for (int i = 0; i < 10; i++) if (i != c){
			const double f = G[i][c];
			for (int j = 0; j < 20; j++) G[i][j] -= f * G[c][j];
		}
	}
	for (int k = 0; k < NPSEUDO; k++)
		for (int m = 0; m < 10; m++){
			PM[k][m] = 0.0;
			for (int i = 0; i < 10; i++) PM[k][m] += B[k][i] * G[i][10 + m];
		}
}

// Recursive octree over idx[first, first + count)
void buildNode(const int ni, std::vector<int> &idx, std::vector<int> &tmp, const int depth){
	TreeNode nd = pd.nodes[ni];
	if (nd.count <= TREE_LEAF || depth > 30) return;
	int cnt[8] = {0}, start[8];
	auto octant = [&](const int a){
		return (molecule->ox[a] >= nd.c[0] ? 1 : 0) + (molecule->oy[a] >= nd.c[1] ? 2 : 0) + (molecule->oz[a] >= nd.c[2] ? 4 : 0);
	};
	for (int i = nd.first; i < nd.first + nd.count; i++) cnt[octant(idx[i])]++;
	start[0] = nd.first;
	for (int o = 1; o < 8; o++) start[o] = start[o - 1] + cnt[o - 1];
	int pos[8];
	for (int o = 0; o < 8; o++) pos[o] = start[o];
	for (int i = nd.first; i < nd.first + nd.count; i++) tmp[pos[octant(idx[i])]++] = idx[i];
	for (int i = nd.first; i < nd.first + nd.count; i++) idx[i] = tmp[i];
	for (int o = 0; o < 8; o++){
		if (cnt[o] == 0) continue;
		TreeNode ch;
		ch.h = nd.h / 2.0;
		ch.c[0] = nd.c[0] + ((o & 1) ? ch.h : -ch.h);
		ch.c[1] = nd.c[1] + ((o & 2) ? ch.h : -ch.h);
		ch.c[2] = nd.c[2] + ((o & 4) ? ch.h : -ch.h);
		ch.first = start[o];
		ch.count = cnt[o];
		pd.nodes.push_back(ch);
		const int ci = (int)pd.nodes.size() - 1;
		pd.nodes[ni].child[pd.nodes[ni].nchild++] = ci;
		buildNode(ci, idx, tmp, depth + 1);
	}
}

void buildTree(){
	const unsigned int n = numberOfAtoms;
	buildPseudoMatrix();
	double mn[3] = {1e300, 1e300, 1e300}, mx[3] = {-1e300, -1e300, -1e300};
	for (unsigned int i = 0; i < n; i++){
		const double p[3] = {molecule->ox[i], molecule->oy[i], molecule->oz[i]};
		for (int d = 0; d < 3; d++){ mn[d] = fmin(mn[d], p[d]); mx[d] = fmax(mx[d], p[d]); }
	}
	TreeNode root;
	double h = 0.0;
	for (int d = 0; d < 3; d++){ root.c[d] = 0.5 * (mn[d] + mx[d]); h = fmax(h, 0.5 * (mx[d] - mn[d])); }
	root.h = h * (1.0 + 1e-9) + 1e-12;
	root.first = 0;
	root.count = (int)n;
	pd.nodes.clear();
	pd.nodes.push_back(root);
	std::vector<int> idx(n), tmp(n);
	for (unsigned int i = 0; i < n; i++) idx[i] = (int)i;
	buildNode(0, idx, tmp, 0);

	pd.tx.resize(n); pd.ty.resize(n); pd.tz.resize(n); pd.tq.resize(n); pd.tc6.resize(n); pd.tc12.resize(n);
	for (unsigned int j = 0; j < n; j++){
		const int i = idx[j];
		pd.tx[j] = molecule->ox[i]; pd.ty[j] = molecule->oy[i]; pd.tz[j] = molecule->oz[i];
		pd.tq[j] = molecule->charge[i];
		pd.tc6[j] = molecule->eox4[i] * molecule->ro6lj[i];
		pd.tc12[j] = molecule->eox4[i] * molecule->ro12lj[i];
	}

	// pseudo-particles of the internal nodes (appended to the tree-order arrays, c12 = 0) and
	// opening distances
	for (TreeNode &nd : pd.nodes){
		const double a = nd.h * sqrt(3.0);
		nd.dopen = fmax(a / TREE_THETA, pd.rc + a);
		nd.dfar = (1.0 + TREE_BLEND) * nd.dopen;
		nd.dopen2 = nd.dopen * nd.dopen;
		nd.dfar2 = nd.dfar * nd.dfar;
		if (nd.nchild == 0) continue;
		// moments of q and c6 about the center, scaled by the pseudo-particle distance h
		double mq[10] = {0.0}, mc[10] = {0.0};
		for (int j = nd.first; j < nd.first + nd.count; j++){
			const double u[3] = {(pd.tx[j] - nd.c[0]) / nd.h, (pd.ty[j] - nd.c[1]) / nd.h, (pd.tz[j] - nd.c[2]) / nd.h};
			double b[10];
			momentRow(u, b);
			for (int m = 0; m < 10; m++){ mq[m] += pd.tq[j] * b[m]; mc[m] += pd.tc6[j] * b[m]; }
		}
		nd.ps = (int)pd.tx.size();
		for (int k = 0; k < NPSEUDO; k++){
			double wq = 0.0, wc = 0.0;
			for (int m = 0; m < 10; m++){ wq += PM[k][m] * mq[m]; wc += PM[k][m] * mc[m]; }
			pd.tx.push_back(nd.c[0] + nd.h * PU[k][0]);
			pd.ty.push_back(nd.c[1] + nd.h * PU[k][1]);
			pd.tz.push_back(nd.c[2] + nd.h * PU[k][2]);
			pd.tq.push_back(wq);
			pd.tc6.push_back(wc);
			pd.tc12.push_back(0.0);
		}
	}
}

} // namespace

bool setupPotentialData(){
	const unsigned int n = numberOfAtoms;
	pd.n = n;
	pd.cutoff = (ljcutoff > 0.0);
	// N2: the sites are up to bond/2 = 0.55 A from the center; every atom closer than 2*romax
	// to a site (used for dmax) must be inside the cutoff
	const double needed = 2.0 * romax + ((gas == 2) ? 0.5488e-10 : 0.0) + 0.1e-10;
	if (pd.cutoff){
		pd.rc = ljcutoff * 1.0e-10;
		pd.ron = pd.rc - 2.0e-10;
		if (pd.rc < needed || pd.ron <= 0.0){
			cerr << "Error: L-J cutoff (config.in field 9) = " << ljcutoff << " A is too small; it must be at least "
			     << ceil(fmax(needed, 2.1e-10) * 1e10 * 10.0) / 10.0 << " A for this molecule (2 x largest sigma"
			     << ((gas == 2) ? " + N2 half bond" : "") << " + 0.1 A)\n";
			return false;
		}
	} else {
		// exact sum: a single cell holds every atom
		pd.rc = pd.ron = 0.0;
	}
	pd.rc2 = pd.rc * pd.rc;
	pd.ron2 = pd.ron * pd.ron;
	pd.swd = pow(pd.rc2 - pd.ron2, 3);
	if (!pd.cutoff) pd.swd = 1.0;

	// grid of cells of size rc over the bounding box of the molecule
	double mn[3] = {1e300, 1e300, 1e300}, mx[3] = {-1e300, -1e300, -1e300};
	for (unsigned int i = 0; i < n; i++){
		const double p[3] = {molecule->ox[i], molecule->oy[i], molecule->oz[i]};
		for (int d = 0; d < 3; d++){ mn[d] = fmin(mn[d], p[d]); mx[d] = fmax(mx[d], p[d]); }
	}
	pd.h = pd.cutoff ? pd.rc : 1.0;
	pd.x0 = mn[0]; pd.y0 = mn[1]; pd.z0 = mn[2];
	int dims[3];
	for (int d = 0; d < 3; d++) dims[d] = pd.cutoff ? (int)floor((mx[d] - mn[d]) / pd.h) + 1 : 1;
	pd.nx = dims[0]; pd.ny = dims[1]; pd.nz = dims[2];
	const int ncell = pd.nx * pd.ny * pd.nz;

	// counting sort of the atoms by cell
	std::vector<int> cellOf(n);
	pd.cellStart.assign(ncell + 1, 0);
	for (unsigned int i = 0; i < n; i++){
		int c[3];
		const double p[3] = {molecule->ox[i], molecule->oy[i], molecule->oz[i]};
		for (int d = 0; d < 3; d++){
			c[d] = pd.cutoff ? (int)floor((p[d] - mn[d]) / pd.h) : 0;
			c[d] = std::max(0, std::min(dims[d] - 1, c[d]));
		}
		cellOf[i] = (c[2] * pd.ny + c[1]) * pd.nx + c[0];
		pd.cellStart[cellOf[i] + 1]++;
	}
	for (int c = 0; c < ncell; c++) pd.cellStart[c + 1] += pd.cellStart[c];
	std::vector<int> fill(pd.cellStart.begin(), pd.cellStart.end() - 1);
	pd.x.resize(n); pd.y.resize(n); pd.z.resize(n); pd.q.resize(n);
	pd.eox4.resize(n); pd.ro12.resize(n); pd.ro6.resize(n); pd.dro6.resize(n); pd.dro12.resize(n);
	for (unsigned int i = 0; i < n; i++){
		const int j = fill[cellOf[i]]++;
		pd.x[j] = molecule->ox[i]; pd.y[j] = molecule->oy[i]; pd.z[j] = molecule->oz[i];
		pd.q[j] = molecule->charge[i];
		pd.eox4[j] = molecule->eox4[i]; pd.ro12[j] = molecule->ro12lj[i]; pd.ro6[j] = molecule->ro6lj[i];
		pd.dro6[j] = molecule->dro6[i]; pd.dro12[j] = molecule->dro12[i];
	}

	if (pd.cutoff) buildTree();

	if (pd.cutoff && gas == 2)
		cout << "Potential: exact L-J and N2 site charges within rc = " << ljcutoff << " A (" << ncell
		     << " cells, blended from " << ljcutoff - 2.0 << " A); beyond rc, N2 quadrupole and L-J expansion;"
		     << " field and far terms by atoms and multipoles (octree, " << pd.nodes.size() << " nodes)\n";
	else if (pd.cutoff)
		cout << "Potential: exact L-J and field for every atom within rc = " << ljcutoff
		     << " A (and nearby nodes); farther nodes by multipoles (octree, " << pd.nodes.size() << " nodes)\n";
	else
		cout << "Potential: exact sum over every atom\n";
	return true;
}
