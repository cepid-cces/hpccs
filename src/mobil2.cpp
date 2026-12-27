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
 * Mobility and cross section by the trajectory method (MOBIL2 of MOBCAL): orients the molecule,
 * finds the largest impact parameter of each velocity (b2max), integrates over velocity, impact
 * parameter and orientation by Monte Carlo, and calculates the averages.
 *
 * Returns 0 = success; 1 = b2max search failed; 2 = orientation failed; 3 = too many
 * trajectories excluded; 4 = invalid L-J cutoff; 5 = no trajectory was deflected.
 *
 * Corrections in this file (item numbers: see readthedocs/corrections.rst):
 * - Item 1.3: trajectories that do not conserve energy are repeated with a smaller time step and,
 *   if they still fail, excluded, with their block renormalized. Above failwarn (1 %) there is a
 *   warning; above failmax (5 %) the calculation stops.
 * - Item 1.4: step-limit trajectories have their own counter, and failures of the b2max search
 *   are no longer added to the Monte Carlo ones.
 * - Item 1.8: the table cosx grows with the molecule and its index is checked before each write.
 *   Before, cosx[2500] was written one position past the end.
 * - Item 1.10: a molecule whose farthest atom is exactly on the x axis no longer gives acos(0/0)
 *   = NaN in the orientation, and a NaN is now detected as a failure.
 * - Zero-charge ions: if no trajectory is deflected, the result is an error and not CCS = 0.
 * - The refinement of b2max stops with an error at the same limit of b as the main search;
 *   before, it had no limit.
 * - Items P8 and P10: parallel b2max search and counter-based random numbers (see below).
 */

#include <headers/globals.hpp>
#include <headers/constants.hpp>
#include <headers/rotate.hpp>
#include <headers/gsang.hpp>
#include <headers/molframe.hpp>
#include <headers/philox.hpp>
#include <headers/potentialHe.hpp>
#include <headers/potentialN2.hpp>
#include <iostream>
#include <omp.h>
#include <cmath>
#include <vector>
#include <algorithm>
#if defined(__INTEL_COMPILER)
#include <aligned_new>
#else
#include <new>
#endif
using namespace std;

int mobil2(){


    double *q1st, *q2st, *pgst, *wgst, *b2max;
    double *om11st, *om12st, *om13st, *om22st;
    double pot, ayst,term, w, r, rnb,ddd;
    double mom11st, mom12st, mom13st, mom22st;
	double rxy, rzy, rmax, sdom11st, best, cest;
	double dbst2, b, bst2, delta, gst, ang;
    double tst, tst3, u2, v, sum, sum1, sum2,temp, temp1;
    double f, dgst, dbst22, gst2, gstt, hold, hold1, hold2;
    int i,ihold, irn, ig, im, ic, ibst;
    unsigned int iatom, total;
    double top,dt1,dt2,e0, qerqw;
    double *ang_vec;
    double *temp_vec2;
    double *temp1_vec2;
    unsigned char *ok_vec;
    int itn_inp = itn * inp, id;

    trajlost = 0;
    total =  itn * inp * imp;
	// Per-velocity (inp) and per-cycle (itn) accumulators
    q1st = new double [inp]();
    q2st = new double [inp]();
    pgst = new double [inp]();
    wgst = new double [inp]();
    b2max = new double [inp]();

    om11st = new double [itn]();
    om12st = new double [itn]();
    om13st = new double [itn]();
    om22st = new double [itn]();


    ihold = 0;
    rmax = 0.0;


//     determine maximum extent and orientate along x axis
	for (iatom = 0; iatom < numberOfAtoms; iatom++){
        r = sqrt((molecule->ox[iatom] * molecule->ox[iatom])
        		+ (molecule->oy[iatom] * molecule->oy[iatom])
        		+ (molecule->oz[iatom] * molecule->oz[iatom]));

        if(r > rmax){
            rmax = r;
            ihold = iatom;
        }
	}

    // Item 1.10: molecule already aligned with the x axis.
    // Rotation in the zy plane that brings the farthest atom to z = 0.
    // If that atom is already on the x axis (rzy = 0), no rotation is
    // needed: acos(oz/rzy) would be acos(0/0) = NaN and would spread to
    // every coordinate.
    rzy = sqrt((molecule->oy[ihold] * molecule->oy[ihold])
    		+ (molecule->oz[ihold] * molecule->oz[ihold]));
    if (rzy > 0.0){
        // clamp: rounding can push the ratio slightly outside [-1, 1]
        phi = acos(fmax(-1.0, fmin(1.0, molecule->oz[ihold] / rzy)));
        phi += (pi / 2.0);
        if(molecule->oy[ihold] < 0.0) phi = (2.0 * pi) - phi;
        phi = (2.0 * pi) - phi;
    } else {
        phi = 0.0;
    }
    theta = 0.0;
    agamma = 0.0;
    rotate();

    // Rotation in the xy plane that brings the farthest atom to +x.
    // rxy is only 0 when rmax = 0 (single atom at the center of mass).
    rxy = sqrt((molecule->fx[ihold] * molecule->fx[ihold])
		+ (molecule->fy[ihold] * molecule->fy[ihold]));
    if (rxy > 0.0){
        agamma = acos(fmax(-1.0, fmin(1.0, molecule->fx[ihold] / rxy)));
        if(molecule->fy[ihold] < 0.0) agamma = (2.0 * pi) - agamma;
        agamma = (2.0 * pi) - agamma;
    } else {
        agamma = 0.0;
    }
    rotate();

//*************************************************************************************************************************************
    // Written as "not (all conditions OK)" so that a NaN also counts as a
    // failure (every comparison with NaN is false). With rmax = 0 there is
    // nothing to orient and the check is skipped.
    hold = (rmax > 0.0) ? molecule->fx[ihold] / rmax : 1.0;
    if(!(hold >= 0.9999999999 && hold <= 1.0000000001
    && fabs(molecule->fy[ihold]) <= 1.0e-20 && fabs(molecule->fz[ihold]) <= 1.0e-20)){
    	cout << "Problem orientating along x axis " << "\n";

    for (iatom = 0; iatom < numberOfAtoms; iatom++){
        hold = sqrt((molecule->fx[iatom] * molecule->fx[iatom])
        		+ (molecule->fy[iatom] * molecule->fy[iatom])
        		+ (molecule->fz[iatom] * molecule->fz[iatom]));
        cout << iatom << "\t" << molecule->fx[iatom] << "\t" << molecule->fy[iatom] << "\t" <<  molecule->fz[iatom] << "\t" << hold << "\n";
    }
    	return 2;
	}

    // Item P3-B: orientation along x as a matrix (molecule->fx = R * ox), used by the b2max
    // search. Item P4: atom data in the molecule frame, sorted by cell (built once).
    frameFromAngles(theta, phi, agamma, orientFrame);
    if (!setupPotentialData()) return 4;

//   Determine rmax, emax, and r00 along x, y, and z directions
    irn = 1000;
    ddd = (rmax + romax) / float(irn);

//   Set-up integration over gst

    tst = xk * temperature / eo;
    tst3 = pow(tst,3);
    dgst = 5.0e-7 * 6.0 * sqrt(tst);
    gst = dgst;
    sum = 0.0;
    sum1 = 0.0;
    sum2 = 0.0;

    for (i = 1; i <= inp; ++i){
        sum1 += sqrt(float(i));
    }

     for (i = 0; i < inp; ++i){
        hold1 = sqrt(float(i + 1));
        hold2 = sqrt(float(i));
        sum2 += hold2;
        wgst[i] = hold1 / sum1;
        gstt = tst3 * (sum2 + (hold1 / 2.0)) /sum1;
        do{
        	sum += exp(-gst * gst/tst) * pow(gst,5) * dgst;
        	gst += dgst;
        	if(sum > gstt) pgst[i] = gst - (dgst / 2.0);
        }while(sum < gstt);
     }

//   determine b2max
    dbst2 = 1.0;
    dbst22 = dbst2 / 10.0;

    // item 1.8: table of 1 - cos(deflection) indexed by ibst, with b = ro * sqrt(ibst * dbst2).
    // Its size is at least 2500 (b up to 50 ro, the MOBCAL value) and large enough for
    // b up to 3 (rmax + romax), so that large, highly charged ions do not run out of room.
    // The index is checked BEFORE each write (the old code wrote cosx[2500], one past the end).
    const double bLimit = fmax(sqrt(2500.0 * dbst2) * ro, 3.0 * (rmax + romax));
    const int maxbst = std::max(2500, (int)ceil((bLimit / ro) * (bLimit / ro) / dbst2));
    std::vector<double> cosx(maxbst, 0.0);

    // same search for both gases (the two copies of this loop were identical)
    double (*scatter)(const double, const double) = gsangHe;
    if (gas == 2) scatter = gsangN2;

	/*
	 * Item P8:
	 * - the first (fastest) velocity starts at b = B2MAX_START * rmax (rmax = largest distance of an
	 *   atom from the center of mass) instead of b = 0. Inside the molecule the deflection is large,
	 *   so the search does not stop there; the old start, int(rmaxx / ro) - 6 with rmaxx = 0, made it
	 *   run trajectories through the whole molecule (the most expensive ones);
	 * - the trajectories are calculated in batches of consecutive points, in parallel, and the
	 *   decisions are taken in the same order as in the serial search, so the result does not
	 *   depend on the number of threads. The values of cosx calculated beyond the stopping point
	 *   are restored, because the next velocity reads cosx below its start (as in the serial code).
	 */
	const double B2MAX_START = 1.0;
	const int nbatch = std::max(1, omp_get_max_threads());
	std::vector<double> bAng(nbatch), bSaved(nbatch), bB2(nbatch);

	for (ig = inp -1; ig >= 0; --ig){
		gst2 = pgst[ig] * pgst[ig];
		v = sqrt((gst2 * eo) /(0.5 * mu));
		const double rstart = B2MAX_START * rmax / ro;
		int start = (ig == inp - 1) ? int(rstart * rstart / dbst2) - 6 : int(b2max[ig + 1] / dbst2) - 6;
		if (start < 0) start = 0;
		// the window of 5 points is first checked at index fillEnd (points before it are only
		// calculated); for the next velocities the window may use values of the previous one, as
		// in the serial code (index 5 is the old fixed value)
		const int fillEnd = (ig == inp - 1) ? start + 5 : 5;

		int found = -1, next = start;
		while (found < 0){
			const int m = std::min(nbatch, maxbst - next);
			if (m <= 0){
				cerr << "Error: b2max search did not converge for velocity point " << (ig + 1)
				     << " of " << inp << ": the gas is still deflected at b = "
				     << ro * sqrt(dbst2 * (maxbst - 1)) * 1.0e10 << " A (limit of " << maxbst
				     << " points; largest distance of an atom from the center of mass = "
				     << rmax * 1.0e10 << " A)\n";
				return 1;
			}
			for (int k = 0; k < m; k++) bSaved[k] = cosx[next + k];
			#pragma omp parallel for schedule(dynamic, 1)
			for (int k = 0; k < m; k++){
				const double bk = ro * sqrt(dbst2 * float(next + k));
				cosx[next + k] = 1.0 - cos(scatter(v, bk));
			}
			for (int k = 0; k < m; k++){
				const int i = next + k;
				if (i >= fillEnd && cosx[i] < cmin && cosx[i - 1] < cmin && cosx[i - 2] < cmin
				    && cosx[i - 3] < cmin && cosx[i - 4] < cmin){
					found = i;
					for (int r = k + 1; r < m; r++) cosx[next + r] = bSaved[r];   // as if never calculated
					break;
				}
			}
			next += m;
		}
		ibst = found;

		// refinement: first b^2 = (found - 5) dbst2 + n dbst22 (n = 1, 2, ...) with a negligible
		// deflection; the values of b^2 are accumulated as in the serial code
		// (volatile: with -ffast-math the compiler would otherwise turn the sum into
		// b2 + (k+1) dbst22, which rounds differently from the serial accumulation)
		// The refinement stops with an error at the same b limit as the main search above
		// (before, this loop had no limit).
		const double b2limit = maxbst * dbst2;
		volatile double b2cur = float(found - 5) * dbst2;
		bool done = false;
		while (!done){
			for (int k = 0; k < nbatch; k++){ b2cur = b2cur + dbst22; bB2[k] = b2cur; }
			#pragma omp parallel for schedule(dynamic, 1)
			for (int k = 0; k < nbatch; k++) bAng[k] = 1.0 - cos(scatter(v, ro * sqrt(bB2[k])));
			for (int k = 0; k < nbatch; k++){
				if (!(bAng[k] > cmin)){ b2max[ig] = bB2[k]; done = true; break; }
				if (bB2[k] >= b2limit){
					cerr << "Error: b2max refinement did not converge for velocity point " << (ig + 1)
					     << " of " << inp << ": the gas is still deflected at b = "
					     << ro * sqrt(bB2[k]) * 1.0e10 << " A (limit of the search)\n";
					return 1;
				}
			}
		}
	}


/*
 *  Calculate Omega(1,1)*, Omega(1,2)*, Omega(1,3)*, and Omega(2,2)*
 *  by integrating Q(1)* or Q(2)* over all orientations, and initial
 *  relative velocities.
 *
 */


	/*
	 * Item P10: the 4 random numbers of trajectory id (impact parameter and
	 * the 3 orientation angles) come from a counter-based generator
	 * (Philox4x32-10, headers/philox.hpp) keyed by RNG_KEY and indexed by
	 * id, computed inside the parallel loop. Before, 4 Mersenne Twister
	 * streams were pre-generated serially into 4 arrays of total doubles,
	 * plus 3 arrays for v, b and b2max. Now only the deflection angle and a
	 * validity flag are kept per trajectory (9 bytes instead of 76); the
	 * block sums below still run serially in the original order, so the
	 * result does not depend on the number of threads.
	 */
	const uint32_t RNG_KEY0 = 5013486u, RNG_KEY1 = 0u;

/*******  Monte Carlo Integration ******/
    ang_vec = new double[total]();
    ok_vec = new unsigned char[total]();
    temp_vec2 = new double[itn_inp]();
    temp1_vec2 = new double[itn_inp]();

	// gas was validated in main: only 1 (He) or 2 (N2) reach this point
	double (*gsang)(double, double, double, double, double, unsigned int, double, int *);
	if (gas == 2) gsang = gsangN2;
	else gsang = gsangHe;

	/*
	 * Items 1.3 and 1.4: a trajectory that does not conserve energy is
	 * repeated with the same impact parameter and orientation, halving the
	 * time step (up to maxretry times). If it still fails it is excluded
	 * (ok_vec = 0) and the block it belongs to is renormalized below.
	 * The counters are reduced instead of being updated inside gsang.
	 */
	int nretried = 0, nfail = 0, nsteplimit = 0, nnotstarted = 0;
	#pragma omp parallel for private(id,ang) schedule(dynamic) reduction(+:nretried,nfail,nsteplimit,nnotstarted)
	for (id = 0; id < total; ++id){
		int st;
		double dtscale = 1.0;
		// id = (ic * inp + ig) * imp + im
		const int igt = (id / imp) % inp;
		const double vt = sqrt((pgst[igt] * pgst[igt] * eo) / (0.5 * mu));
		double u[4];
		philox::uniform4(uint32_t(id), RNG_KEY0, RNG_KEY1, u);
		const double bt = ro * sqrt(u[0] * (b2max[igt]));
		ang = gsang(vt,bt,u[1],u[2],u[3],numberOfAtoms,dtscale,&st);
		for (int k = 0; k < maxretry && st == TRAJ_ENERGY_FAIL; ++k){
			dtscale *= 0.5;
			ang = gsang(vt,bt,u[1],u[2],u[3],numberOfAtoms,dtscale,&st);
		}
		if (dtscale < 1.0) nretried++;
		if (st == TRAJ_STEP_LIMIT) nsteplimit++;
		if (st == TRAJ_NOT_STARTED) nnotstarted++;

		if (st == TRAJ_ENERGY_FAIL){
			nfail++;
			ok_vec[id] = 0;
			ang_vec[id] = 0.0;
		}else{
			ok_vec[id] = 1;
			ang_vec[id] = ang;
		}
	}

	// trajlost now holds only the Monte Carlo trajectories excluded after
	// the retries (the b2max search no longer adds to it, item 2.4)
	trajlost = nfail;
	trajretried = nretried;
	trajsteplimit = nsteplimit;
	trajnotstarted = nnotstarted;
	ifailc = nfail;

	for(int i = 0; i < total / imp; i++){
	  double count = 0, count1 = 0;
	  int nok = 0;
	  const double b2 = b2max[i % inp];   // block i = ic * inp + ig
	  for (int j = 0; j < imp; j++){
	     const int jd = i * imp + j;
	     if (!ok_vec[jd]) continue;      // excluded: contributes 0
	     const double a = ang_vec[jd];
	     count += ((1.0 - cos(a)) * b2 / float(imp));
	     count1 += (1.5 * (sin(a) * sin(a)) * b2 / float(imp));
	     nok++;
	  }
	  // Renormalize when trajectories were excluded: average over the nok
	  // valid ones instead of imp. Without exclusions nothing changes.
	  if (nok > 0 && nok < imp){
	     count *= float(imp) / nok;
	     count1 *= float(imp) / nok;
	  }
	  temp_vec2[i] = count;
	  temp1_vec2[i] = count1;
	}

id= 0;

	for (ic = 0; ic < itn; ++ic){
		for (ig = 0; ig < inp; ++ig){
			om11st[ic] += temp_vec2[id] * wgst[ig];
			om12st[ic] += temp_vec2[id] * pgst[ig] * pgst[ig] * wgst[ig] * (1.0 / (3.0 * tst));
			om13st[ic] += temp_vec2[id] * (pow(pgst[ig],4)) * wgst[ig] * (1.0 / (12.0 * tst * tst));
			om22st[ic] += temp1_vec2[id] * pgst[ig] * pgst[ig] * wgst[ig] * (1.0 / (3.0 * tst));
			q1st[ig] += temp_vec2[id];
			q2st[ig] += temp1_vec2[id];
			id++;
		}
	}
/* End of Monte Carlo */

    // Item 1.3: fraction of excluded trajectories: warn above failwarn, abort above failmax
    double failfrac = double(ifailc) / double(total);
    bool toomanyfail = (failfrac > failmax);
    if (toomanyfail){
    	cerr << "Error: " << ifailc << " of " << total << " trajectories (" << 100.0 * failfrac
    	     << "%) did not conserve energy even with a smaller time step; limit is "
    	     << 100.0 * failmax << "%\n";
    }else if (failfrac > failwarn){
    	cerr << "Warning: " << ifailc << " of " << total << " trajectories (" << 100.0 * failfrac
    	     << "%) excluded because they did not conserve energy\n";
    }

    // Zero-charge ions: no trajectory was deflected (no charge and no L-J parameters), so the
    // cross section would be 0 and the mobility infinite
    bool nodeflection = true;
    for (ic = 0; ic < itn; ++ic) if (om11st[ic] > 0.0) nodeflection = false;
    if (nodeflection && !toomanyfail){
    	cerr << "Error: no trajectory was deflected by the ion; check the charges in the PQR file "
    	     << "and the L-J parameters of its elements\n";
    }

    if(!toomanyfail && !nodeflection){
//   Calculate running averages

    hold1 = 0.0;
    hold2 = 0.0;
    for (ic = 0; ic < itn; ++ic){
        temp = 1.0 / (mconst / (sqrt(temperature) * om11st[ic] * pi * ro * ro));
        hold1 += om11st[ic];
        hold2 += temp;
    }

    mom11st = 0.0;
    mom12st = 0.0;
    mom13st = 0.0;
    mom22st = 0.0;
    for (ic = 0; ic < itn; ++ic){
        mom11st += om11st[ic];
        mom12st += om12st[ic];
        mom13st += om13st[ic];
        mom22st += om22st[ic];
    }

    mom11st /= float(itn);
    mom12st /= float(itn);
    mom13st /= float(itn);
    mom22st /= float(itn);
    sdom11st = 0.0;
    for (ic = 0; ic < itn; ++ic){
        hold = mom11st - om11st[ic];
        sdom11st += (hold * hold);
    }

    sdom11st = sqrt(sdom11st / float(itn));
    //sterr = sdom11st / sqrt(float(itn));

    cs = mom11st * pi * ro * ro;
    sdevpc = (100.0 * sdom11st)/mom11st;

//   Use omegas to obtain higher order correction factor to mobility
     ayst = mom22st / mom11st;
     best = ((5.0 * mom12st) - (4.0 * mom13st)) / mom11st;
     cest = mom12st/mom11st;
     term = ((4.0 * ayst) / (15.0)) + (0.5 * (pow((m2-m1),2)) / (m1 * m2));
     u2 = term - (0.08333 * (2.4 * best + 1.0) * (m1 / m2));
     w = (m1 / m2);
     delta = ((pow(((6.0 * cest)-5.0),2)) * w) / (60.0 * (1.0 + u2));
     f = 1.0 / (1.0 - delta);
     mob = (mconst * f)/(sqrt(temperature) * cs);
    }

      //Free allocated variables
      delete[] q1st;
	  delete[] q2st;
	  delete[] pgst;
	  delete[] wgst;
	  delete[] b2max;
	  delete[] om11st;
	  delete[] om12st;
	  delete[] om13st;
	  delete[] om22st;

	  delete[] ang_vec;
	  delete[] ok_vec;
	  delete[] temp_vec2;
	  delete[] temp1_vec2;

    // 3 = too many trajectories excluded (energy not conserved)
    // 5 = no trajectory was deflected (no interaction with the gas)
    if (toomanyfail) return 3;
    return nodeflection ? 5 : 0;

}

