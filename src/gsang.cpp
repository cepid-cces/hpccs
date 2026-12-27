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
 * Classical trajectory of one gas atom or molecule; returns the scattering angle. There are two
 * versions for each gas:
 * - with rnt, rnp, rng: random orientation, used by the Monte Carlo integration;
 * - with only v and x: molecule oriented along x, used by the b2max search.
 *
 * Corrections in this file (item numbers: see readthedocs/corrections.rst):
 * - Item 1.2: the search for the start position uses the real extent of the molecule along y
 *   (ymin, ymax) in the orientation of the trajectory. Before, both were 0 in the Monte Carlo
 *   versions, and trajectories that would hit an elongated molecule were given up.
 * - Item 1.3: a trajectory that does not conserve energy within 1 % is reported in status, and
 *   mobil2() repeats it with a smaller time step (dtscale) or excludes it. Before, its angle
 *   entered the average.
 * - Item 1.4: at the step limit the angle pi/2 is accepted only if energy is conserved.
 * - Items 1.3 and 1.4 apply to the Monte Carlo versions; the b2max versions keep the original
 *   behavior (pi/2 at the step limit, no repetition).
 * - Zero-charge ions: the b2max versions return 0 when the potential is too small at every start
 *   position. Before, the loop never ended and kept printing the same message.
 * - Items P3-B and P8: the molecule is not rotated (see molframe.hpp) and the state of the
 *   integrator is local, so trajectories can run in parallel.
 */

#include <headers/constants.hpp>
#include <headers/globals.hpp>
#include <headers/diffeq_deriv.hpp>
#include <headers/potentialHe.hpp>
#include <headers/potentialN2.hpp>
#include <headers/molframe.hpp>
#include <headers/molecule.hpp>
#include <headers/gsang.hpp>
#include <iostream>
#include <cmath>
#if defined(__INTEL_COMPILER)
#include <aligned_new>
#else
#include <new>
#endif

using namespace std;

double gsangHe(double v,double x, double rnt, double rnp, double rng, unsigned int totalAtoms, double dtscale, int *status){

	/*
	 *    Calculates trajectory. Adapted from code written by George Schatz
	 *    A fixed step integrator is used which combines a runge-kutta-gill
	 *    initiator with an adams-moulton predictor-corrector propagator.
	 *
	*/
		int ns,nw,l,id2,iymax;
	    double w[6] __attribute__((aligned(16)));
	    double dw[10] __attribute__((aligned(16)));
	    double array[6][6]__attribute__((aligned(16)));
	    double q[6] __attribute__((aligned(16)));
	    double y,z, pot, dmax;
	    double vy, vx, vz, dt, e;
	    double den, iymin, top, num, ymax, etot, ymin;
	    double tim, ang, erat, dt1, dt2, e0;
	    double phvar, phcvar;
	    // item P3-B: the molecule is not rotated; the trajectory carries its orientation F
	    MolFrame F;
	    frameFromRandom(rnt, rnp, rng, F);

	    top = (v / 95.2381) - 0.5;
		if(v >= 1000.0 && v < 2000.0){
			top = 10.0;
		} else if(v >= 2000.0 && v < 3000.0){
			top = 10.0 - ((v - 2000.0) * 7.5e-3);
		} else if(v >= 3000.0){
			top = 2.5;
		}
		// dtscale < 1 is used to repeat a trajectory that did not conserve
		// energy with a smaller time step (see mobil2)
		dt1 = top * dtsf1 * 1.0e-11 * dtscale / v;
		dt2 = dt1 * dtsf2;
		// step limit scaled so the maximum simulated time stays the same
		const int nsmax = int(29999.0 / dtscale);
		*status = TRAJ_OK;
		e0 = 0.5 * mu * v * v;

	    phvar = 0.0;
	    phcvar = 0.0;
	    vy = -v;
	    vx = 0.0;
	    vz = 0.0;
	    ang = 0.0;

	//  determine time step
	    dt = dt1;
	   //  determine trajectory start position
	    z = 0.0;
	    ymin = 0.0;
	    ymax = 0.0;

	    // Item 1.2: extent of the molecule along y in this orientation (it was fixed at 0).
	    // lab y of each atom: row 1 of F applied to the molecule-frame coordinates
	    for (unsigned int i = 0; i < totalAtoms; i++){
			const double fyi = F.R[1][0] * molecule->ox[i] + F.R[1][1] * molecule->oy[i] + F.R[1][2] * molecule->oz[i];
			if (fyi > ymax) ymax = fyi;
			if (fyi < ymin) ymin = fyi;
		}
	    ymax /= 1.0e-10;
	    ymin /= 1.0e-10;
	    iymin = int(ymin) -1;
	    iymax = int(ymax) +1;

	    id2 = iymax;
	    y = float(id2) * 1.0e-10;
	    pot = dljpotHe(x,y,z,F);
	    if(abs(pot/e0) > sw1){
	      do{
	      id2 += 10;
	      y = float(id2) * 1.0e-10;
	      pot = dljpotHe(x,y,z,F);
	      } while(abs(pot / e0) > sw1);
	      do{
	         id2--;
	         y = float(id2) * 1.0e-10;
	         pot = dljpotHe(x,y,z,F);
	      }while(abs(pot/e0) < sw1);
	    }else{
	    	do{
	    		id2--;
	    	    y = float(id2) * 1.0e-10;
	    	     pot = dljpotHe(x,y,z,F);
	    	    if(id2 < iymin){
	    	       *status = TRAJ_NOT_STARTED;
	    	       ang = 0.0;
	    	       erat = 1.000;
	    	       return ang;
	    	    }

				//pot = dljpotHe(x,y,z,F);

	    	}while(fabs(pot / e0) < sw1);
	    }
	    etot = e0 + pot;

	//  initial coordinates and momenta
	    w[0] = x;
	    w[1] = vx * mu;
	    w[2] = y;
	    w[3] = vy * mu;
	    w[4] = z;
	    w[5] = vz * mu;
	    tim = 0.0;

	//  initialize the time derivatives of the coordinates and momenta
	    deriv<1>(w,dw,F);
	    ns = 0;
	    nw = 0;
	    l = -1;

	    do{
	    	tim = diffeq<1>(l,tim,dt,w,dw,array, q, F, &phvar, &phcvar);
	    	l = dw[8];
	    	dt = dw[9];
	    	nw++;
	    }while (nw != inwr);



	    pot = dw[6];
	    dmax = dw[7];
	    ns += nw;
	    nw = 0;

	//  check if trajectory has become "lost" (too many steps)
	    if(ns > nsmax){
	        ang = pi / 2.0;
	        e = 0.5 * mu * (dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
	        erat = (e + pot) / etot;
	        // item 1.4: report the step limit; pi/2 (MOBCAL convention) is only
	        // accepted if energy is conserved, otherwise it is an energy failure
	        *status = (erat < 1.01 && erat > 0.99) ? TRAJ_STEP_LIMIT : TRAJ_ENERGY_FAIL;
	        return ang;
	    }

	//  check if the trajectory is finished
	    while (dmax < romax){
			do{
				tim = diffeq<1>(l,tim,dt,w,dw,array, q, F, &phvar, &phcvar);
				l = dw[8];
				dt = dw[9];
				nw++;
			}while (nw != inwr);
				pot = dw[6];
				dmax = dw[7];
				ns += nw;
				nw = 0;
			//  check if trajectory has become "lost" (too many steps)
				if(ns > nsmax){
					ang = pi / 2.0;
					e = 0.5 * mu * (dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
					erat = (e + pot) / etot;
					// item 1.4: report the step limit; pi/2 (MOBCAL convention) is only
					// accepted if energy is conserved, otherwise it is an energy failure
					*status = (erat < 1.01 && erat > 0.99) ? TRAJ_STEP_LIMIT : TRAJ_ENERGY_FAIL;
					return ang;
				}
	    }

	   if(fabs(pot / e0) > sw2 && dt == dt1){
	        dt = dt2;
	        l = -1;
	    }

	    if(fabs(pot / e0) < sw2 && dt == dt2){
	        dt = dt1;
	        l = -1;
	    }

	    while(fabs(pot / e0) > sw1 || ns < 50){
	    	  do{
	    		  tim = diffeq<1>(l,tim,dt,w,dw,array, q, F, &phvar, &phcvar);
	    	    	l = dw[8];
	    	    	dt = dw[9];
	    	    	nw++;
	    	    }while (nw != inwr);

	    	    pot = dw[6];
	    	    dmax = dw[7];
	    	    ns += nw;
	    	    nw = 0;

	    	//  check if trajectory has become "lost" (too many steps)
	    	    if(ns > nsmax){
	    	        ang = pi / 2.0;
	    	        e = 0.5 * mu * (dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
	    	        erat = (e + pot) / etot;
	    	        // item 1.4: report the step limit; pi/2 (MOBCAL convention) is only
	    	        // accepted if energy is conserved, otherwise it is an energy failure
	    	        *status = (erat < 1.01 && erat > 0.99) ? TRAJ_STEP_LIMIT : TRAJ_ENERGY_FAIL;
	    	        return ang;
	    	    }

	    	//  check if the trajectory is finished
	    	    while (dmax < romax){
	    	    		do{
	    	    			tim = diffeq<1>(l,tim,dt,w,dw,array, q, F, &phvar, &phcvar);
	    	    		    l = dw[8];
	    	    		    dt = dw[9];
	    	    		   	nw++;
	    	    		}while (nw != inwr);
	    	    			pot = dw[6];
	    	    		    dmax = dw[7];
	    	    		    ns += nw;
	    	    		    nw = 0;
	    	    		//  check if trajectory has become "lost" (too many steps)
	    	    		    if(ns > nsmax){
	    	    		        ang = pi / 2.0;
	    	    		        e = 0.5 * mu * (dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
	    	    		        erat = (e + pot) / etot;
	    	    		        // item 1.4: report the step limit; pi/2 (MOBCAL convention) is only
	    	    		        // accepted if energy is conserved, otherwise it is an energy failure
	    	    		        *status = (erat < 1.01 && erat > 0.99) ? TRAJ_STEP_LIMIT : TRAJ_ENERGY_FAIL;
	    	    		        return ang;
	    	    		    }
	    	    }
	    	   if(fabs(pot / e0) > sw2 && dt == dt1){
	    	        dt = dt2;
	    	        l = -1;
	    	    }

	    	    if(fabs(pot / e0) < sw2 && dt == dt2){
	    	    	dt = dt1;
	    	        l = -1;
	    	    }
	    }

	//  determine scattering angle

	    if(dw[0] > 0.0){
	        num = dw[2] * (-v);
	        den = v * sqrt(dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
	        ang  = acos(num / den);
	    }else if(dw[0] < 0.0){
	        num = dw[2] * (-v);
	        den = v * sqrt(dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
	        ang = (-acos(num / den));
	    }

	//  check for energy conservation
	    e = 0.5 * mu * (dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
	    erat = (e + pot) / etot;
	    //cout << scientific << erat << "\n";
	    // item 1.3: the caller decides what to do with a failed trajectory
	    *status = (erat < 1.01 && erat > 0.99) ? TRAJ_OK : TRAJ_ENERGY_FAIL;
	    return ang;
}

double gsangN2(double v,double x,double rnt, double rnp, double rng, unsigned int totalAtoms, double dtscale, int *status){

	/*
	 *    Calculates trajectory. Adapted from code written by George Schatz
	 *    A fixed step integrator is used which combines a runge-kutta-gill
	 *    initiator with an adams-moulton predictor-corrector propagator.
	 *
	*/
		int ns,nw,l,id2,iymax;
	    double w[6] = {0}, dw[10] = {0.0}, array[6][6]={0}, q[6]={0};
	    double y,z, pot, dmax;
	    double vy, vx, vz, dt, e;
	    double den, iymin, top, num, ymax, etot, ymin;
	    double tim, ang, erat,dt1,dt2,e0;
	    double phvar, phcvar;

	    // item P3-B: the molecule is not rotated; the trajectory carries its orientation F
	    MolFrame F;
	    frameFromRandom(rnt, rnp, rng, F);

	    phvar = 0.0;
	    phcvar = 0.0;
	    vy = -v;
	    vx = 0.0;
	    vz = 0.0;
	    ang = 0.0;
	    top = (v / 95.2381) - 0.5;
		if(v >= 1000.0 && v < 2000.0){
			top = 10.0;
		} else if(v >= 2000.0 && v < 3000.0){
			top = 10.0 - ((v - 2000.0) * 7.5e-3);
		} else if(v >= 3000.0){
			top = 2.5;
		}
		// dtscale < 1 is used to repeat a trajectory that did not conserve
		// energy with a smaller time step (see mobil2)
		dt1 = top * dtsf1 * 1.0e-11 * dtscale / v;
		dt2 = dt1 * dtsf2;
		// step limit scaled so the maximum simulated time stays the same
		const int nsmax = int(29999.0 / dtscale);
		*status = TRAJ_OK;
		e0 = 0.5 * mu * v * v;
	//  determine time step
	    dt = dt1;
	   //  determine trajectory start position
	    z = 0.0;
	    ymin = 0.0;
	    ymax = 0.0;
	    // Item 1.2: extent of the molecule along y in this orientation (it was fixed at 0).
	    // lab y of each atom: row 1 of F applied to the molecule-frame coordinates
		for (unsigned int i = 0; i < totalAtoms; i++){
			const double fyi = F.R[1][0] * molecule->ox[i] + F.R[1][1] * molecule->oy[i] + F.R[1][2] * molecule->oz[i];
			if (fyi > ymax) ymax = fyi;
			if (fyi < ymin) ymin = fyi;
		}
	    ymax /= 1.0e-10;
	    ymin /= 1.0e-10;
	    iymin = int(ymin) -1;
	    iymax = int(ymax) +1;

	    id2 = iymax;
	    y = float(id2) * 1.0e-10;

	    pot = dljpotN2(x,y,z,F);


	    if(fabs(pot/e0) > sw1){
	      do{
	      id2 += 10;
	      y = float(id2) * 1.0e-10;

	      pot = dljpotN2(x,y,z,F);

	      } while(fabs(pot / e0) > sw1);

	      do{
	         id2--;
	         y = float(id2) * 1.0e-10;

	         pot = dljpotN2(x,y,z,F);


	      }while(fabs(pot/e0) < sw1);
	    }else{
	    	do{
	    		id2--;
	    	    y = float(id2) * 1.0e-10;

	    	     pot = dljpotN2(x,y,z,F);

	    	    if(id2 < iymin){
	    	       *status = TRAJ_NOT_STARTED;
	    	       ang = 0.0;
	    	       erat = 1.000;
	    	       return ang;
	    	    }
	    	}while(fabs(pot / e0) < sw1);
	    }
	    etot = e0 + pot;

	//  initial coordinates and momenta
	    w[0] = x;
	    w[1] = vx * mu;
	    w[2] = y;
	    w[3] = vy * mu;
	    w[4] = z;
	    w[5] = vz * mu;
	    tim = 0.0;

	//  initialize the time derivatives of the coordinates and momenta
	    deriv<2>(w,dw,F);
	    ns = 0;
	    nw = 0;
	    l = -1;

	    do{
	    	tim = diffeq<2>(l,tim,dt,w,dw,array, q, F, &phvar, &phcvar);
	    	l = dw[8];
	    	dt = dw[9];
	    	nw++;
	    }while (nw != inwr);



	    pot = dw[6];
	    dmax = dw[7];
	    ns += nw;
	    nw = 0;

	//  check if trajectory has become "lost" (too many steps)
	    if(ns > nsmax){
	        ang = pi / 2.0;
	        e = 0.5 * mu * (dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
	        erat = (e + pot) / etot;
	        // item 1.4: report the step limit; pi/2 (MOBCAL convention) is only
	        // accepted if energy is conserved, otherwise it is an energy failure
	        *status = (erat < 1.01 && erat > 0.99) ? TRAJ_STEP_LIMIT : TRAJ_ENERGY_FAIL;
	        return ang;
	    }

	//  check if the trajectory is finished
	    while (dmax < romax){
			do{
				tim = diffeq<2>(l,tim,dt,w,dw,array, q, F, &phvar, &phcvar);
				l = dw[8];
				dt = dw[9];
				nw++;
			}while (nw != inwr);
				pot = dw[6];
				dmax = dw[7];
				ns += nw;
				nw = 0;
			//  check if trajectory has become "lost" (too many steps)
				if(ns > nsmax){
					ang = pi / 2.0;
					e = 0.5 * mu * (dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
					erat = (e + pot) / etot;
					// item 1.4: report the step limit; pi/2 (MOBCAL convention) is only
					// accepted if energy is conserved, otherwise it is an energy failure
					*status = (erat < 1.01 && erat > 0.99) ? TRAJ_STEP_LIMIT : TRAJ_ENERGY_FAIL;
					return ang;
				}
	    }

	   if(fabs(pot / e0) > sw2 && dt == dt1){
	        dt = dt2;
	        l = -1;
	    }

	    if(fabs(pot / e0) < sw2 && dt == dt2){
	        dt = dt1;
	        l = -1;
	    }

	    while(fabs(pot / e0) > sw1 || ns < 50){
	    	  do{
	    		  tim = diffeq<2>(l,tim,dt,w,dw,array, q, F, &phvar, &phcvar);
	    	    	l = dw[8];
	    	    	dt = dw[9];
	    	    	nw++;
	    	    }while (nw != inwr);

	    	    pot = dw[6];
	    	    dmax = dw[7];
	    	    ns += nw;
	    	    nw = 0;

	    	//  check if trajectory has become "lost" (too many steps)
	    	    if(ns > nsmax){
	    	        ang = pi / 2.0;
	    	        e = 0.5 * mu * (dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
	    	        erat = (e + pot) / etot;
	    	        // item 1.4: report the step limit; pi/2 (MOBCAL convention) is only
	    	        // accepted if energy is conserved, otherwise it is an energy failure
	    	        *status = (erat < 1.01 && erat > 0.99) ? TRAJ_STEP_LIMIT : TRAJ_ENERGY_FAIL;
	    	        return ang;
	    	    }

	    	//  check if the trajectory is finished
	    	    while (dmax < romax){
	    	    		do{
	    	    			tim = diffeq<2>(l,tim,dt,w,dw,array, q, F, &phvar, &phcvar);
	    	    		    l = dw[8];
	    	    		    dt = dw[9];
	    	    		   	nw++;
	    	    		}while (nw != inwr);
	    	    			pot = dw[6];
	    	    		    dmax = dw[7];
	    	    		    ns += nw;
	    	    		    nw = 0;
	    	    		//  check if trajectory has become "lost" (too many steps)
	    	    		    if(ns > nsmax){
	    	    		        ang = pi / 2.0;
	    	    		        e = 0.5 * mu * (dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
	    	    		        erat = (e + pot) / etot;
	    	    		        // item 1.4: report the step limit; pi/2 (MOBCAL convention) is only
	    	    		        // accepted if energy is conserved, otherwise it is an energy failure
	    	    		        *status = (erat < 1.01 && erat > 0.99) ? TRAJ_STEP_LIMIT : TRAJ_ENERGY_FAIL;
	    	    		        return ang;
	    	    		    }
	    	    }
	    	   if(fabs(pot / e0) > sw2 && dt == dt1){
	    	        dt = dt2;
	    	        l = -1;
	    	    }

	    	    if(fabs(pot / e0) < sw2 && dt == dt2){
	    	    	dt = dt1;
	    	        l = -1;
	    	    }
	    }

	//  determine scattering angle

	    if(dw[0] > 0.0){
	        num = dw[2] * (-v);
	        den = v * sqrt(dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
	        ang  = acos(num / den);
	    }else if(dw[0] < 0.0){
	        num = dw[2] * (-v);
	        den = v * sqrt(dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
	        ang = (-acos(num / den));
	    }

	//  check for energy conservation
	    e = 0.5 * mu * (dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
	    erat = (e + pot) / etot;
	    //cout << scientific << erat << "\n";
	    // item 1.3: the caller decides what to do with a failed trajectory
	    *status = (erat < 1.01 && erat > 0.99) ? TRAJ_OK : TRAJ_ENERGY_FAIL;
	    return ang;
}




double gsangHe(const double v,const double x){

/*
 *    Calculates trajectory. Adapted from code written by George Schatz
 *    A fixed step integrator is used which combines a runge-kutta-gill
 *    initiator with an adams-moulton predictor-corrector propagator.
 *
*/
	//int it;
	int ns,nw,l,id2,iymax;
	double w[6] __attribute__((aligned(16)));
	double dw[10] __attribute__((aligned(16)));
	double array[6][6]__attribute__((aligned(16)));
	double q[6] __attribute__((aligned(16)));
    double y,z, pot, dmax;
    double vy, vx, vz, dt, dt1, dt2, e, e0;
    double den, iymin, top, num, ymax, etot, ymin;
    double tim, ang, erat;

    // item P8: integrator state local to the trajectory (was the globals hvar, hcvar), so that
    // the b2max search can run trajectories in parallel
    double phvar = 0.0, phcvar = 0.0;
    vy = -v;
    vx = 0.0;
    vz = 0.0;
    ang = 0.0;

//  determine time step
    top = (v / 95.2381) - 0.5;
    if(v >= 1000.0 && v < 2000.0){
        top = 10.0;
    } else if(v >= 2000.0 && v < 3000.0){
        top = 10.0 - ((v - 2000.0) * 7.5e-3);
    } else if(v >= 3000.0){
        top = 2.5;
    }

    dt1 = top * dtsf1 * 1.0e-11 / v;
    dt2 = dt1 * dtsf2;
    dt = dt1;

//  determine trajectory start position

    e0 = 0.5 * mu * v * v;
    z = 0.0;
    ymin = 0.0;
    ymax = 0.0;
    for (unsigned int i=0; i < numberOfAtoms; i++){
        if(molecule->fy[i] > ymax) ymax = molecule->fy[i];
        if(molecule->fy[i] < ymin) ymin = molecule->fy[i];
    }

    ymax /= 1.0e-10;
    ymin /= 1.0e-10;
    iymin = int(ymin) - 1;
    iymax = int(ymax) + 1;
    id2 = iymax;
    y = float(id2) * 1.0e-10;
    pot = dljpotHe(x,y,z);

    if(fabs(pot/e0) > sw1){
      do{
      id2 += 10;
      y = float(id2) * 1.0e-10;

      	pot = dljpotHe(x,y,z);

      } while(fabs(pot / e0) > sw1);

      do{
         id2--;
         y = float(id2) * 1.0e-10;
         	pot = dljpotHe(x,y,z);

      }while(fabs(pot/e0) < sw1);
    }else{
    	do{
    		id2--;
    	    y = float(id2) * 1.0e-10;
    	    	pot = dljpotHe(x,y,z);

    	    if(id2 < iymin){
    	       // potential too small at every start position (e.g. neutral ion):
    	       // no deflection. Without this return the loop never ended.
    	       return 0.0;
    	    }
    	}while(fabs(pot / e0) < sw1);
    }

    etot = e0 + pot;

//  initial coordinates and momenta

    w[0] = x;
    w[1] = vx * mu;
    w[2] = y;
    w[3] = vy * mu;
    w[4] = z;
    w[5] = vz * mu;
    tim = 0.0;

//  initialize the time derivatives of the coordinates and momenta
    deriv<1>(w,dw);
    ns = 0;
    nw = 0;
    l = -1;

    do{
    	tim = diffeq<1>(l,tim,dt,w,dw,array,q, &phvar, &phcvar);
    	l = dw[8];
    	dt = dw[9];
    	nw++;
    }while (nw != inwr);

    pot = dw[6];
    dmax = dw[7];
    ns += nw;
    nw = 0;
//  check if trajectory has become "lost" (too many steps)
    if(ns > 29999){
        ang = pi / 2.0;
        e = 0.5 * mu * (dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
        erat = (e + pot) / etot;
        return ang;
    }

//  check if the trajectory is finished
    while (dmax < romax){
    		do{
    		    tim = diffeq<1>(l,tim,dt,w,dw,array,q, &phvar, &phcvar);
    		    l = dw[8];
    		    dt = dw[9];
    		   	nw++;
    		}while (nw != inwr);
    			pot = dw[6];
    		    dmax = dw[7];
    		    ns += nw;
    		    nw = 0;
    		//  check if trajectory has become "lost" (too many steps)
    		    if(ns > 29999){
    		        ang = pi / 2.0;
    		        e = 0.5 * mu * (dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
    		        erat = (e + pot) / etot;
    		        return ang;
    		    }
    }
   if(fabs(pot / e0) > sw2 && dt == dt1){
        dt = dt2;
        l = -1;
    }

    if(fabs(pot / e0) < sw2 && dt == dt2){
        dt = dt1;
        l = -1;
    }

    while(fabs(pot / e0) > sw1 || ns < 50){
    	  do{
    	    	tim = diffeq<1>(l,tim,dt,w,dw,array,q, &phvar, &phcvar);
    	    	l = dw[8];
    	    	dt = dw[9];
    	    	nw++;
    	    }while (nw != inwr);

    	    pot = dw[6];
    	    dmax = dw[7];
    	    ns += nw;
    	    nw = 0;

    	//  check if trajectory has become "lost" (too many steps)
    	    if(ns > 29999){
    	        ang = pi / 2.0;
    	        e = 0.5 * mu * (dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
    	        erat = (e + pot) / etot;
    	        return ang;
    	    }

    	//  check if the trajectory is finished
    	    while (dmax < romax){
    	    		do{
    	    		    tim = diffeq<1>(l,tim,dt,w,dw,array,q, &phvar, &phcvar);
    	    		    l = dw[8];
    	    		    dt = dw[9];
    	    		   	nw++;
    	    		}while (nw != inwr);
    	    			pot = dw[6];
    	    		    dmax = dw[7];
    	    		    ns += nw;
    	    		    nw = 0;
    	    		//  check if trajectory has become "lost" (too many steps)
    	    		    if(ns > 29999){
    	    		        ang = pi / 2.0;
    	    		        e = 0.5 * mu * (dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
    	    		        erat = (e + pot) / etot;
    	    		        return ang;
    	    		    }
    	    }

    	   if(fabs(pot / e0) > sw2 && dt == dt1){
    	        dt = dt2;
    	        l = -1;
    	    }

    	    if(fabs(pot / e0) < sw2 && dt == dt2){
    	    	dt = dt1;
    	        l = -1;
    	    }

    }

//  determine scattering angle

    if(dw[0] > 0.0){
        num = dw[2] * (-v);
        den = v * sqrt(dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
        ang  = acos(num / den);
    }else if(dw[0] < 0.0){
        num = dw[2] * (-v);
        den = v * sqrt(dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
        ang = (-acos(num / den));
    }

//  check for energy conservation
    e = 0.5 * mu * (dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
    erat = (e + pot) / etot;
    if(erat < 1.01 && erat > 0.99) {
    	return ang;
    }

    trajlost++;

    return ang;

}




double gsangN2(const double v,const double x){

/*
 *    Calculates trajectory. Adapted from code written by George Schatz
 *    A fixed step integrator is used which combines a runge-kutta-gill
 *    initiator with an adams-moulton predictor-corrector propagator.
 *
*/
	//int it;
	int ns,nw,l,id2,iymax;
    double w[6] __attribute__((aligned(16)));
    double dw[10] __attribute__((aligned(16)));
    double array[6][6]__attribute__((aligned(16)));
    double q[6] __attribute__((aligned(16)));
    double y,z, pot, dmax;
    double vy, vx, vz, dt, dt1, dt2, e, e0;
    double den, iymin, top, num, ymax, etot, ymin;
    double tim, ang, erat;

    // item P8: integrator state local to the trajectory (was the globals hvar, hcvar), so that
    // the b2max search can run trajectories in parallel
    double phvar = 0.0, phcvar = 0.0;
    vy = -v;
    vx = 0.0;
    vz = 0.0;
    ang = 0.0;

//  determine time step
    top = (v / 95.2381) - 0.5;
    if(v >= 1000.0 && v < 2000.0){
        top = 10.0;
    } else if(v >= 2000.0 && v < 3000.0){
        top = 10.0 - ((v - 2000.0) * 7.5e-3);
    } else if(v >= 3000.0){
        top = 2.5;
    }

    dt1 = top * dtsf1 * 1.0e-11 / v;
    dt2 = dt1 * dtsf2;
    dt = dt1;

//  determine trajectory start position

    e0 = 0.5 * mu * v * v;
    z = 0.0;
    ymin = 0.0;
    ymax = 0.0;
    for (unsigned int i=0; i < numberOfAtoms; i++){
        if(molecule->fy[i] > ymax) ymax = molecule->fy[i];
        if(molecule->fy[i] < ymin) ymin = molecule->fy[i];
    }

    ymax /= 1.0e-10;
    ymin /= 1.0e-10;
    iymin = int(ymin) - 1;
    iymax = int(ymax) + 1;
    id2 = iymax;
    y = float(id2) * 1.0e-10;
    pot = dljpotN2(x,y,z);

    if(fabs(pot/e0) > sw1){
      do{
      id2 += 10;
      y = float(id2) * 1.0e-10;
      pot = dljpotN2(x,y,z);
      } while(fabs(pot / e0) > sw1);

      do{
         id2--;
         y = float(id2) * 1.0e-10;
         pot = dljpotN2(x,y,z);
      }while(fabs(pot/e0) < sw1);
    }else{
    	do{
    		id2--;
    	    y = float(id2) * 1.0e-10;
    	   	pot = dljpotN2(x,y,z);

    	    if(id2 < iymin){
    	       // potential too small at every start position (e.g. neutral ion):
    	       // no deflection. Without this return the loop never ended.
    	       return 0.0;
    	    }
    	}while(fabs(pot / e0) < sw1);
    }

    etot = e0 + pot;

//  initial coordinates and momenta

    w[0] = x;
    w[1] = vx * mu;
    w[2] = y;
    w[3] = vy * mu;
    w[4] = z;
    w[5] = vz * mu;
    tim = 0.0;

//  initialize the time derivatives of the coordinates and momenta
    deriv<2>(w,dw);
    ns = 0;
    nw = 0;
    l = -1;

    do{
    	tim = diffeq<2>(l,tim,dt,w,dw,array,q, &phvar, &phcvar);
    	l = dw[8];
    	dt = dw[9];
    	nw++;
    }while (nw != inwr);

    pot = dw[6];
    dmax = dw[7];
    ns += nw;
    nw = 0;
//  check if trajectory has become "lost" (too many steps)
    if(ns > 29999){
        ang = pi / 2.0;
        e = 0.5 * mu * (dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
        erat = (e + pot) / etot;
        return ang;
    }

//  check if the trajectory is finished
    while (dmax < romax){
    		do{
    		    tim = diffeq<2>(l,tim,dt,w,dw,array,q, &phvar, &phcvar);
    		    l = dw[8];
    		    dt = dw[9];
    		   	nw++;
    		}while (nw != inwr);
    			pot = dw[6];
    		    dmax = dw[7];
    		    ns += nw;
    		    nw = 0;
    		//  check if trajectory has become "lost" (too many steps)
    		    if(ns > 29999){
    		        ang = pi / 2.0;
    		        e = 0.5 * mu * (dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
    		        erat = (e + pot) / etot;
    		        return ang;
    		    }
    }
   if(fabs(pot / e0) > sw2 && dt == dt1){
        dt = dt2;
        l = -1;
    }

    if(fabs(pot / e0) < sw2 && dt == dt2){
        dt = dt1;
        l = -1;
    }

    while(fabs(pot / e0) > sw1 || ns < 50){
    	  do{
    	    	tim = diffeq<2>(l,tim,dt,w,dw,array,q, &phvar, &phcvar);
    	    	l = dw[8];
    	    	dt = dw[9];
    	    	nw++;
    	    }while (nw != inwr);

    	    pot = dw[6];
    	    dmax = dw[7];
    	    ns += nw;
    	    nw = 0;

    	//  check if trajectory has become "lost" (too many steps)
    	    if(ns > 29999){
    	        ang = pi / 2.0;
    	        e = 0.5 * mu * (dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
    	        erat = (e + pot) / etot;
    	        return ang;
    	    }

    	//  check if the trajectory is finished
    	    while (dmax < romax){
    	    		do{
    	    		    tim = diffeq<2>(l,tim,dt,w,dw,array,q, &phvar, &phcvar);
    	    		    l = dw[8];
    	    		    dt = dw[9];
    	    		   	nw++;
    	    		}while (nw != inwr);
    	    			pot = dw[6];
    	    		    dmax = dw[7];
    	    		    ns += nw;
    	    		    nw = 0;
    	    		//  check if trajectory has become "lost" (too many steps)
    	    		    if(ns > 29999){
    	    		        ang = pi / 2.0;
    	    		        e = 0.5 * mu * (dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
    	    		        erat = (e + pot) / etot;
    	    		        return ang;
    	    		    }
    	    }

    	   if(fabs(pot / e0) > sw2 && dt == dt1){
    	        dt = dt2;
    	        l = -1;
    	    }

    	    if(fabs(pot / e0) < sw2 && dt == dt2){
    	    	dt = dt1;
    	        l = -1;
    	    }

    }

//  determine scattering angle

    if(dw[0] > 0.0){
        num = dw[2] * (-v);
        den = v * sqrt(dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
        ang  = acos(num / den);
    }else if(dw[0] < 0.0){
        num = dw[2] * (-v);
        den = v * sqrt(dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
        ang = (-acos(num / den));
    }

//  check for energy conservation
    e = 0.5 * mu * (dw[0] * dw[0] + dw[2] * dw[2] + dw[4] * dw[4]);
    erat = (e + pot) / etot;
    if(erat < 1.01 && erat > 0.99) {
    	return ang;
    }

    trajlost++;

    return ang;

}



