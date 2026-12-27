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
 * Integrator of the equations of motion (diffeq) and their right-hand side (deriv). Each has a
 * version with the orientation F (Monte Carlo) and one without it (b2max search).
 *
 * Corrections in this file (item numbers: see readthedocs/corrections.rst):
 * - Item P3-B: the orientation F replaces the arrays of rotated coordinates.
 * - Item P6: the gas is a template parameter, and the parity test of the Runge-Kutta-Gill steps
 *   is j & 1 instead of pow(-1, j + 1).
 */

#include <headers/constants.hpp>
#include <headers/globals.hpp>
#include <headers/diffeq_deriv.hpp>
#include <headers/potentialHe.hpp>
#include <headers/potentialN2.hpp>
#include <cmath>

template <int GAS>
double diffeq(int l, double tim, double dt, double w[6], double dw[10],  double array[6][6], double q[6], double *phvar, double *phcvar){

/*
 * Integration subroutine - uses 5th order runge-kutta-gill to
 * initiate and 5th order adams-moulton predictor-corrector to
 * propagate. Parameter l is initially set to zero and then
 * incremented to tell the subroutine when to switch between
 * integration methods. DIFFEQ calls subroutine DERIV to define
 * the equations of motion to be integrated.
 */

    double savw[6], savdw[6], r;
    static double a[4] = {0.50, 0.292893218814, 1.70710678118, 0.1666666666667};
    static double b[4] = {2.0, 1.0, 1.0, 2.0};
    static double c[4] = {-0.5,-0.292893218814,-1.70710678118,-0.5};
    static double ampc[5] = {-0.111059153612,0.672667757774,-1.70633621697,2.33387888707,-1.8524668225};
    static double amcc[4] = {0.0189208128941,-0.121233356692,0.337771548703,-0.55921513665};
    static double acst = 0.332866152768;
    static double var = 2.97013888888, cvar = 0.990972222222;

    int i, j, k;

    if (l < -1){

/*  This is the adams-moulton predictor-corrector part. */

    	for (j = 0; j < 6; j++){
            savw[j] = w[j];
            savdw[j] = dw[j];
            array[5][j] = savdw[j];
			for (int i = 0; i < 5; i++){
                array[5][j] += ampc[i] * array[i][j];
			}
            w[j] += (array[5][j] * *phvar);
        }
    	tim += dt;
        deriv<GAS>(w,dw);
        for (j = 0; j < 6; j++){
            array[5][j] = acst * dw[j];
            for (i = 0; i < 4; i++){
                array[i][j] = array[i+1][j];
                array[5][j] += array[i][j] * amcc[i];
            }
            array[4][j] = savdw[j];
            w[j] = savw[j] + *phcvar * (array[4][j] + array[5][j]);
        }
        deriv<GAS>(w,dw);
    }else if (l > -1){
           l++;


    /*    This is the runge-kutta-gill part...the steps are broken up into
     *     half steps to improve accuracy.
     */

       for (k = 0; k < 2; k++){
            for (j = 0; j < 4; j++){
                if (j & 1) tim += 0.5 * dt;
                deriv<GAS>(w,dw);
                for (i = 0; i < 6; i++){
                    dw[i] *= dt;
                }
                for (i = 0; i < 6; i++){
                    r = a[j] * (dw[i] -b[j] * q[i]);
                    w[i] += r;
                    q[i] += 3.0 * r + c[j] * dw[i];
                }
            }
            deriv<GAS>(w,dw);
       }


        if (l-6 < -1){
            for (j = 0; j < 6; j++){
              array[l][j] = dw[j];
            }
        }else{
                l = -2;
                dt *= 2.0;
        }
        dw[8] = l;
        dw[9] = dt;
    }else{//l = 0;
        	for (j = 0; j < 6; j++){
                q[j] = 0.0;
        	}
            *phvar = dt * var;
            *phcvar = dt * cvar;
            dt = 0.5 * dt;
            l++;

			/*
			 *   This is the runge-kutta-gill part...the steps are broken up into
			 *   half steps to improve accuracy.
             */

			for (k = 0; k < 2; k++){
				for (j = 0; j < 4; j++){
						if (j & 1) tim += 0.5 * dt;
						deriv<GAS>(w,dw);
						for (i = 0; i < 6; i++){
							dw[i] *= dt;
						}
						for (i = 0; i < 6; i++){
							r = a[j] * (dw[i] - b[j] * q[i]);
							w[i] += r;
							q[i] += 3.0 * r + c[j] * dw[i];
						}
				}
					deriv<GAS>(w,dw);
			}

				if (l - 6 < -1){
					 for (j = 0; j < 6; j++){
						 array[l][j] = dw[j];
					 }
				} else{
						l = -2;
						dt = 2.0 * dt;
				}

				dw[8] = l;
				dw[9] = dt;
        	}

		return tim;
	}

template <int GAS>
void deriv(double *w,double *dw){

	double pot, dmax, dpotx, dpoty, dpotz;


/*
 *   Defines Hamilton's equations of motion as the time derivatives
 *   of the coordinates and momenta.
 *   x = w[0]; y = w[2]; z = w[4];
 *   From Hamilton's equations, the time derivatives of the coordinates
 *   are the conjugates divided by the mass.
 *
 */

     dw[0] = w[1] / mu;
     dw[2] = w[3] / mu;
     dw[4] = w[5] / mu;

/*
 *    Hamilton's equations for the time derivatives of the momenta
 *    evaluated by using the coordinate derivatives together with the
 *    chain rule.
 *
 */

/*   These are analytical derivatives. */
    // item P6: the gas is a template parameter (GAS = 1 He, 2 N2), no test at each step
    if (GAS == 2) dljpotN2(w[0],w[2],w[4], &pot, &dmax, &dpotx, &dpoty, &dpotz);
    else dljpotHe(w[0],w[2],w[4], &pot, &dmax, &dpotx, &dpoty, &dpotz);

     dw[1] = -dpotx;
     dw[3] = -dpoty;
     dw[5] = -dpotz;
     dw[6] = pot;
     dw[7] = dmax;


}

template <int GAS>
double diffeq(int l, double tim, double dt, double w[6], double dw[10],  double array[6][6], double q[6], const MolFrame &F, double *phvar, double *phcvar){

/*
 * Integration subroutine - uses 5th order runge-kutta-gill to
 * initiate and 5th order adams-moulton predictor-corrector to
 * propagate. Parameter l is initially set to zero and then
 * incremented to tell the subroutine when to switch between
 * integration methods. DIFFEQ calls subroutine DERIV to define
 * the equations of motion to be integrated.
 */

    double savw[6], savdw[6], r;
    static double a[4] = {0.50, 0.292893218814, 1.70710678118, 0.1666666666667};
    static double b[4] = {2.0, 1.0, 1.0, 2.0};
    static double c[4] = {-0.5,-0.292893218814,-1.70710678118,-0.5};
    static double ampc[5] = {-0.111059153612,0.672667757774,-1.70633621697,2.33387888707,-1.8524668225};
    static double amcc[4] = {0.0189208128941,-0.121233356692,0.337771548703,-0.55921513665};
    static double acst = 0.332866152768;
    static double var = 2.97013888888, cvar = 0.990972222222;

    int i, j, k;

    if (l < -1){
//*  This is the adams-moulton predictor-corrector part. */
    	for (j = 0; j < 6; j++){
            savw[j] = w[j];
            savdw[j] = dw[j];
            array[5][j] = savdw[j];
			for (int i = 0; i < 5; i++){
                array[5][j] += ampc[i] * array[i][j];
			}
            w[j] += (array[5][j] * *phvar);
        }
    	tim += dt;
        deriv<GAS>(w,dw,F);
        for (j = 0; j < 6; j++){
            array[5][j] = acst * dw[j];
            for (i = 0; i < 4; i++){
                array[i][j] = array[i+1][j];
                array[5][j] = array[i][j] * amcc[i] + array[5][j];
            }
            array[4][j] = savdw[j];
            w[j] = savw[j] + *phcvar * (array[4][j] + array[5][j]);
        }
        deriv<GAS>(w,dw,F);
    }else if (l > -1){
           l++;
//
//
//    /*    This is the runge-kutta-gill part...the steps are broken up into
//     *     half steps to improve accuracy.
//     */
//
       for (k = 0; k < 2; k++){
            for (j = 0; j < 4; j++){
                if (j & 1) tim += 0.5 * dt;
                deriv<GAS>(w,dw,F);
                for (i = 0; i < 6; i++){
                    dw[i] *= dt;

                }
                for (i = 0; i < 6; i++){
                	r = a[j] * (dw[i] -b[j] * q[i]);
                	w[i] += r;
                	q[i] += 3.0 * r + c[j] * dw[i];
                }
            }
            deriv<GAS>(w,dw,F);
       }


        if (l-6 < -1){
            for (j = 0; j < 6; j++){
              array[l][j] = dw[j];
            }

        }else{
                l = -2;
                dt *= 2.0;
        }
        dw[8] = l;
        dw[9] = dt;
    }else{//l = 0;
        	for (j = 0; j < 6; j++){
                q[j] = 0.0;
        	}
            *phvar = dt * var;
            *phcvar = dt * cvar;
            dt = 0.5 * dt;
            l++;

			/*
			 *   This is the runge-kutta-gill part...the steps are broken up into
			 *   half steps to improve accuracy.
             */

			for (k = 0; k < 2; k++){
				for (j = 0; j < 4; j++){
						if (j & 1) tim += 0.5 * dt;
						deriv<GAS>(w,dw,F);
						for (i = 0; i < 6; i++){
							dw[i] *= dt;
						}
						for (i = 0; i < 6; i++){
							r = a[j] * (dw[i] - b[j] * q[i]);
							w[i] += r;
							q[i] += 3.0 * r + c[j] * dw[i];
						}
				}
				 deriv<GAS>(w,dw,F);
			}

				if (l - 6 < -1){
					 for (j = 0; j < 6; j++){
						 array[l][j] = dw[j];
					 }
				} else{
						l = -2;
						dt = 2.0 * dt;
				}

				dw[8] = l;
				dw[9] = dt;
        	}

		return tim;
	}

template <int GAS>
void deriv(double *w,double *dw, const MolFrame &F){

	double pot, dmax, dpotx, dpoty, dpotz;


/*
 *   Defines Hamilton's equations of motion as the time derivatives
 *   of the coordinates and momenta.
 *   x = w[0]; y = w[2]; z = w[4];
 *   From Hamilton's equations, the time derivatives of the coordinates
 *   are the conjugates divided by the mass.
 *
 */

     dw[0] = w[1] / mu;
     dw[2] = w[3] / mu;
     dw[4] = w[5] / mu;

/*
 *    Hamilton's equations for the time derivatives of the momenta
 *    evaluated by using the coordinate derivatives together with the
 *    chain rule.
 *
 */

/*   These are analytical derivatives. */
     // item P6: the gas is a template parameter (GAS = 1 He, 2 N2), no test at each step
     if (GAS == 2) dljpotN2(w[0],w[2],w[4], &pot, &dmax, &dpotx, &dpoty, &dpotz, F);
     else dljpotHe(w[0],w[2],w[4], &pot, &dmax, &dpotx, &dpoty, &dpotz, F);


     dw[1] = -dpotx;
     dw[3] = -dpoty;
     dw[5] = -dpotz;
     dw[6] = pot;
     dw[7] = dmax;


}

// Explicit instantiations for He (1) and N2 (2), item P6
template double diffeq<1>(int, double, double, double[6], double[10], double[6][6], double[6], double *, double *);
template double diffeq<2>(int, double, double, double[6], double[10], double[6][6], double[6], double *, double *);
template double diffeq<1>(int, double, double, double[6], double[10], double[6][6], double[6], const MolFrame &, double *, double *);
template double diffeq<2>(int, double, double, double[6], double[10], double[6][6], double[6], const MolFrame &, double *, double *);
template void deriv<1>(double *, double *);
template void deriv<2>(double *, double *);
template void deriv<1>(double *, double *, const MolFrame &);
template void deriv<2>(double *, double *, const MolFrame &);
