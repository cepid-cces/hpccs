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


#ifndef SRC_HEADERS_DIFFEQ_DERIV_HPP_
#define SRC_HEADERS_DIFFEQ_DERIV_HPP_

#include <headers/molframe.hpp>
// F: orientation of the molecule of the trajectory (item P3-B)
// GAS: 1 = He, 2 = N2 (item P6: chosen at compile time, instantiated in diffeq_deriv.cpp)

template <int GAS>
double diffeq(int l, double tim, double dt, double w[6], double dw[10],  double array[6][6], double q[6], const MolFrame &F, double *phvar, double *phcvar);

template <int GAS>
void deriv(double *w,double *dw, const MolFrame &F);

template <int GAS>
double diffeq(int l, double tim, double dt, double w[6], double dw[10], double array[6][6], double q[6], double *phvar, double *phcvar);

template <int GAS>
void deriv(double *w, double *dw);

#endif /* SRC_HEADERS_DIFFEQ_DERIV_HPP_ */
