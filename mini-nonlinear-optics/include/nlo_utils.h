#ifndef NLO_UTILS_H
#define NLO_UTILS_H

#include "nlo_defs.h"
#include <math.h>

/*
 * nlo_utils.h - Numerical utilities for nonlinear optics simulations
 * FFT, ODE integration, interpolation, material fitting
 * Course: MIT 8.07, Press et al. "Numerical Recipes" Ch.12-13
 */

/* Mathematical constants */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * L5: Fast Fourier Transform (Cooley-Tukey, radix-2, in-place)
 *
 * Used for SSFM and spectral analysis.
 * Input N must be power of 2.
 * data[2*k] = real, data[2*k+1] = imag for k=0..N-1
 * isign = 1 for forward, -1 for inverse
 * ================================================================ */

void nlo_fft(double *data, int N, int isign);

/*
 * Real FFT: transforms N real samples into N/2+1 complex frequencies
 * Output: data[0..N-1] packed format
 */
void nlo_real_fft(double *data, int N, int isign);

/*
 * 2D array transpose for efficient FFT along both dimensions
 */
void nlo_transpose_2d(double *data, int nx, int ny);

/*
 * Complex array multiplication (element-wise)
 * c[k] = a[k] * b[k] for k=0..N-1
 */
void nlo_complex_array_mul(double *a_re, double *a_im,
                            double *b_re, double *b_im,
                            double *c_re, double *c_im, int N);

/* ================================================================
 * L5: ODE Integration - Runge-Kutta 4th order
 * Solves dy/dz = f(z, y, params)
 * ================================================================ */

/*
 * RK4 single step for coupled ODE system
 * y: array of n variables
 * dydz: output derivative array
 * f: derivative function f(z, y, dydz, params)
 * params: arbitrary user data
 * h: step size
 */
void nlo_rk4_step(void (*f)(double z, const double *y, double *dydz, void *params),
                   double *y, int n, double z, double h, void *params);

/*
 * RK4 integration over interval [z0, z0+L] with nsteps sub-steps
 */
void nlo_rk4_integrate(void (*f)(double z, const double *y, double *dydz, void *params),
                        double *y, int n, double z0, double L, int nsteps,
                        void *params);

/*
 * Adaptive RK45 (Dormand-Prince) single step
 * Returns estimated error
 */
double nlo_rk45_step(void (*f)(double z, const double *y, double *dydz, void *params),
                      double *y, int n, double z, double *h, double tolerance,
                      void *params);

/* ================================================================
 * L5: Interpolation
 * ================================================================ */

/*
 * Linear interpolation: y(x) given arrays x[0..n-1], y[0..n-1]
 * Assumes x is strictly increasing
 */
double nlo_linear_interp(double x, const double *x_arr, const double *y_arr, int n);

/*
 * Cubic spline interpolation (natural boundary conditions)
 * Build spline coefficients from (x,y) data
 * y2: second derivatives at knots (output)
 */
void nlo_spline_build(const double *x, const double *y, int n, double *y2);

/*
 * Evaluate cubic spline at given x
 */
double nlo_spline_eval(double x, const double *x_arr, const double *y_arr,
                        const double *y2, int n);

/* ================================================================
 * L5: Numerical integration (quadrature)
 * ================================================================ */

/*
 * Simpson's rule: integral of f from a to b with n intervals (n even)
 */
double nlo_simpson(double (*f)(double, void*), double a, double b,
                    int n, void *params);

/*
 * Gaussian quadrature (n-point Legendre)
 * n = 4, 8, or 16
 */
double nlo_gauss_legendre(double (*f)(double, void*), double a, double b,
                           int n, void *params);

/*
 * Trapezoidal rule with error estimate via Richardson extrapolation
 */
double nlo_trapezoidal(double (*f)(double, void*), double a, double b,
                        int n, void *params);

/* ================================================================
 * L5: Root finding
 * ================================================================ */

/*
 * Brent's method for root finding
 * Finds root of f(x)=0 in interval [a,b] where f(a)*f(b) < 0
 * tolerance: desired accuracy in x
 */
double nlo_brent(double (*f)(double, void*), double a, double b,
                  double tolerance, void *params);

/*
 * Newton-Raphson root finding
 */
double nlo_newton(double (*f)(double, void*), double (*df)(double, void*),
                   double x0, double tolerance, int max_iter, void *params);

/* ================================================================
 * L5: Bessel functions (needed for fiber mode calculations)
 * ================================================================ */

/* J0(x) - Bessel function of first kind, order 0 (via polynomial approx) */
double nlo_bessel_J0(double x);

/* J1(x) - Bessel function of first kind, order 1 */
double nlo_bessel_J1(double x);

/* K0(x) - Modified Bessel function of second kind, order 0 */
double nlo_bessel_K0(double x);

/* K1(x) - Modified Bessel function of second kind, order 1 */
double nlo_bessel_K1(double x);

/* ================================================================
 * L5: Mode area calculations for optical fibers
 * ================================================================ */

/*
 * Effective mode area for step-index fiber (Gaussian approximation)
 * A_eff = pi * w^2  where w is the mode field radius
 * More accurate: Marcuse formula for step-index fiber
 */
double nlo_mode_area_gaussian(double mfd_um);

/*
 * Marcuse formula for mode field diameter of step-index fiber
 * w/a = 0.65 + 1.619/V^(3/2) + 2.879/V^6
 * where V = (2*pi/lambda)*a*NA is the V-parameter
 */
double nlo_marcuse_mfd_ratio(double V_param);

/* V-parameter of step-index fiber */
double nlo_fiber_V(double a_um, double lambda_nm, double NA);

#endif /* NLO_UTILS_H */
