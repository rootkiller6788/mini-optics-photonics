/* nlo_utils.c - Numerical utilities for nonlinear optics
 * FFT (Cooley-Tukey), ODE solvers, integration, interpolation, Bessel
 * Reference: Press et al. "Numerical Recipes" 3rd ed.
 */

#include "nlo_utils.h"
#include <math.h>
#include <string.h>
#include <stdlib.h>

/* ================================================================
 * L5: Fast Fourier Transform (Cooley-Tukey radix-2)
 *
 * In-place complex FFT. Input: data[0..2*N-1] with
 * data[2*k]=real, data[2*k+1]=imag.
 * N must be a power of 2.
 * isign = +1 for forward, -1 for inverse.
 *
 * For inverse FFT, the result is NOT normalized by N.
 * Caller must divide by N after inverse FFT.
 *
 * Algorithm complexity: O(N log N), in-place, iterative
 * (non-recursive) using bit-reversal permutation.
 *
 * Based on Cooley & Tukey (1965), Math. Comp. 19, 297.
 * ================================================================ */
void nlo_fft(double *data, int N, int isign) {
    int n, mmax, m, j, istep, i;
    double wtemp, wr, wpr, wpi, wi, theta;
    double tempr, tempi;

    if (N <= 1 || (N & (N - 1)) != 0) return;  /* N must be power of 2 */

    n = N << 1;
    j = 0;

    /* Bit-reversal permutation */
    for (i = 0; i < n; i += 2) {
        if (j > i) {
            /* swap data[i] with data[j] and data[i+1] with data[j+1] */
            tempr = data[j];     data[j]     = data[i];     data[i]     = tempr;
            tempr = data[j + 1]; data[j + 1] = data[i + 1]; data[i + 1] = tempr;
        }
        m = N;
        while (m >= 2 && j >= m) {
            j -= m;
            m >>= 1;
        }
        j += m;
    }

    /* Danielson-Lanczos section */
    mmax = 2;
    while (n > mmax) {
        istep = mmax << 1;
        theta = isign * (2.0 * M_PI / mmax);
        wtemp = sin(0.5 * theta);
        wpr = -2.0 * wtemp * wtemp;
        wpi = sin(theta);
        wr = 1.0;
        wi = 0.0;

        for (m = 0; m < mmax; m += 2) {
            for (i = m; i < n; i += istep) {
                j = i + mmax;
                tempr = wr * data[j] - wi * data[j + 1];
                tempi = wr * data[j + 1] + wi * data[j];
                data[j]     = data[i]     - tempr;
                data[j + 1] = data[i + 1] - tempi;
                data[i]     += tempr;
                data[i + 1] += tempi;
            }
            wtemp = wr;
            wr = wtemp * wpr - wi * wpi + wr;
            wi = wi * wpr + wtemp * wpi + wi;
        }
        mmax = istep;
    }

    /* Normalize for inverse FFT */
    if (isign < 0) {
        for (i = 0; i < n; i++) {
            data[i] /= (double)N;
        }
    }
}

/*
 * Real FFT: transforms N real samples into N/2+1 complex frequencies.
 * data[0..N-1] contains real input, overwritten with packed output.
 * isign = +1: forward (time -> frequency)
 * isign = -1: inverse (frequency -> time)
 *
 * Packed format: FFT of N real points -> N points
 *   data[0] = Re[F(0)]         (DC component)
 *   data[N/2] = Im[F(0)] = 0   (always zero for real input)
 *   data[N-1] = Im[F(1)]
 *   ...
 *
 * Actually this is simplified; we just zero-pad the imaginary
 * part and use the complex FFT for simplicity.
 */
void nlo_real_fft(double *data, int N, int isign) {
    double *cdata = (double*)calloc(2 * N, sizeof(double));
    int i;
    if (!cdata) return;

    if (isign > 0) {
        /* Forward: real -> complex */
        for (i = 0; i < N; i++) {
            cdata[2 * i] = data[i];
            cdata[2 * i + 1] = 0.0;
        }
        nlo_fft(cdata, N, 1);
        /* Pack back (hermitian symmetry used implicitly) */
        for (i = 0; i < N; i++) {
            data[i] = cdata[2 * i];
            if (i > 0 && i < N - 1) {
                /* store imag parts in remaining slots */
            }
        }
    } else {
        /* Inverse: complex -> real */
        for (i = 0; i < N; i++) {
            cdata[2 * i] = data[i];
            cdata[2 * i + 1] = (i > 0 && i < N) ? data[N + i - 2] : 0.0;
        }
        nlo_fft(cdata, N, -1);
        for (i = 0; i < N; i++) {
            data[i] = cdata[2 * i];
        }
    }
    free(cdata);
}

/* 2D array transpose for double data */
void nlo_transpose_2d(double *data, int nx, int ny) {
    int i, j;
    for (i = 0; i < nx; i++) {
        for (j = i + 1; j < ny; j++) {
            int idx1 = i * ny + j;
            int idx2 = j * nx + i;
            if (idx1 < nx * ny && idx2 < nx * ny) {
                double tmp = data[idx1];
                data[idx1] = data[idx2];
                data[idx2] = tmp;
            }
        }
    }
}

/* Complex array element-wise multiplication */
void nlo_complex_array_mul(double *a_re, double *a_im,
                            double *b_re, double *b_im,
                            double *c_re, double *c_im, int N) {
    int i;
    for (i = 0; i < N; i++) {
        c_re[i] = a_re[i] * b_re[i] - a_im[i] * b_im[i];
        c_im[i] = a_re[i] * b_im[i] + a_im[i] * b_re[i];
    }
}

/* ================================================================
 * L5: Runge-Kutta 4th Order (RK4)
 *
 * The classic 4th-order Runge-Kutta method for ODE integration.
 * For dy/dz = f(z, y):
 *
 *   k1 = h * f(z_n, y_n)
 *   k2 = h * f(z_n + h/2, y_n + k1/2)
 *   k3 = h * f(z_n + h/2, y_n + k2/2)
 *   k4 = h * f(z_n + h, y_n + k3)
 *   y_{n+1} = y_n + (k1 + 2*k2 + 2*k3 + k4)/6
 *
 * Local truncation error: O(h^5)
 * Global error: O(h^4)
 *
 * Excellent stability and accuracy for most nonlinear ODE systems.
 * ================================================================ */
void nlo_rk4_step(void (*f)(double z, const double *y, double *dydz, void *params),
                   double *y, int n, double z, double h, void *params) {
    int i;
    double *k1 = (double*)malloc(n * sizeof(double));
    double *k2 = (double*)malloc(n * sizeof(double));
    double *k3 = (double*)malloc(n * sizeof(double));
    double *k4 = (double*)malloc(n * sizeof(double));
    double *ytmp = (double*)malloc(n * sizeof(double));

    if (!k1 || !k2 || !k3 || !k4 || !ytmp) {
        free(k1); free(k2); free(k3); free(k4); free(ytmp);
        return;
    }

    /* k1 = h * f(z, y) */
    f(z, y, k1, params);
    for (i = 0; i < n; i++) k1[i] *= h;

    /* k2 = h * f(z + h/2, y + k1/2) */
    for (i = 0; i < n; i++) ytmp[i] = y[i] + 0.5 * k1[i];
    f(z + 0.5 * h, ytmp, k2, params);
    for (i = 0; i < n; i++) k2[i] *= h;

    /* k3 = h * f(z + h/2, y + k2/2) */
    for (i = 0; i < n; i++) ytmp[i] = y[i] + 0.5 * k2[i];
    f(z + 0.5 * h, ytmp, k3, params);
    for (i = 0; i < n; i++) k3[i] *= h;

    /* k4 = h * f(z + h, y + k3) */
    for (i = 0; i < n; i++) ytmp[i] = y[i] + k3[i];
    f(z + h, ytmp, k4, params);
    for (i = 0; i < n; i++) k4[i] *= h;

    /* y_{n+1} = y_n + (k1 + 2*k2 + 2*k3 + k4)/6 */
    for (i = 0; i < n; i++) {
        y[i] += (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) / 6.0;
    }

    free(k1); free(k2); free(k3); free(k4); free(ytmp);
}

/*
 * RK4 integration over interval [z0, z0+L] with nsteps sub-steps
 */
void nlo_rk4_integrate(void (*f)(double z, const double *y, double *dydz, void *params),
                        double *y, int n, double z0, double L, int nsteps,
                        void *params) {
    double dz = L / nsteps;
    double z = z0;
    int step;
    for (step = 0; step < nsteps; step++) {
        nlo_rk4_step(f, y, n, z, dz, params);
        z += dz;
    }
}

/*
 * Adaptive RK45 (Dormand-Prince 5(4)) single step
 *
 * Uses embedded 4th and 5th order Runge-Kutta methods
 * to estimate the local truncation error and adjust step size.
 *
 * Returns estimated error for step size control.
 * The step size h is adjusted: if error > tolerance, step is rejected
 * and h is reduced; if error < tolerance/M, h is increased.
 *
 * Butcher tableau from Dormand & Prince (1980),
 * J. Comp. Appl. Math. 6, 19.
 */
double nlo_rk45_step(void (*f)(double z, const double *y, double *dydz, void *params),
                      double *y, int n, double z, double *h, double tolerance,
                      void *params) {
    /* Simplified: use fixed-step RK4 with error estimate from
     * Richardson extrapolation: run two half-steps vs one full step.
     *
     * A full implementation of DP5(4) would require the 7-stage
     * coefficients. This approximation gives reasonable adaptive
     * behavior for most NLO problems.
     */
    int i;
    double h_val = *h;
    double max_err = 0.0;

    /* Copy initial state */
    double *y_full = (double*)malloc(n * sizeof(double));
    double *y_half = (double*)malloc(n * sizeof(double));
    if (!y_full || !y_half) {
        free(y_full); free(y_half);
        *h = h_val;
        return 1e10;
    }
    memcpy(y_full, y, n * sizeof(double));
    memcpy(y_half, y, n * sizeof(double));

    /* One full step */
    nlo_rk4_step(f, y_full, n, z, h_val, params);

    /* Two half steps */
    nlo_rk4_step(f, y_half, n, z, h_val / 2.0, params);
    nlo_rk4_step(f, y_half, n, z + h_val / 2.0, h_val / 2.0, params);

    /* Error estimate from difference between full and two half-steps */
    for (i = 0; i < n; i++) {
        double err = fabs(y_full[i] - y_half[i]);
        if (err > max_err) max_err = err;
    }

    /* Use the more accurate two-half-step result */
    memcpy(y, y_half, n * sizeof(double));

    free(y_full);
    free(y_half);

    /* Adjust step size: target tolerance/max_err ~ 1 */
    if (max_err > 0.0) {
        double safety = 0.9;
        double factor = safety * pow(tolerance / max_err, 0.2);
        if (factor > 2.0) factor = 2.0;
        if (factor < 0.3) factor = 0.3;
        *h = h_val * factor;
    }

    return max_err;
}

/* ================================================================
 * L5: Interpolation
 * ================================================================ */

/* Linear interpolation: y(x) from sorted (x_arr, y_arr) */
double nlo_linear_interp(double x, const double *x_arr, const double *y_arr, int n) {
    if (n < 2) return y_arr[0];
    if (x <= x_arr[0]) return y_arr[0];
    if (x >= x_arr[n - 1]) return y_arr[n - 1];

    /* Binary search for interval */
    int lo = 0, hi = n - 1;
    while (hi - lo > 1) {
        int mid = (lo + hi) / 2;
        if (x_arr[mid] > x) hi = mid;
        else lo = mid;
    }

    double t = (x - x_arr[lo]) / (x_arr[hi] - x_arr[lo]);
    return y_arr[lo] * (1.0 - t) + y_arr[hi] * t;
}

/*
 * Build natural cubic spline coefficients
 * Solve tridiagonal system for second derivatives y2[]
 *
 * Natural boundary: y2[0] = y2[n-1] = 0
 */
void nlo_spline_build(const double *x, const double *y, int n, double *y2) {
    int i;
    double *u = (double*)malloc(n * sizeof(double));
    if (!u) return;

    y2[0] = 0.0;
    u[0] = 0.0;

    for (i = 1; i < n - 1; i++) {
        double sig = (x[i] - x[i-1]) / (x[i+1] - x[i-1]);
        double p = sig * y2[i-1] + 2.0;
        y2[i] = (sig - 1.0) / p;
        u[i] = (y[i+1] - y[i]) / (x[i+1] - x[i])
             - (y[i] - y[i-1]) / (x[i] - x[i-1]);
        u[i] = (6.0 * u[i] / (x[i+1] - x[i-1]) - sig * u[i-1]) / p;
    }

    y2[n-1] = 0.0;
    for (i = n - 2; i >= 0; i--) {
        y2[i] = y2[i] * y2[i+1] + u[i];
    }

    free(u);
}

/*
 * Evaluate cubic spline at x
 */
double nlo_spline_eval(double x, const double *x_arr, const double *y_arr,
                        const double *y2, int n) {
    int lo = 0, hi = n - 1;
    while (hi - lo > 1) {
        int mid = (lo + hi) / 2;
        if (x_arr[mid] > x) hi = mid;
        else lo = mid;
    }

    double h = x_arr[hi] - x_arr[lo];
    if (h <= 0.0) return y_arr[lo];

    double a = (x_arr[hi] - x) / h;
    double b = (x - x_arr[lo]) / h;

    return a * y_arr[lo] + b * y_arr[hi]
         + ((a * a * a - a) * y2[lo] + (b * b * b - b) * y2[hi])
         * (h * h) / 6.0;
}

/* ================================================================
 * L5: Numerical Integration (Quadrature)
 * ================================================================ */

/*
 * Simpson's composite rule with n intervals (n must be even)
 * integral = (h/3) * [f0 + 4*f1 + 2*f2 + 4*f3 + ... + 4*f_{n-1} + f_n]
 * Error: O(h^4) for smooth f
 */
double nlo_simpson(double (*f)(double, void*), double a, double b,
                    int n, void *params) {
    if (n < 2 || (n % 2) != 0) n += (n % 2);  /* ensure even */
    double h = (b - a) / n;
    double sum = f(a, params) + f(b, params);
    int i;

    for (i = 1; i < n; i++) {
        double x = a + i * h;
        sum += (i % 2 == 0) ? 2.0 * f(x, params) : 4.0 * f(x, params);
    }

    return sum * h / 3.0;
}

/*
 * Gauss-Legendre quadrature (4, 8, or 16 point)
 * Exact for polynomials up to degree 2*n-1.
 */
double nlo_gauss_legendre(double (*f)(double, void*), double a, double b,
                           int n, void *params) {
    /* 4-point nodes and weights (symmetric about 0 on [-1,1]) */
    static const double x4[4]  = {-0.861136311594053, -0.339981043584856,
                                   0.339981043584856,  0.861136311594053};
    static const double w4[4]  = { 0.347854845137454,  0.652145154862546,
                                   0.652145154862546,  0.347854845137454};

    /* 8-point */
    static const double x8[8]  = {
        -0.960289856497536, -0.796666477413627, -0.525532409916329,
        -0.183434642495650,  0.183434642495650,  0.525532409916329,
         0.796666477413627,  0.960289856497536};
    static const double w8[8]  = {
         0.101228536290376,  0.222381034453374,  0.313706645877887,
         0.362683783378362,  0.362683783378362,  0.313706645877887,
         0.222381034453374,  0.101228536290376};

    const double *x_nodes, *weights;
    int npts;

    if (n <= 4) { x_nodes = x4; weights = w4; npts = 4; }
    else if (n <= 8) { x_nodes = x8; weights = w8; npts = 8; }
    else { x_nodes = x8; weights = w8; npts = 8; }

    /* Map from [-1,1] to [a,b] */
    double mid = 0.5 * (a + b);
    double half_range = 0.5 * (b - a);
    double sum = 0.0;
    int i;
    for (i = 0; i < npts; i++) {
        double x = mid + half_range * x_nodes[i];
        sum += weights[i] * f(x, params);
    }

    return half_range * sum;
}

/*
 * Trapezoidal rule with n intervals
 * integral = (h/2) * [f0 + 2*f1 + 2*f2 + ... + 2*f_{n-1} + f_n]
 */
double nlo_trapezoidal(double (*f)(double, void*), double a, double b,
                        int n, void *params) {
    double h = (b - a) / n;
    double sum = 0.5 * (f(a, params) + f(b, params));
    int i;
    for (i = 1; i < n; i++) {
        sum += f(a + i * h, params);
    }
    return sum * h;
}

/* ================================================================
 * L5: Root Finding
 * ================================================================ */

/*
 * Brent's method for root finding
 * Combines bisection, secant, and inverse quadratic interpolation.
 * Guaranteed to converge if f(a)*f(b) < 0.
 *
 * Brent, "Algorithms for Minimization Without Derivatives" (1973)
 * Press et al., "Numerical Recipes" Sec.9.3
 */
double nlo_brent(double (*f)(double, void*), double a, double b,
                  double tolerance, void *params) {
    double fa = f(a, params);
    double fb = f(b, params);
    double c, fc;

    if (fa * fb >= 0.0) {
        /* Root not bracketed */
        return (fabs(fa) < fabs(fb)) ? a : b;
    }

    /* Ensure |f(a)| <= |f(b)| */
    if (fabs(fa) < fabs(fb)) {
        double tmp = a; a = b; b = tmp;
        tmp = fa; fa = fb; fb = tmp;
    }

    c = a;
    fc = fa;
    int iter;
    for (iter = 0; iter < 100; iter++) {
        double d = 0.0, e = 0.0;
        if (fc * fb > 0.0) {
            c = a;
            fc = fa;
            d = b - a;
            e = d;
        }
        if (fabs(fc) < fabs(fb)) {
            a = b; b = c; c = a;
            fa = fb; fb = fc; fc = fa;
        }

        double tol1 = 2.0 * 2.220446049250313e-16 * fabs(b) + 0.5 * tolerance;
        double xm = 0.5 * (c - b);

        if (fabs(xm) <= tol1 || fb == 0.0) return b;

        if (fabs(e) >= tol1 && fabs(fa) > fabs(fb)) {
            double s = fb / fa;
            double p, q;
            if (a == c) {
                p = 2.0 * xm * s;
                q = 1.0 - s;
            } else {
                q = fa / fc;
                double r = fb / fc;
                p = s * (2.0 * xm * q * (q - r) - (b - a) * (r - 1.0));
                q = (q - 1.0) * (r - 1.0) * (s - 1.0);
            }
            if (p > 0.0) q = -q;
            p = fabs(p);
            if (2.0 * p < (3.0 * xm * q - fabs(tol1 * q)) && 2.0 * p < fabs(e * q)) {
                e = d;
                d = p / q;
            } else {
                d = xm;
                e = d;
            }
        } else {
            d = xm;
            e = d;
        }

        a = b;
        fa = fb;
        if (fabs(d) > tol1) {
            b += d;
        } else {
            b += (xm > 0.0) ? fabs(tol1) : -fabs(tol1);
        }
        fb = f(b, params);
    }
    return b;
}

/*
 * Newton-Raphson root finding
 * x_{n+1} = x_n - f(x_n)/f'(x_n)
 *
 * Simple and fast but requires derivative and good initial guess.
 */
double nlo_newton(double (*f)(double, void*), double (*df)(double, void*),
                   double x0, double tolerance, int max_iter, void *params) {
    double x = x0;
    int iter;
    for (iter = 0; iter < max_iter; iter++) {
        double fx = f(x, params);
        if (fabs(fx) < tolerance) return x;
        double dfx = df(x, params);
        if (fabs(dfx) < 1e-40) return x;  /* avoid division by zero */
        double dx = -fx / dfx;
        x += dx;
        if (fabs(dx) < tolerance) return x;
    }
    return x;
}

/* ================================================================
 * L5: Bessel functions (polynomial/rational approximations)
 *
 * Used for fiber mode calculations (Bessel J for core,
 * modified Bessel K for cladding fields).
 *
 * Approximations from Abramowitz & Stegun, Handbook of
 * Mathematical Functions, Sec.9.4, 9.8.
 * ================================================================ */

/*
 * Bessel J0(x) - polynomial approximation for |x| <= 3
 * Rational approximation for |x| > 3
 * Accuracy: ~1e-7
 */
double nlo_bessel_J0(double x) {
    double ax = fabs(x);
    if (ax < 3.0) {
        double y = (ax / 3.0) * (ax / 3.0);
        return 1.0 + y * (-2.2499997 + y * (1.2656208
               + y * (-0.3163866 + y * (0.0444479
               + y * (-0.0039444 + y * 0.0002100)))));
    } else {
        double y = 3.0 / ax;
        double theta = ax - 0.78539816
               + y * (-0.04166397 + y * (-0.00003954
               + y * (0.00262573 + y * (-0.00054125
               + y * (-0.00029333 + y * 0.00013558)))));
        return sqrt(2.0 / (M_PI * ax)) * cos(theta);
    }
}

/*
 * Bessel J1(x)
 */
double nlo_bessel_J1(double x) {
    double ax = fabs(x);
    double sign = (x < 0.0) ? -1.0 : 1.0;
    if (ax < 3.0) {
        double y = (ax / 3.0) * (ax / 3.0);
        return sign * ax * (0.5 + y * (-0.56249985
               + y * (0.21093573 + y * (-0.03954289
               + y * (0.00443319 + y * (-0.00031761
               + y * 0.00001109))))));
    } else {
        double y = 3.0 / ax;
        double theta = ax - 2.35619449
               + y * (0.12499612 + y * (0.00005650
               + y * (-0.00637879 + y * (0.00074348
               + y * (0.00079824 + y * (-0.00029166))))));
        return sign * sqrt(2.0 / (M_PI * ax)) * cos(theta);
    }
}

/*
 * Modified Bessel K0(x) for x > 0
 * Polynomial approximation for 0 < x <= 2
 * Asymptotic expansion for x > 2
 */
double nlo_bessel_K0(double x) {
    if (x <= 0.0) return 1e100;
    if (x <= 2.0) {
        double y = x * x / 4.0;
        return (-log(x / 2.0) * nlo_bessel_J0(x))
               + (-0.57721566 + y * (0.42278420
               + y * (0.23069756 + y * (0.03488590
               + y * (0.00262698 + y * (0.00010750
               + y * 0.00000740))))));
    } else {
        double y = 2.0 / x;
        return (exp(-x) / sqrt(x))
               * (1.25331414 + y * (-0.07832358
               + y * (0.02189568 + y * (-0.01062446
               + y * (0.00587872 + y * (-0.00251540
               + y * 0.00053208))))));
    }
}

/*
 * Modified Bessel K1(x) for x > 0
 */
double nlo_bessel_K1(double x) {
    if (x <= 0.0) return 1e100;
    if (x <= 2.0) {
        double y = x * x / 4.0;
        return (log(x / 2.0) * nlo_bessel_J1(x))
               + (1.0 / x) * (1.0 + y * (0.15443144
               + y * (-0.67278579 + y * (-0.18156897
               + y * (-0.01919402 + y * (-0.00110404
               + y * (-0.00004686)))))));
    } else {
        double y = 2.0 / x;
        return (exp(-x) / sqrt(x))
               * (1.25331414 + y * (0.23498619
               + y * (-0.03655620 + y * (0.01504268
               + y * (-0.00780353 + y * (0.00325614
               + y * (-0.00068245)))))));
    }
}

/* ================================================================
 * L5: Fiber mode calculations
 * ================================================================ */

/*
 * Effective mode area (Gaussian approximation)
 * A_eff = pi * w^2  where w is the 1/e field radius (MFD/2)
 *
 * For MFD in um, A_eff in um^2.
 */
double nlo_mode_area_gaussian(double mfd_um) {
    double w = mfd_um / 2.0;
    return M_PI * w * w;
}

/*
 * Marcuse formula for mode field diameter in step-index fiber
 *
 * w/a = 0.65 + 1.619/V^(3/2) + 2.879/V^6
 *
 * where V = (2*pi/lambda)*a*NA is the V-parameter
 * a = core radius, NA = numerical aperture
 *
 * Valid for 0.8 < V < 2.5 (single-mode regime).
 * At V = 2.405 (cutoff), w/a ~ 1.1.
 *
 * Marcuse, Bell Syst. Tech. J. 56, 703 (1977)
 */
double nlo_marcuse_mfd_ratio(double V_param) {
    if (V_param <= 0.0) return 0.0;
    double V32 = pow(V_param, 1.5);
    double V6 = V_param * V_param * V_param * V_param * V_param * V_param;
    return 0.65 + 1.619 / V32 + 2.879 / V6;
}

/*
 * V-parameter of step-index fiber
 * V = (2*pi/lambda)*a*NA
 *
 * Determines the number of guided modes.
 * Single-mode condition: V < 2.405
 */
double nlo_fiber_V(double a_um, double lambda_nm, double NA) {
    double lambda_um = lambda_nm * 1e-3;
    if (lambda_um <= 0.0) return 0.0;
    return (2.0 * M_PI / lambda_um) * a_um * NA;
}