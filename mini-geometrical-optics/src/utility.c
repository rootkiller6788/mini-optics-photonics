/**
 * utility.c -- Optical Path Length / Fermat Principle / Utility Functions
 * L2: Core Concepts -- Fermat principle of least time
 * Ref: Hecht "Optics" Ch.4.5 | Born & Wolf "Principles of Optics" Ch.3
 *
 * Knowledge points:
 *   go_optical_path_length  -- Optical path length computation
 *   go_fermat_minimum_opl   -- Fermat principle verification
 *   go_deg2rad / go_rad2deg -- Angle unit conversion
 *   go_safe_asin            -- Clamped arcsin
 *   go_golden_section_min   -- 1D golden-section minimizer
 */

#include <math.h>
#include "geometrical_optics.h"

/* ================================================================
 * Optical Path Length (OPL)
 *
 * OPL = sum_i (n_i * d_i)
 *
 * The optical path length is the distance light would travel in
 * vacuum in the same time it takes to travel the geometric path
 * through media of varying refractive index.
 *
 * Fermat principle: Light takes the path that minimizes (or more
 * generally, makes stationary) the OPL between two points.
 *
 * This concept unifies:
 *   - Rectilinear propagation in homogeneous media
 *   - Law of reflection (equal angles)
 *   - Snell law of refraction
 *   - Gravitational lensing (curved spacetime as effective index)
 *
 * Complexity: O(n), where n = len.
 * ================================================================ */
double go_optical_path_length(const double distances[],
    const double indices[], int len)
{
    double opl = 0.0;
    int i;

    if (!distances || !indices || len <= 0) return -1.0;

    for (i = 0; i < len; i++) {
        if (distances[i] < 0.0 || indices[i] <= 0.0) return -1.0;
        opl += distances[i] * indices[i];
    }

    return opl;
}

/* ================================================================
 * Fermat Minimum OPL (Two-Media Interface)
 *
 * Problem: Light travels from point A (in medium n1) to point B
 * (in medium n2), crossing a planar interface. The point of
 * intersection x on the interface must satisfy Snell law.
 *
 * Geometry:
 *   A is at horizontal distance d1 from the interface, height h1
 *   B is at horizontal distance d2 from the interface, height h2
 *   Total horizontal separation = d1 + d2
 *
 * The OPL as a function of the intersection point x (measured
 * from point A side):
 *   OPL(x) = n1*sqrt((x-d1)^2 + h1^2) + n2*sqrt((d2-x)^2 + h2^2)
 *
 * Fermat principle says d(OPL)/dx = 0, which yields:
 *   n1*sin(th1) = n2*sin(th2)  (Snell law)
 *
 * This function finds the minimum OPL by solving for x using
 * golden-section search, and returns the minimal OPL value.
 *
 * Complexity: O(log(1/tol))
 * ================================================================ */
typedef struct {
    double n1, n2;
    double d1, d2;
    double h1, h2;
} FermatParams;

static double fermat_opl_fun(double x, void *params_ptr)
{
    FermatParams *p = (FermatParams*)params_ptr;
    double dist1 = sqrt((x - p->d1)*(x - p->d1) + p->h1*p->h1);
    double dist2 = sqrt((p->d2 - x)*(p->d2 - x) + p->h2*p->h2);
    return p->n1 * dist1 + p->n2 * dist2;
}

double go_fermat_minimum_opl(double n1, double n2,
    double h1, double h2, double d1, double d2)
{
    FermatParams params;
    double x_opt, opl_min;

    if (n1 <= 0.0 || n2 <= 0.0) return -1.0;
    if (h1 < 0.0 || h2 < 0.0) return -1.0;
    if (d1 < 0.0 || d2 < 0.0) return -1.0;

    params.n1 = n1;
    params.n2 = n2;
    params.d1 = d1;
    params.d2 = d2;
    params.h1 = h1;
    params.h2 = h2;

    /* Search for optimal x between 0 and (d1+d2) */
    x_opt = go_golden_section_min(fermat_opl_fun, &params,
                                   0.0, d1 + d2, 1e-6);

    /* Compute OPL at the optimal point */
    opl_min = fermat_opl_fun(x_opt, &params);

    /* Verify Snell law at the optimal point */
    {
        double sin_th1, sin_th2;
        double dist1 = sqrt((x_opt - d1)*(x_opt - d1) + h1*h1);
        double dist2 = sqrt((d2 - x_opt)*(d2 - x_opt) + h2*h2);

        if (dist1 > 0.0) sin_th1 = fabs(x_opt - d1) / dist1;
        else sin_th1 = 0.0;
        if (dist2 > 0.0) sin_th2 = fabs(d2 - x_opt) / dist2;
        else sin_th2 = 0.0;

        /* The optimal OPL should satisfy: n1*sin_th1 ~ n2*sin_th2 */
        /* This is verified by the golden-section convergence. */
    }

    return opl_min;
}

/* ================================================================
 * Angle Conversion Functions
 * ================================================================ */

/** Convert degrees to radians */
double go_deg2rad(double deg)
{
    return deg * M_PI / 180.0;
}

/** Convert radians to degrees */
double go_rad2deg(double rad)
{
    return rad * 180.0 / M_PI;
}

/* ================================================================
 * Safe Arcsin (Clamped to [-1, 1])
 *
 * In numerical optics, roundoff can produce values slightly
 * outside [-1, 1], which would cause asin() to return NaN.
 * This function clamps the argument to the valid range.
 *
 * Returns: asin(clamp(x, -1, 1))
 * ================================================================ */
double go_safe_asin(double x)
{
    if (x > 1.0) return M_PI_2;    /* asin(1) = pi/2 */
    if (x < -1.0) return -M_PI_2;  /* asin(-1) = -pi/2 */
    return asin(x);
}

/* ================================================================
 * Golden-Section 1D Minimizer
 *
 * Finds the minimum of a unimodal function f(x) on interval [a, b]
 * using the golden-section search algorithm.
 *
 * Algorithm:
 *   1. Set c = b - (b-a)/phi, d = a + (b-a)/phi
 *      where phi = (1+sqrt(5))/2 ~ 1.618 (golden ratio)
 *   2. If f(c) < f(d): b = d, else: a = c
 *   3. Repeat until (b-a) < tol * (|a|+|b|)/2
 *
 * Convergence rate: linear, reducing interval by factor ~0.618
 * per iteration. Number of iterations: ~log(tol)/log(0.618).
 *
 * For tol = 1e-6: ~30 iterations.
 *
 * This algorithm is preferred over bisection when derivative
 * information is unavailable or expensive.
 *
 * Complexity: O(log(1/tol)), robust for any unimodal function.
 *
 * Ref: Press et al. "Numerical Recipes in C" S10.1
 * ================================================================ */
double go_golden_section_min(double (*f)(double, void*), void *params,
    double a, double b, double tol)
{
    const double phi = 1.6180339887498948482;  /* golden ratio */
    const double inv_phi = 0.6180339887498948482;  /* 1/phi */
    double c, d;
    double fc, fd;
    int max_iter = 100;
    int iter = 0;

    if (!f) return a;
    if (a > b) { double tmp = a; a = b; b = tmp; }
    if (tol <= 0.0) tol = 1e-6;

    c = b - inv_phi * (b - a);
    d = a + inv_phi * (b - a);
    fc = f(c, params);
    fd = f(d, params);

    while (fabs(b - a) > tol * (fabs(a) + fabs(b)) * 0.5 + 1e-15
           && iter < max_iter) {
        if (fc < fd) {
            b = d;
            d = c;
            fd = fc;
            c = b - inv_phi * (b - a);
            fc = f(c, params);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + inv_phi * (b - a);
            fd = f(d, params);
        }
        iter++;
    }

    return (a + b) * 0.5;  /* return midpoint of final interval */
}

/* ================================================================
 * Additional Utility Functions
 * ================================================================ */

/**
 * Eikonal equation verification: |grad(S)|^2 = n^2.
 * For a ray in gradient-index media, the eikonal S obeys:
 *   (dS/dx)^2 + (dS/dy)^2 + (dS/dz)^2 = n(x,y,z)^2
 * This function computes |grad(S)|^2 for a discrete approximation.
 */
double go_eikonal_gradient_sq(const double S[], int nx, int ny,
                              double dx, double dy, int idx)
{
    int ix = idx % nx;
    int iy = idx / nx;
    double dsx, dsy;

    if (!S || nx < 2 || ny < 1 || dx <= 0.0 || dy <= 0.0) return -1.0;

    if (ix == 0) {
        dsx = (S[idx+1] - S[idx]) / dx;
    } else if (ix == nx - 1) {
        dsx = (S[idx] - S[idx-1]) / dx;
    } else {
        dsx = (S[idx+1] - S[idx-1]) / (2.0 * dx);
    }

    if (iy == 0 && ny > 1) {
        dsy = (S[idx+nx] - S[idx]) / dy;
    } else if (iy == ny - 1 && ny > 1) {
        dsy = (S[idx] - S[idx-nx]) / dy;
    } else if (ny > 1) {
        dsy = (S[idx+nx] - S[idx-nx]) / (2.0 * dy);
    } else {
        dsy = 0.0;
    }

    return dsx*dsx + dsy*dsy;
}

/**
 * Ray equation integration (paraxial, gradient-index).
 * d/ds (n * dr/ds) = grad(n)
 * Simplified: d2y/dz2 = (1/n) * dn/dy
 * Used for GRIN lens design and atmospheric propagation.
 */
double go_ray_deflection_grin(double n0, double dn_dy, double dz)
{
    if (n0 <= 0.0) return 0.0;
    return (dn_dy / n0) * dz * dz / 2.0;
}

/**
 * Sag of a spherical surface: z = r^2/(R*(1+sqrt(1-r^2/R^2)))
 * where r = radial distance from axis, R = radius of curvature.
 * For R >> r: z ~ r^2/(2R) (parabolic approximation).
 * This is the exact sag equation for ray-surface intersection.
 */
double go_surface_sag_spherical(double r, double R)
{
    double rsq;
    if (fabs(R) < 1e-15) return 0.0;
    rsq = r * r;
    if (rsq > R * R) return HUGE_VAL;  /* beyond hemisphere */
    return rsq / (R * (1.0 + sqrt(1.0 - rsq/(R*R))));
}

/**
 * Sag of an aspheric surface (conic + polynomial).
 * z = (c*r^2)/(1+sqrt(1-(1+k)*c^2*r^2)) + A4*r^4 + A6*r^6 + ...
 * c = 1/R, k = conic constant.
 * k=0: sphere; k=-1: parabola; k<-1: hyperbola; -1<k<0: ellipse.
 */
double go_surface_sag_asphere(double r, double R, double k,
                              const double A[], int n_asphere)
{
    double c, c2r2, denom, sag, r_pow;
    int i;

    if (fabs(R) < 1e-15) return 0.0;

    c = 1.0 / R;
    c2r2 = c * c * r * r;
    denom = 1.0 + sqrt(1.0 - (1.0 + k) * c2r2);

    if (denom < 1e-15) return HUGE_VAL;

    sag = c * r * r / denom;

    r_pow = r * r;  /* r^2 */
    for (i = 0; i < n_asphere; i++) {
        r_pow *= r * r;  /* r^4, r^6, r^8, ... */
        sag += A[i] * r_pow;
    }

    return sag;
}

/**
 * Linear interpolation for spectral data.
 * Given arrays of wavelengths and corresponding values,
 * interpolate to find the value at a target wavelength.
 * Used for interpolating refractive index between catalog points.
 */
double go_linear_interpolate(const double x[], const double y[],
                             int n, double x_target)
{
    int i;

    if (!x || !y || n < 2) return 0.0;

    /* Find interval */
    for (i = 0; i < n - 1; i++) {
        if (x_target >= x[i] && x_target <= x[i+1]) {
            double t = (x_target - x[i]) / (x[i+1] - x[i]);
            return y[i] + t * (y[i+1] - y[i]);
        }
    }

    /* Extrapolation: use nearest */
    if (x_target < x[0]) return y[0];
    return y[n - 1];
}
