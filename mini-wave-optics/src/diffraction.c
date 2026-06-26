/**
 * diffraction.c - Fraunhofer and Fresnel diffraction
 *
 * L1 Definitions: Fraunhofer (far-field) and Fresnel (near-field)
 *   diffraction, single-slit sinc^2 pattern, N-slit interference-
 *   diffraction product, Airy pattern, grating equation
 * L2 Core Concepts: Huygens-Fresnel principle, Babinet's principle,
 *   Fraunhofer condition, Fresnel integrals (Cornu spiral)
 * L4 Fundamental Laws: Fresnel-Kirchhoff diffraction integral
 * L6 Canonical Systems: Single slit, N-slit grating, circular aperture
 *   (Airy disk), rectangular aperture, straight-edge diffraction
 *
 * Reference:
 *   Hecht "Optics" 5th ed., Ch.10 - Diffraction
 *   Born & Wolf "Principles of Optics" 7th ed., Ch.8
 *   Goodman "Introduction to Fourier Optics" 4th ed., Ch.4
 *   Airy (1835) - On the Diffraction of an Object-glass with Circular Aperture
 *   MIT 8.07
 */

#include "wave_optics.h"
#include <math.h>
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================
 * Bessel function J1(x) via series expansion
 *
 * J1(x) = x/2 * sum_{k=0}^{inf} (-1)^k (x/2)^{2k} / (k! (k+1)!)
 *
 * Accurate for x < 20 with 20 terms. For larger arguments, use
 * asymptotic form or call a library J1.
 *
 * @complexity O(N_terms) where N_terms approx 20
 * ============================================================ */
static double bessel_j1(double x)
{
    /* Handle negative x */
    double ax = fabs(x);
    int sign = (x < 0.0) ? -1 : 1;

    if (ax < 1e-15) return 0.0;

    double sum = 0.0;
    double term = 1.0;  /* k=0 term */
    double x_half_sq = (ax * ax) * 0.25;

    for (int k = 0; k < 30; k++) {
        if (k > 0) {
            term *= -x_half_sq / ((double)k * (double)(k + 1));
        }
        sum += term;
        if (fabs(term) < 1e-15 * fabs(sum) && k > 5) break;
    }

    return sign * (ax * 0.5) * sum;
}

/* ============================================================
 * sinc function: sinc(x) = sin(x)/x, sinc(0) = 1
 *
 * Used throughout diffraction theory for rectangular apertures.
 *
 * @complexity O(1)
 * ============================================================ */
static double sinc(double x)
{
    double ax = fabs(x);
    if (ax < 1e-12) return 1.0;  /* Taylor: sin(x)/x -> 1 */
    return sin(x) / x;
}

/* ============================================================
 * single_slit_intensity - Fraunhofer single-slit diffraction
 *
 * @math I(theta) = I0 [sin(beta)/beta]^2 = I0 sinc^2(beta)
 *
 * where beta = (pi a / lambda) sin theta
 *
 * a = slit width, lambda = wavelength, theta = observation angle
 *
 * Key features:
 *   Central maximum at theta = 0 (I = I0)
 *   First minimum at a sin theta = lambda  =>  theta_1 = lambda/a (small angle)
 *   Half-width of central maximum: Delta theta = lambda/a
 *   Secondary maxima at beta approx (m+1/2)pi, amplitude ~ 1/beta^2
 *
 * The sinc^2 pattern is the square of the Fourier transform of the
 * rectangular aperture function.
 *
 * Reference: Hecht sec10.2.1, Born & Wolf sec8.5.2
 *
 * @complexity O(1)
 * ============================================================ */
double single_slit_intensity(double a, double lambda, double theta, double I0)
{
    if (lambda <= 0.0 || a <= 0.0) return 0.0;
    double beta = M_PI * a * sin(theta) / lambda;
    double s = sinc(beta);
    return I0 * s * s;
}

/* ============================================================
 * single_slit_minima_angle - Angular positions of single-slit minima
 *
 * @math a sin theta_n = n lambda,  n = +/-1, +/-2, ...
 *
 * Note: n = 0 is the central MAXIMUM, not a minimum.
 * These are the zeros of the sinc(beta) pattern where beta = n pi.
 *
 * Returns the angle in radians. Returns NAN if |n lambda / a| > 1.
 *
 * @complexity O(1)
 * ============================================================ */
double single_slit_minima_angle(int n, double a, double lambda)
{
    if (n == 0 || a <= 0.0) return 0.0;
    double sin_val = n * lambda / a;
    if (fabs(sin_val) > 1.0) return NAN;
    return asin(sin_val);
}

/* ============================================================
 * n_slit_intensity - N-slit Fraunhofer diffraction (grating)
 *
 * @math I(theta) = I0 [sin(beta)/beta]^2 * [sin(N alpha)/sin(alpha)]^2
 *
 * where: beta = (pi a / lambda) sin theta    (single-slit envelope)
 *        alpha = (pi d / lambda) sin theta   (inter-slit interference)
 *
 * The product of the single-slit diffraction envelope and the
 * N-slit interference factor.
 *
 * Principal maxima:     d sin theta = m lambda     (all N waves in phase)
 * Minima (zeros):       d sin theta = p lambda/N   (p not multiple of N)
 * Secondary maxima:     N-2 between principal maxima
 * Missing orders:       when a principal max coincides with a single-slit min
 *
 * Reference: Hecht sec10.2.4, Born & Wolf sec8.6
 *
 * @complexity O(1)
 * ============================================================ */
double n_slit_intensity(int N, double a, double d, double lambda,
                         double theta, double I0)
{
    if (N < 1 || lambda <= 0.0 || a <= 0.0 || d <= 0.0) return 0.0;

    double beta  = M_PI * a * sin(theta) / lambda;
    double alpha = M_PI * d * sin(theta) / lambda;

    /* Single-slit envelope */
    double envelope = sinc(beta);
    envelope *= envelope;

    /* N-slit interference factor */
    double interf;
    double sin_alpha = sin(alpha);
    if (fabs(sin_alpha) < 1e-15) {
        /* alpha = m pi -> interference factor = N^2 */
        interf = (double)(N * N);
    } else {
        interf = sin((double)N * alpha) / sin_alpha;
        interf *= interf;
    }

    return I0 * envelope * interf / ((double)(N * N));  /* Normalize to I0 at center */
}

/* ============================================================
 * circular_aperture_intensity - Airy pattern
 *
 * @math I(theta) = I0 [2 J1(k a sin theta) / (k a sin theta)]^2
 *
 * where k = 2 pi / lambda, a = D/2 (radius), D = diameter
 *
 * First minimum: D sin theta = 1.22 lambda
 *
 * The Airy pattern is the Fraunhofer diffraction of a circular aperture.
 * It is the 2D Fourier transform of the circular pupil function (a circ
 * function), giving a J1(x)/x profile.
 *
 * This is the fundamental resolution limit of any circular-aperture
 * imaging system (telescope, microscope, camera, eye).
 *
 * Reference: Airy (1835), Hecht sec10.2.5, Born & Wolf sec8.5.2
 *
 * @complexity O(1) (J1 via series expansion ~O(30 ops))
 * ============================================================ */
double circular_aperture_intensity(double D, double lambda,
                                    double theta, double I0)
{
    if (lambda <= 0.0 || D <= 0.0) return 0.0;

    double k = 2.0 * M_PI / lambda;
    double a = D * 0.5;  /* radius */
    double x = k * a * sin(theta);

    if (fabs(x) < 1e-12) return I0;  /* Central maximum */

    double j1_val = bessel_j1(x);
    double val = 2.0 * j1_val / x;
    return I0 * val * val;
}

/* ============================================================
 * airy_disk_radius - Angular radius of first minimum of Airy pattern
 *
 * @math theta_1 = 1.22 lambda / D (radians)
 *
 * The Airy disk radius is the angular distance from center to the
 * first zero of J1(x), which occurs at x = 3.8317... = 1.22 pi.
 *
 * This defines the Rayleigh resolution criterion.
 *
 * @complexity O(1)
 * ============================================================ */
double airy_disk_radius(double lambda, double D)
{
    if (D <= 0.0) return INFINITY;
    return 1.22 * lambda / D;
}

/* ============================================================
 * rayleigh_resolution_angle - Rayleigh criterion
 *
 * @math Delta theta_min = 1.22 lambda / D
 *
 * Two incoherent point sources are just resolved when the central
 * maximum of one Airy pattern falls on the first minimum of the other.
 * At this separation, the combined intensity has a dip of ~26% in the
 * center (the Rayleigh dip).
 *
 * Reference: Lord Rayleigh (1879), Hecht sec10.2.5
 *
 * @complexity O(1)
 * ============================================================ */
double rayleigh_resolution_angle(double lambda, double D)
{
    return airy_disk_radius(lambda, D);
}

/* ============================================================
 * rectangular_aperture_intensity - Fraunhofer 2D rectangular aperture
 *
 * @math I(theta_x, theta_y) = I0 [sin(alpha)/alpha]^2 [sin(beta)/beta]^2
 *
 * where: alpha = (pi a / lambda) sin theta_x
 *        beta  = (pi b / lambda) sin theta_y
 *
 * a = width in x, b = width in y
 *
 * This is the 2D separable extension of the single-slit pattern.
 * The intensity pattern is the product of sinc^2 functions in each
 * independent direction.
 *
 * Reference: Hecht sec10.2.3
 *
 * @complexity O(1)
 * ============================================================ */
double rectangular_aperture_intensity(double a, double b, double lambda,
                                       double theta_x, double theta_y, double I0)
{
    if (lambda <= 0.0 || a <= 0.0 || b <= 0.0) return 0.0;

    double alpha = M_PI * a * sin(theta_x) / lambda;
    double beta  = M_PI * b * sin(theta_y) / lambda;

    double sx = sinc(alpha);
    double sy = sinc(beta);
    return I0 * sx * sx * sy * sy;
}

/* ============================================================
 * grating_principal_maxima - Angular positions of m-th order maximum
 *
 * @math d (sin theta_m + sin theta_i) = m lambda
 *
 * For normal incidence (theta_i = 0): d sin theta_m = m lambda
 *
 * Returns the diffraction angle theta_m in radians.
 * Returns NAN if |m lambda/d - sin(theta_i)| > 1 (evanescent order).
 *
 * @complexity O(1)
 * ============================================================ */
double grating_principal_maxima(int m, double d, double lambda, double theta_i)
{
    if (d <= 0.0) return NAN;

    double sin_val = (double)m * lambda / d - sin(theta_i);
    if (fabs(sin_val) > 1.0) return NAN;
    return asin(sin_val);
}

/* ============================================================
 * grating_resolving_power - Chromatic resolving power of a grating
 *
 * @math R = lambda / Delta lambda = m N
 *
 * m = diffraction order (1, 2, ...)
 * N = total number of illuminated grooves
 *
 * Based on the Rayleigh criterion applied to the grating's
 * principal maxima: two wavelengths separated by Delta lambda
 * are resolved when the m-th order maximum of lambda+Delta lambda
 * falls on the first minimum of lambda in the same order.
 *
 * For a blazed grating, m can be large (10-100), giving R ~ 10^5-10^6.
 *
 * Reference: Hecht sec10.2.7
 *
 * @complexity O(1)
 * ============================================================ */
double grating_resolving_power(int m, int N)
{
    if (m < 0) m = -m;
    return (double)(m * N);
}

/* ============================================================
 * grating_free_spectral_range - Free spectral range
 *
 * @math Delta lambda_FSR = lambda / m
 *
 * In frequency: Delta nu_FSR = nu / m
 *
 * Wavelength range before adjacent orders (m, m+1) overlap.
 *
 * @complexity O(1)
 * ============================================================ */
double grating_free_spectral_range(double lambda, int m)
{
    if (m <= 0) return INFINITY;
    return lambda / (double)m;
}

/* ============================================================
 * grating_angular_dispersion - Angular dispersion
 *
 * @math d theta / d lambda = m / (d cos theta)
 *
 * Rate of change of diffraction angle with wavelength.
 * Larger for higher orders (m) and smaller grating periods (d).
 *
 * Reference: Hecht sec10.2.7
 *
 * @complexity O(1)
 * ============================================================ */
double grating_angular_dispersion(int m, double d, double theta)
{
    if (d <= 0.0) return INFINITY;
    double cos_theta = cos(theta);
    if (fabs(cos_theta) < 1e-15) return INFINITY;
    return (double)m / (d * cos_theta);
}

/* ============================================================
 * fresnel_integrals - Fresnel cosine and sine integrals
 *
 * @math C(v) = integral_0^v cos(pi t^2 / 2) dt
 * @math S(v) = integral_0^v sin(pi t^2 / 2) dt
 *
 * Evaluated using Boersma's rational approximations or, for this
 * implementation, numerical integration with Simpson's rule.
 *
 * The Cornu spiral is the parametric curve (C(v), S(v)) in the
 * complex plane. The amplitude of Fresnel diffraction is proportional
 * to the length of a chord on this spiral.
 *
 * Reference: Abramowitz & Stegun sec7.3, Hecht sec10.3, Born & Wolf sec8.7
 *
 * Uses composite Simpson's rule with adaptive step count for accuracy.
 *
 * @param v   Upper limit of integration
 * @param cv  Output: C(v)
 * @param sv  Output: S(v)
 * @complexity O(N_steps) where N_steps scales with |v|
 * ============================================================ */
void fresnel_integrals(double v, double *cv, double *sv)
{
    if (!cv || !sv) return;

    if (fabs(v) < 1e-15) {
        *cv = 0.0;
        *sv = 0.0;
        return;
    }

    /* Use symmetry: C(-v) = -C(v), S(-v) = -S(v) */
    int sign = (v < 0.0) ? -1 : 1;
    double v_abs = fabs(v);

    /* Adaptive number of steps */
    int n = (int)(100.0 + 50.0 * v_abs);
    if (n < 100) n = 100;
    if (n > 10000) n = 10000;
    /* Ensure n is even for Simpson's rule */
    if (n % 2 != 0) n++;

    double h = v_abs / (double)n;
    double sum_c = 0.0, sum_s = 0.0;

    /* Simpson's composite rule: endpoints + weighted interior points */
    for (int i = 0; i <= n; i++) {
        double t = (double)i * h;
        double arg = M_PI * 0.5 * t * t;
        double fc = cos(arg);
        double fs = sin(arg);
        double weight;
        if (i == 0 || i == n) weight = 1.0;
        else if (i % 2 == 1)  weight = 4.0;
        else                   weight = 2.0;
        sum_c += weight * fc;
        sum_s += weight * fs;
    }

    *cv = sign * (h / 3.0) * sum_c;
    *sv = sign * (h / 3.0) * sum_s;
}

/* ============================================================
 * fresnel_straight_edge_intensity - Intensity behind a straight edge
 *
 * Uses the Cornu spiral: the Fresnel integrals evaluated from v0
 * to infinity give the complex amplitude at the observation point.
 *
 * For a straight edge at v0 (v0 < 0 = illuminated region, v0 > 0 =
 * geometrically shadowed region):
 *
 * I(v0)/I0 = (1/2) { [C(v0) + 1/2]^2 + [S(v0) + 1/2]^2 }
 *
 * where C(inf) = S(inf) = 1/2.
 *
 * Reference: Hecht sec10.3.4, Born & Wolf sec8.7
 *
 * @complexity O(N_steps) due to Fresnel integral evaluation
 * ============================================================ */
double fresnel_straight_edge_intensity(double v0, double I0)
{
    double cv, sv;
    fresnel_integrals(v0, &cv, &sv);

    /* C(inf)=0.5, S(inf)=0.5 */
    double dC = 0.5 + cv;  /* Actually C(inf) - C(v0) = 0.5 - C(v0) for edge */
    double dS = 0.5 + sv;  /* Wait: C(inf)=0.5, S(inf)=0.5 */

    /* The unobstructed half-plane contribution:
     * For an edge at v0, the complex amplitude at P is proportional
     * to the chord from (C(v0), S(v0)) to (C(inf), S(inf)) = (0.5, 0.5)
     */
    dC = 0.5 - cv;
    dS = 0.5 - sv;

    double intens = 0.5 * I0 * (dC * dC + dS * dS);
    return intens;
}
