/**
 * interference.c - Two-beam and multiple-beam interference
 *
 * L1 Definitions: Interference pattern, fringe visibility, path difference,
 *   constructive/destructive interference condition
 * L2 Core Concepts: Young's double-slit, thin-film interference,
 *   Newton's rings, Michelson interferometer, Fabry-Perot etalon,
 *   Mach-Zehnder interferometer
 * L4 Fundamental Laws: Superposition principle for coherent waves,
 *   Airy function for multiple-beam interference
 * L6 Canonical Systems: Young's experiment (1801), thin-film colors,
 *   Fabry-Perot spectroscopy
 *
 * Reference:
 *   Hecht "Optics" 5th ed., Ch.9 - Interference
 *   Born & Wolf "Principles of Optics" 7th ed., Ch.7
 *   Michelson, "Studies in Optics" (1927)
 *   Fabry & Perot, Ann. Chim. Phys. 16, 115 (1899)
 *   MIT 8.07
 */

#include "wave_optics.h"
#include <math.h>
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================
 * two_wave_interference - Two-beam interference
 *
 * @math I = I1 + I2 + 2 sqrt(I1 I2) cos(Delta phi)
 *
 * The interference term 2 sqrt(I1 I2) cos(Delta phi) can be
 * positive (constructive) or negative (destructive).
 *
 * Maxima: Delta phi = 2 m pi      => I_max = I1 + I2 + 2 sqrt(I1 I2)
 * Minima: Delta phi = (2m+1) pi   => I_min = I1 + I2 - 2 sqrt(I1 I2)
 *
 * Reference: Hecht sec9.1, Born & Wolf sec7.2
 *
 * @comment The cosine term encodes the phase correlation between
 *          the two interfering beams. For incoherent beams, the
 *          time-averaged interference term vanishes.
 * ============================================================ */
double two_wave_interference(double I1, double I2, double delta_phi)
{
    if (I1 < 0.0) I1 = 0.0;
    if (I2 < 0.0) I2 = 0.0;
    return I1 + I2 + 2.0 * sqrt(I1 * I2) * cos(delta_phi);
}

/* ============================================================
 * young_fringe_intensity - Young's double-slit irradiance
 *
 * @math I(theta) = I0 cos^2(pi d sin theta / lambda)
 *
 * Assumptions:
 *   1. Equal-amplitude coherent point sources at slits
 *   2. Far-field observation (Fraunhofer)
 *   3. Small angles: sin theta approx y/L for screen distance L
 *
 * Bright fringes: d sin theta = m lambda,     m = 0, +/-1, +/-2, ...
 * Dark fringes:   d sin theta = (m+1/2) lambda
 *
 * Reference: Young (1801) Bakerian Lecture, Hecht sec9.3
 *
 * @param d      Slit separation [m]
 * @param lambda Wavelength [m]
 * @param theta  Observation angle from normal [rad]
 * @param I0     Peak intensity (at theta=0 for equal amplitudes)
 * @return       Intensity at angle theta
 * @complexity   O(1)
 * ============================================================ */
double young_fringe_intensity(double d, double lambda, double theta, double I0)
{
    if (lambda <= 0.0) return 0.0;
    double arg = M_PI * d * sin(theta) / lambda;
    return I0 * cos(arg) * cos(arg);
}

/* ============================================================
 * young_fringe_position - Position of m-th order bright fringe on screen
 *
 * @math y_m = m lambda L / d
 *
 * Linear approximation valid for small angles (sin theta approx y/L).
 * m = 0: central maximum
 * m > 0: bright fringe on positive y side
 * m < 0: bright fringe on negative y side
 *
 * Fringe spacing: Delta y = lambda L / d
 *
 * @complexity O(1)
 * ============================================================ */
double young_fringe_position(int m, double lambda, double L, double d)
{
    if (d <= 0.0) return INFINITY;
    return m * lambda * L / d;
}

/* ============================================================
 * fringe_visibility - Michelson visibility
 *
 * @math V = (I_max - I_min) / (I_max + I_min),  V in [0,1]
 *
 * V = 1 for perfectly coherent equal-amplitude beams.
 * V = |gamma_12| for partially coherent beams with equal intensity.
 * V = 2 sqrt(I1 I2) / (I1 + I2) |gamma_12| in general.
 *
 * For incoherent light, V = 0 (no observable fringes).
 *
 * @complexity O(1)
 * ============================================================ */
double fringe_visibility(double I_max, double I_min)
{
    double denom = I_max + I_min;
    if (denom <= 0.0) return 0.0;
    double vis = (I_max - I_min) / denom;
    if (vis < 0.0) vis = 0.0;
    if (vis > 1.0) vis = 1.0;
    return vis;
}

/* ============================================================
 * thin_film_reflectance - Reflectance of single thin film (normal incidence)
 *
 * Uses the Airy summation formula for infinite multiple-beam interference:
 *
 * Total amplitude reflection coefficient:
 *   r_total = (r1 + r2 e^{-i delta}) / (1 + r1 r2 e^{-i delta})
 *
 * where delta = 4 pi n_film d cos(theta_t) / lambda is the round-trip
 * phase, and r1, r2 are the Fresnel reflection coefficients at the two
 * interfaces.
 *
 * For normal incidence:
 *   r1 = (n_inc - n_film) / (n_inc + n_film)
 *   r2 = (n_film - n_sub) / (n_film + n_sub)
 *
 * Reflectance R = |r_total|^2
 *
 * Reference: Hecht sec9.6, Macleod "Thin-Film Optical Filters" sec2.2
 *
 * @complexity O(1)
 * ============================================================ */
double thin_film_reflectance(double n_film, double n_sub, double n_inc,
                              double d, double lambda, double theta_i)
{
    if (n_inc <= 0.0 || n_film <= 0.0 || n_sub <= 0.0 || lambda <= 0.0)
        return -1.0;

    /* Snell's law for angle inside film */
    double sin_t = n_inc * sin(theta_i) / n_film;
    if (sin_t > 1.0) return 1.0;  /* Total internal reflection at first interface */
    double theta_t = asin(sin_t);

    /* Fresnel reflection coefficients at interfaces (normal if theta_i=0) */
    double r1, r2;
    if (fabs(theta_i) < 1e-12) {
        /* Normal incidence */
        r1 = (n_inc - n_film) / (n_inc + n_film);
        r2 = (n_film - n_sub) / (n_film + n_sub);
    } else {
        /* Oblique incidence - use s-polarization Fresnel coefficients */
        double n1_ct = n_inc * cos(theta_i);
        double n2_ct = n_film * cos(theta_t);
        r1 = (n1_ct - n2_ct) / (n1_ct + n2_ct);
        /* For r2, need angle in substrate, but use normal approx for simplicity */
        r2 = (n_film - n_sub) / (n_film + n_sub);
    }

    /* Round-trip phase */
    double delta = 4.0 * M_PI * n_film * d * cos(theta_t) / lambda;

    /* Total reflection coefficient using Airy formula */
    double complex r_total_num = r1 + r2 * cexp(-I * delta);
    double complex r_total_den = 1.0 + r1 * r2 * cexp(-I * delta);
    double complex r_total = r_total_num / r_total_den;

    double R = creal(r_total) * creal(r_total)
             + cimag(r_total) * cimag(r_total);

    if (R > 1.0) R = 1.0;
    if (R < 0.0) R = 0.0;
    return R;
}

/* ============================================================
 * thin_film_max_reflectance - Check quarter-wave condition for maximum R
 *
 * For maximum reflectance, the round-trip phase should satisfy:
 *   2 n_film d cos(theta_t) = (m + 1/2) lambda,  m = 0, 1, 2, ...
 *
 * This is the quarter-wave optical thickness condition:
 *   n_film d = (2m+1) lambda / 4 cos(theta_t)
 *
 * Returns 1 if condition is satisfied within 5% tolerance.
 *
 * @complexity O(1)
 * ============================================================ */
int thin_film_max_reflectance(double n_film, double d, double lambda,
                               double theta_t, int order)
{
    if (n_film <= 0.0 || d <= 0.0 || lambda <= 0.0 || order < 0) return 0;
    double optical_path = 2.0 * n_film * d * cos(theta_t);
    double target = (order + 0.5) * lambda;
    double diff = fabs(optical_path - target);
    /* Within 5% tolerance */
    return (diff < 0.05 * target) ? 1 : 0;
}

/* ============================================================
 * newton_rings_radius - Radius of m-th Newton's ring (bright, reflection)
 *
 * @math r_m = sqrt(m lambda R_curv)
 *
 * Geometry: air gap between a plano-convex lens (radius R_curv) and
 * a flat glass plate. In reflected light, bright rings appear at
 * thickness t = m lambda/2 (constructive interference from the two
 * reflected beams with pi phase shift at the air-glass interface).
 *
 * The ring radius relates to lens curvature: r_m^2 = 2 R_curv t
 * Therefore: r_m^2 = m lambda R_curv
 *
 * Reference: Hecht sec9.6.4, Jenkins & White "Fundamentals of Optics" Ch.13
 *
 * @complexity O(1)
 * ============================================================ */
double newton_rings_radius(int m, double lambda, double R_curv)
{
    if (m < 0 || lambda <= 0.0 || R_curv <= 0.0) return -1.0;
    if (m == 0) return 0.0;  /* Center spot: zero path difference */
    return sqrt((double)m * lambda * R_curv);
}

/* ============================================================
 * michelson_path_difference - Path difference in Michelson interferometer
 *
 * @math Delta L = 2 (d1 - d2)
 *
 * where d1, d2 are distances from beamsplitter to mirrors M1, M2.
 * The factor 2 accounts for the round trip.
 *
 * Constructive interference: Delta L = m lambda
 * Destructive interference:  Delta L = (m + 1/2) lambda
 *
 * @complexity O(1)
 * ============================================================ */
double michelson_path_difference(double d1, double d2)
{
    return 2.0 * (d1 - d2);
}

/* ============================================================
 * michelson_fringe_count - Number of fringes that cross for mirror displacement
 *
 * @math N = 2 Delta L / lambda
 *
 * Each displacement of lambda/2 of one mirror causes one fringe to
 * pass a reference mark. Historically used for precision length
 * measurement: Michelson measured the standard meter in terms of
 * cadmium red line wavelength (1892-1893).
 *
 * @complexity O(1)
 * ============================================================ */
double michelson_fringe_count(double delta_L, double lambda)
{
    if (lambda <= 0.0) return INFINITY;
    return 2.0 * delta_L / lambda;
}

/* ============================================================
 * fabry_perot_response - Fabry-Perot etalon transmission
 *
 * @math T = T_max / [1 + F sin^2(delta/2)]
 *
 * where:
 *   delta = 4 pi n d cos(theta_t) / lambda  (round-trip phase)
 *   F = 4R / (1-R)^2                         (coefficient of finesse)
 *   T_max = 1 (for lossless mirrors)
 *
 * The Airy function describes multiple-beam interference in a
 * plane-parallel etalon. Transmission maxima occur when delta = 2 m pi.
 *
 * Finesse F* = pi sqrt(F) / 2 = pi sqrt(R) / (1-R)
 *
 * Reference: Fabry & Perot (1899), Hecht sec9.6.3
 *
 * @param R       Mirror reflectance (power, both mirrors assumed equal)
 * @param d       Etalon spacing [m]
 * @param n       Refractive index of medium between mirrors
 * @param lambda  Wavelength [m]
 * @param theta_i Incidence angle [rad]
 * @param T       Output: transmission
 * @param Fcoeff  Output: coefficient of finesse F = 4R/(1-R)^2
 * @param finesse Output: reflecting finesse
 * @complexity O(1)
 * ============================================================ */
void fabry_perot_response(double R, double d, double n, double lambda,
                           double theta_i, double *T,
                           double *Fcoeff, double *finesse)
{
    if (R < 0.0) R = 0.0;
    if (R >= 1.0) R = 0.9999;
    if (lambda <= 0.0 || n <= 0.0 || d <= 0.0) {
        if (T) *T = 0.0;
        if (Fcoeff) *Fcoeff = 0.0;
        if (finesse) *finesse = 0.0;
        return;
    }

    double F_val = 4.0 * R / ((1.0 - R) * (1.0 - R));
    double theta_t = asin(sin(theta_i) / n);
    double delta = 4.0 * M_PI * n * d * cos(theta_t) / lambda;
    double sin_half = sin(delta * 0.5);

    if (T) *T = 1.0 / (1.0 + F_val * sin_half * sin_half);
    if (Fcoeff) *Fcoeff = F_val;
    if (finesse) *finesse = M_PI * sqrt(R) / (1.0 - R);
}

/* ============================================================
 * fabry_perot_free_spectral_range - Free spectral range
 *
 * @math FSR = lambda^2 / (2 n d cos theta_t)
 *
 * In frequency: FSR_nu = c / (2 n d cos theta_t)
 *
 * The wavelength/frequency separation between consecutive transmission
 * maxima (adjacent orders).
 *
 * @complexity O(1)
 * ============================================================ */
double fabry_perot_free_spectral_range(double d, double n, double theta_t)
{
    if (n <= 0.0 || d <= 0.0) return INFINITY;
    return WO_C / (2.0 * n * d * cos(theta_t));
}

/* ============================================================
 * fabry_perot_finesse - Reflecting finesse
 *
 * @math F* = pi sqrt(R) / (1-R)
 *
 * Ratio of FSR to the full width at half maximum (FWHM):
 *   F* = FSR / FWHM
 *
 * Higher R => higher finesse => narrower transmission peaks.
 * R=0.9 => F* ~ 30, R=0.99 => F* ~ 312
 *
 * @complexity O(1)
 * ============================================================ */
double fabry_perot_finesse(double R)
{
    if (R <= 0.0 || R >= 1.0) return 0.0;
    return M_PI * sqrt(R) / (1.0 - R);
}

/* ============================================================
 * fabry_perot_resolving_power - Chromatic resolving power
 *
 * @math RP = lambda / Delta lambda_min = m pi sqrt(R) / (1-R)
 *          = m * F*
 *
 * where m is the interference order (m = 2 n d cos theta_t / lambda)
 *
 * @complexity O(1)
 * ============================================================ */
double fabry_perot_resolving_power(double R, double d, double n, double lambda)
{
    if (lambda <= 0.0 || n <= 0.0) return 0.0;
    double m = 2.0 * n * d / lambda;  /* order at normal incidence */
    double finesse_val = M_PI * sqrt(R) / (1.0 - R);
    return m * finesse_val;
}

/* ============================================================
 * mach_zehnder_output - Output intensities of Mach-Zehnder interferometer
 *
 * The Mach-Zehnder interferometer splits light into two paths,
 * introduces a phase shift phi_s in one arm, then recombines.
 *
 * For 50:50 beamsplitters, the two output ports have complementary
 * interference:
 *   I_out1 = I_in cos^2(phi_s/2)
 *   I_out2 = I_in sin^2(phi_s/2)
 *
 * Energy is conserved: I_out1 + I_out2 = I_in
 *
 * Applications: quantum optics (single-photon interference),
 *   optical switching, holography, flow visualization.
 *
 * Reference: Zehnder (1891), Mach (1892), Hecht sec9.5
 *
 * @complexity O(1)
 * ============================================================ */
void mach_zehnder_output(double phi_s, double *I_out1, double *I_out2)
{
    double cos_half = cos(phi_s * 0.5);
    double sin_half = sin(phi_s * 0.5);
    if (I_out1) *I_out1 = cos_half * cos_half;  /* Normalized to I_in=1 */
    if (I_out2) *I_out2 = sin_half * sin_half;
}
