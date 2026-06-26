/**
 * fresnel.c - Fresnel equations and thin-film optics
 *
 * L1 Definitions: Fresnel reflection/transmission coefficients (r_s, r_p,
 *   t_s, t_p), reflectance R, transmittance T, Brewster's angle,
 *   critical angle, total internal reflection, characteristic matrix
 * L2 Core Concepts: Boundary conditions at dielectric interfaces,
 *   polarization-dependent reflection/transmission, evanescent waves,
 *   thin-film interference, anti-reflection coatings
 * L4 Fundamental Laws: Fresnel equations (derived from Maxwell's equations
 *   with continuity of tangential E and H at interfaces)
 *
 * Reference:
 *   Fresnel (1823) - Memoire sur la loi des modifications que la
 *     reflexion imprime a la lumiere polarisee
 *   Hecht "Optics" 5th ed., Ch.4 - Propagation of Light
 *   Born & Wolf "Principles of Optics" 7th ed., sec1.5
 *   Macleod "Thin-Film Optical Filters" 4th ed., Ch.2
 *   Jackson "Classical Electrodynamics" 3rd ed., sec7.3
 */

#include "wave_optics.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================
 * snell_law - Snell's law of refraction
 *
 * @math n1 sin(theta_i) = n2 sin(theta_t)
 *
 * Returns the transmission angle theta_t in radians.
 * Returns NAN if |(n1/n2) sin(theta_i)| > 1 (total internal reflection).
 *
 * Reference: Snell (1621), Descartes (1637), Hecht sec4.3
 *
 * @complexity O(1)
 * ============================================================ */
double snell_law(double n1, double n2, double theta_i)
{
    if (n1 <= 0.0 || n2 <= 0.0) return NAN;
    double sin_t = n1 * sin(theta_i) / n2;
    if (fabs(sin_t) > 1.0) return NAN;  /* TIR */
    return asin(sin_t);
}

/* ============================================================
 * critical_angle - Critical angle for total internal reflection
 *
 * @math theta_c = arcsin(n2 / n1),  valid when n1 > n2
 *
 * For theta_i > theta_c, the transmitted wave becomes evanescent
 * with exponential decay in medium 2 (frustrated TIR possible).
 *
 * Returns NAN if n1 <= n2 (no TIR possible).
 *
 * @complexity O(1)
 * ============================================================ */
double critical_angle(double n1, double n2)
{
    if (n1 <= 0.0 || n2 <= 0.0) return NAN;
    if (n2 >= n1) return NAN;  /* TIR only when going from higher to lower n */
    return asin(n2 / n1);
}

/* ============================================================
 * fresnel_rs - Fresnel reflection coefficient for s-polarization (TE)
 *
 * @math r_s = (n1 cos(theta_i) - n2 cos(theta_t))
 *           / (n1 cos(theta_i) + n2 cos(theta_t))
 *
 * E-field perpendicular to plane of incidence (senkrecht = German for
 * perpendicular, hence "s").
 *
 * For normal incidence: r_s = (n1 - n2) / (n1 + n2)
 * For n1 < n2: r_s < 0 (phase shift of pi on reflection)
 * For n2 > n1: at theta_i -> 90 deg: r_s -> -1
 *
 * @complexity O(1)
 * ============================================================ */
double complex fresnel_rs(double n1, double n2, double theta_i)
{
    if (n1 <= 0.0 || n2 <= 0.0) return 0.0;

    double theta_t = snell_law(n1, n2, theta_i);
    if (isnan(theta_t)) {
        /* Total internal reflection: |r_s| = 1, phase shift given by TIR */
        return 1.0 + 0.0 * I;  /* |r_s|=1 for TIR (will compute phase separately) */
    }

    double n1_ct = n1 * cos(theta_i);
    double n2_ct = n2 * cos(theta_t);
    return (n1_ct - n2_ct) / (n1_ct + n2_ct);
}

/* ============================================================
 * fresnel_rp - Fresnel reflection coefficient for p-polarization (TM)
 *
 * @math r_p = (n2 cos(theta_i) - n1 cos(theta_t))
 *           / (n2 cos(theta_i) + n1 cos(theta_t))
 *
 * E-field parallel to plane of incidence (parallel = "p").
 *
 * Key feature: r_p = 0 at Brewster's angle theta_B = arctan(n2/n1).
 * This is because the reflected dipole radiation has zero amplitude
 * along the dipole axis.
 *
 * For normal incidence: r_p = (n2 - n1) / (n2 + n1) = -r_s
 * (sign convention: some texts define r_p differently; we follow
 *  the standard convention where r_p = -r_s at normal incidence.)
 *
 * @complexity O(1)
 * ============================================================ */
double complex fresnel_rp(double n1, double n2, double theta_i)
{
    if (n1 <= 0.0 || n2 <= 0.0) return 0.0;

    double theta_t = snell_law(n1, n2, theta_i);
    if (isnan(theta_t)) {
        return 1.0 + 0.0 * I;
    }

    double n2_cti = n2 * cos(theta_i);
    double n1_ctt = n1 * cos(theta_t);
    return (n2_cti - n1_ctt) / (n2_cti + n1_ctt);
}

/* ============================================================
 * fresnel_ts - Fresnel transmission coefficient for s-polarization
 *
 * @math t_s = 2 n1 cos(theta_i) / (n1 cos(theta_i) + n2 cos(theta_t))
 *
 * For normal incidence: t_s = 2 n1 / (n1 + n2)
 *
 * Note: t_s can be > 1 (this does NOT violate energy conservation;
 * the intensity transmittance T_s includes the factor n2/n1 to
 * account for the change in wave impedance).
 *
 * @complexity O(1)
 * ============================================================ */
double complex fresnel_ts(double n1, double n2, double theta_i)
{
    if (n1 <= 0.0 || n2 <= 0.0) return 0.0;

    double theta_t = snell_law(n1, n2, theta_i);
    if (isnan(theta_t)) return 0.0;  /* TIR: no transmission */

    double n1_ct = n1 * cos(theta_i);
    double n2_ct = n2 * cos(theta_t);
    return 2.0 * n1_ct / (n1_ct + n2_ct);
}

/* ============================================================
 * fresnel_tp - Fresnel transmission coefficient for p-polarization
 *
 * @math t_p = 2 n1 cos(theta_i) / (n2 cos(theta_i) + n1 cos(theta_t))
 *
 * @complexity O(1)
 * ============================================================ */
double complex fresnel_tp(double n1, double n2, double theta_i)
{
    if (n1 <= 0.0 || n2 <= 0.0) return 0.0;

    double theta_t = snell_law(n1, n2, theta_i);
    if (isnan(theta_t)) return 0.0;

    double n2_cti = n2 * cos(theta_i);
    double n1_ctt = n1 * cos(theta_t);
    return 2.0 * n1 * cos(theta_i) / (n2_cti + n1_ctt);
}

/* ============================================================
 * fresnel_reflectance - Power reflectance (intensity ratio)
 *
 * For s-polarization (TE):
 * @math R_s = |r_s|^2
 *
 * For p-polarization (TM):
 * @math R_p = |r_p|^2
 *
 * At normal incidence (theta_i = 0):
 * @math R = [(n2 - n1) / (n2 + n1)]^2
 *
 * Energy conservation: R + T = 1 (for lossless, non-absorbing media)
 *
 * @complexity O(1)
 * ============================================================ */
double fresnel_reflectance(double n1, double n2, double theta_i, int is_p_pol)
{
    double complex r;
    if (is_p_pol) {
        r = fresnel_rp(n1, n2, theta_i);
    } else {
        r = fresnel_rs(n1, n2, theta_i);
    }
    return creal(r) * creal(r) + cimag(r) * cimag(r);
}

/* ============================================================
 * fresnel_transmittance - Power transmittance (intensity ratio)
 *
 * For s-polarization:
 * @math T_s = (n2 cos(theta_t) / n1 cos(theta_i)) |t_s|^2
 *
 * The factor n2 cos(theta_t) / n1 cos(theta_i) accounts for the
 * different cross-sectional areas and wave impedances.
 *
 * R + T = 1 (energy conservation for lossless media)
 *
 * @complexity O(1)
 * ============================================================ */
double fresnel_transmittance(double n1, double n2, double theta_i, int is_p_pol)
{
    double theta_t = snell_law(n1, n2, theta_i);
    if (isnan(theta_t)) return 0.0;  /* TIR */

    double complex t;
    if (is_p_pol) {
        t = fresnel_tp(n1, n2, theta_i);
    } else {
        t = fresnel_ts(n1, n2, theta_i);
    }

    double t_abs_sq = creal(t) * creal(t) + cimag(t) * cimag(t);
    double factor = (n2 * cos(theta_t)) / (n1 * cos(theta_i));
    return factor * t_abs_sq;
}

/* ============================================================
 * fresnel_TIR_phase_shifts - Phase shifts upon total internal reflection
 *
 * For theta_i > theta_c, the reflected wave undergoes a phase shift
 * (no energy loss, but a relative phase between s and p components).
 *
 * s-polarization:
 *   tan(delta_s / 2) = sqrt[sin^2(theta_i) - n^2] / cos(theta_i)
 *
 * p-polarization:
 *   tan(delta_p / 2) = sqrt[sin^2(theta_i) - n^2] / (n^2 cos(theta_i))
 *
 * where n = n2/n1 < 1.
 *
 * The differential phase shift delta = delta_p - delta_s is used in
 * Fresnel rhombs (quarter-wave retarders by TIR).
 *
 * Reference: Hecht sec4.7, Born & Wolf sec1.5.4
 *
 * @complexity O(1)
 * ============================================================ */
void fresnel_TIR_phase_shifts(double n1, double n2, double theta_i,
                               double *delta_s, double *delta_p)
{
    if (!delta_s && !delta_p) return;

    double n = n2 / n1;
    if (n >= 1.0 || theta_i <= asin(n)) {
        /* Not in TIR regime */
        if (delta_s) *delta_s = 0.0;
        if (delta_p) *delta_p = 0.0;
        return;
    }

    double sin_i = sin(theta_i);
    double cos_i = cos(theta_i);
    double radicand = sin_i * sin_i - n * n;
    double sqrt_rad = sqrt(radicand);

    if (delta_s) *delta_s = 2.0 * atan(sqrt_rad / cos_i);
    if (delta_p) *delta_p = 2.0 * atan(sqrt_rad / (n * n * cos_i));
}

/* ============================================================
 * characteristic_matrix_1layer - Characteristic matrix for a thin film
 *
 * For a single layer with refractive index n, physical thickness d,
 * and propagation angle theta:
 *
 * @math M = [ cos(delta)      i sin(delta) / p  ]
 *           [ i p sin(delta)  cos(delta)         ]
 *
 * where delta = 2 pi n d cos(theta) / lambda
 *
 * p_s = n cos(theta)    for s-polarization (admittance)
 * p_p = cos(theta) / n  for p-polarization
 *
 * The characteristic matrix relates the tangential components of
 * E and H at the two boundaries of the film.
 *
 * Reference: Macleod sec2.2, Born & Wolf sec1.6
 *
 * @complexity O(1)
 * ============================================================ */
void characteristic_matrix_1layer(const WO_ThinFilm *film, double lambda,
                                   double complex m[2][2])
{
    if (!film || !m) return;

    double n   = film->n;
    double d   = film->d;
    double theta = film->theta;

    double delta = 2.0 * M_PI * n * d * cos(theta) / lambda;
    double p = n * cos(theta);  /* s-polarization admittance */

    double cos_d = cos(delta);
    double sin_d = sin(delta);

    m[0][0] = cos_d + 0.0 * I;
    m[0][1] = I * sin_d / p;
    m[1][0] = I * p * sin_d;
    m[1][1] = cos_d + 0.0 * I;
}

/* ============================================================
 * characteristic_matrix_multilayer - Matrix for multilayer stack
 *
 * M_total = product_{j=1}^{N} M_j
 *
 * The total characteristic matrix is the product of individual layer
 * matrices in order from incident medium to substrate.
 *
 * @complexity O(N)
 * ============================================================ */
void characteristic_matrix_multilayer(const WO_LayerStack *stack,
                                       double complex m[2][2])
{
    /* Initialize as identity matrix */
    m[0][0] = 1.0 + 0.0 * I;
    m[0][1] = 0.0 + 0.0 * I;
    m[1][0] = 0.0 + 0.0 * I;
    m[1][1] = 1.0 + 0.0 * I;

    if (!stack || !stack->layers || stack->N <= 0) return;

    for (int j = 0; j < stack->N; j++) {
        double complex Mj[2][2];
        characteristic_matrix_1layer(&stack->layers[j], stack->lambda0, Mj);

        /* Multiply: m = m * Mj */
        double complex tmp[2][2];
        for (int r = 0; r < 2; r++)
            for (int c = 0; c < 2; c++)
                tmp[r][c] = m[r][0] * Mj[0][c] + m[r][1] * Mj[1][c];
        memcpy(m, tmp, sizeof(tmp));
    }
}

/* ============================================================
 * multilayer_reflectance_transmittance - R and T for a multilayer stack
 *
 * Using the characteristic matrix method:
 *
 * @math r = (p_inc m_11 + p_inc p_sub m_12 - m_21 - p_sub m_22)
 *         / (p_inc m_11 + p_inc p_sub m_12 + m_21 + p_sub m_22)
 *
 * @math R = |r|^2
 * @math T = (p_sub / p_inc) |t|^2
 *
 * Reference: Macleod sec2.3
 *
 * @complexity O(N) via characteristic_matrix_multilayer
 * ============================================================ */
void multilayer_reflectance_transmittance(const WO_LayerStack *stack,
                                           double *R, double *T)
{
    if (!R && !T) return;
    if (R) *R = 0.0;
    if (T) *T = 0.0;

    if (!stack || !stack->layers || stack->N <= 0) {
        /* No layers: use bare substrate Fresnel */
        if (R) {
            double complex r = fresnel_rs(stack->n_inc, stack->n_sub,
                                           stack->theta0);
            *R = creal(r)*creal(r) + cimag(r)*cimag(r);
        }
        if (T) *T = 1.0 - (R ? *R : 0.0);
        return;
    }

    double complex M[2][2];
    characteristic_matrix_multilayer(stack, M);

    double n_inc = stack->n_inc;
    double n_sub = stack->n_sub;
    double theta_inc = stack->theta0;
    double theta_sub = snell_law(n_inc, n_sub, theta_inc);
    if (isnan(theta_sub)) {
        if (R) *R = 1.0;
        if (T) *T = 0.0;
        return;
    }

    double p_inc = n_inc * cos(theta_inc);
    double p_sub = n_sub * cos(theta_sub);

    double complex denom = p_inc * M[0][0] + p_inc * p_sub * M[0][1]
                         + M[1][0] + p_sub * M[1][1];
    double complex numer = p_inc * M[0][0] + p_inc * p_sub * M[0][1]
                         - M[1][0] - p_sub * M[1][1];

    double complex r = numer / denom;
    double ref = creal(r)*creal(r) + cimag(r)*cimag(r);

    if (R) *R = ref;
    if (T) *T = 1.0 - ref;  /* Simplified for lossless case */
}
