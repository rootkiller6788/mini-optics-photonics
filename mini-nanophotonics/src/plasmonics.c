/* plasmonics.c -- Surface Plasmon Polaritons & Localized Plasmons
 *
 * Implements:
 *   L2: SPP dispersion, propagation length, penetration depths
 *   L2: LSPR conditions (Frohlich, ellipsoids)
 *   L3: Clausius-Mossotti polarizability, depolarization factors
 *   L3: MIM/IMI waveguide SPP modes
 *   L8: Fano resonance, plasmon ruler
 *
 * References:
 *   Maier, "Plasmonics" (2007), Ch.2, Ch.5
 *   Novotny & Hecht, "Principles of Nano-Optics" (2012), Ch.12
 *   Kreibig & Vollmer, "Optical Properties of Metal Clusters" (1995)
 */

#include "nanophotonics.h"
#include <stdlib.h>
#include <math.h>
#include <stdio.h>

/* ================================================================
 * L2 SURFACE PLASMON POLARITONS
 * ================================================================ */

/* L2 SPP dispersion relation at a single metal-dielectric interface.
 *
 * Theorem (Ritchie 1957): The SPP wavevector for a planar interface is
 *   k_spp = k0 * sqrt(eps_m * eps_d / (eps_m + eps_d))
 * where k0 = omega/c0 is the free-space wavenumber.
 *
 * Condition for existence: Re(eps_m) < -eps_d (metal at optical freqs).
 * The SPP is a TM-polarized evanescent wave bound to the interface.
 *
 * Returns np_spp with dispersion data or zero-filled if condition not met.
 */
np_spp np_spp_dispersion(double omega, npx eps_metal, double eps_diel) {
    np_spp result = {0};
    result.omega = omega;
    double k0 = np_omega_to_k0(omega);
    if (k0 <= 0.0) return result;

    npx denom = eps_metal + eps_diel;
    double adenom = cabs(denom);
    if (adenom < 1e-60) return result;

    npx k_spp_complex = k0 * csqrt(eps_metal * eps_diel / denom);
    result.k_spp = creal(k_spp_complex);
    result.lambda_spp = NP_TWOPI / result.k_spp;
    /* Propagation length: L = 1/(2*Im(k_spp)) */
    double kim = cimag(k_spp_complex);
    if (kim > 1e-100) result.L_prop = 1.0 / (2.0 * kim);
    else result.L_prop = 1e100;

    return result;
}

/* L2 SPP propagation length in meters. The 1/e decay length of intensity. */
double np_spp_propagation_length(np_spp spp) {
    return spp.L_prop;
}

/* L2 SPP wavelength: lambda_spp = 2*pi/Re(k_spp). Shorter than vacuum lambda. */
double np_spp_wavelength(np_spp spp) {
    if (spp.k_spp <= 0.0) return 1e100;
    return NP_TWOPI / spp.k_spp;
}

/* L2 Penetration depth into metal (field amplitude 1/e decay).
 * delta_m = 1/Im(k_{z,m}) where k_{z,m} = sqrt(k_spp^2 - eps_m*k0^2)
 */
double np_spp_penetration_metal(np_spp spp, double omega, npx eps_metal) {
    double k0 = np_omega_to_k0(omega);
    npx kz_sq = spp.k_spp * spp.k_spp - eps_metal * k0 * k0;
    npx kz = csqrt(kz_sq);
    double kim = cimag(kz);
    if (kim < 1e-100) return 1e100;
    return 1.0 / kim;
}

/* L2 Penetration depth into dielectric. */
double np_spp_penetration_diel(np_spp spp, double omega, double eps_diel) {
    double k0 = np_omega_to_k0(omega);
    double kz_sq = spp.k_spp * spp.k_spp - eps_diel * k0 * k0;
    if (kz_sq < 0.0) return 1e100; /* should not happen for bound SPP */
    return 1.0 / sqrt(kz_sq);
}

/* ================================================================
 * L2 LOCALIZED SURFACE PLASMON RESONANCE (LSPR)
 * ================================================================ */

/* L2 LSPR condition for a small metallic sphere in dielectric host.
 *
 * Theorem (Frohlich 1909): The quasi-static resonance occurs when
 *   Re(eps_m(omega)) = -2 * eps_d
 * For Drude metal: omega_lspr = omega_p / sqrt(1 + 2*eps_d)
 *
 * This returns the required Re(eps_m) value. To find the resonance
 * frequency, solve Drude eps(omega) = -2*eps_d for omega.
 */
double np_lspr_condition_sphere(double eps_diel) {
    return -2.0 * eps_diel;
}

/* L2 LSPR condition for ellipsoid with depolarization factor L_d.
 *   Re(eps_m) = -(1-L_d)/L_d * eps_d
 * Sphere: L_d = 1/3 -> condition: Re(eps_m) = -2*eps_d (consistent).
 * Prolate along z (a > b): L_z < 1/3 -> red-shifted LSPR.
 * Oblate (a = b > c): L_c > 1/3 -> blue-shifted LSPR.
 */
double np_lspr_condition_ellipsoid(double eps_diel, double L_d) {
    if (L_d <= 0.0 || L_d >= 1.0) return 0.0;
    return -(1.0 - L_d) / L_d * eps_diel;
}

/* L2 Clausius-Mossotti polarizability of a small metal sphere.
 *
 * alpha(omega) = 4*pi*eps0*a^3 * (eps_m - eps_d) / (eps_m + 2*eps_d)
 * This is the quasi-static polarizability (valid for a << lambda).
 * The pole at eps_m = -2*eps_d gives the LSPR.
 * Radiation damping correction (a^3 term) is omitted here (see Meier 1983).
 */
npx np_clausius_mossotti(double omega, npx eps_metal, double eps_diel,
                          double radius) {
    if (radius <= 0.0) return 0.0;
    npx num = eps_metal - eps_diel;
    npx denom = eps_metal + 2.0 * eps_diel;
    if (cabs(denom) < 1e-60) return 1e10 * I;
    double factor = 4.0 * NP_PI * NP_EPS0 * radius * radius * radius;
    return factor * num / denom;
}

/* ================================================================
 * L3 DEPOLARIZATION FACTORS
 * ================================================================ */

/* L3 Depolarization factor for prolate spheroid (a > b = c).
 * The eccentricity e = sqrt(1 - b^2/a^2).
 * L_a = (1-e^2)/e^2 * (-1 + (1/(2e))*ln((1+e)/(1-e)))
 * L_b = L_c = (1 - L_a)/2.
 *
 * Returns L_along_long_axis (L_a for the major axis).
 */
double np_depol_factor_prolate(double a, double b) {
    if (a <= b || a <= 0.0 || b <= 0.0) return 1.0/3.0; /* degenerate to sphere */
    double e2 = 1.0 - (b * b) / (a * a);
    double e = sqrt(e2);
    if (e < 1e-10) return 1.0/3.0;
    double term = 0.5 * log((1.0 + e) / (1.0 - e)) / e;
    return (1.0 - e2) / e2 * (term - 1.0);
}

/* L3 Depolarization factor for oblate spheroid (a = b > c).
 * Eccentricity e = sqrt(a^2/c^2 - 1). Let aspect = c/a < 1.
 * L_c = (1+e^2)/e^2 * (1 - atan(e)/e)
 * L_a = L_b = (1 - L_c)/2.
 *
 * Returns L_along_short_axis (L_c perpendicular to the disk).
 */
double np_depol_factor_oblate(double a, double c) {
    if (c >= a || a <= 0.0 || c <= 0.0) return 1.0/3.0;
    double e2 = (a * a) / (c * c) - 1.0;
    double e = sqrt(e2);
    if (e < 1e-10) return 1.0/3.0;
    double term = atan(e) / e;
    return (1.0 + e2) / e2 * (1.0 - term);
}

/* ================================================================
 * L3 WAVEGUIDE SPP MODES
 * ================================================================ */

/* L3 MIM (Metal-Insulator-Metal) symmetric SPP mode.
 * Two metal surfaces couple to form a gap plasmon.
 * Effective index is higher than single-interface SPP.
 * Approximate solution for thin gaps:
 *   n_eff = sqrt(eps_d) * sqrt(1 + 2*d/(eps_d*k0*gap))
 * where d = |eps_m|/(eps_m^2)^{1/2} (field decay length in metal).
 * Returns effective refractive index.
 */
double np_mim_spp_symmetric(double omega, double eps_diel,
                             npx eps_metal, double gap) {
    if (gap <= 0.0) return sqrt(eps_diel);
    double k0 = np_omega_to_k0(omega);
    /* Single interface SPP k-vector */
    npx eps_ratio = eps_metal * eps_diel / (eps_metal + eps_diel);
    double k_spp_single = k0 * creal(csqrt(eps_ratio));
    if (k_spp_single <= 0.0) return sqrt(eps_diel);
    /* Coupling strength between two interfaces: exp(-kappa_d * gap) */
    double kappa_d = sqrt(k_spp_single * k_spp_single - eps_diel * k0 * k0);
    if (kappa_d <= 0.0) kappa_d = 1e-10;
    double coupling = exp(-kappa_d * gap);
    /* Symmetric mode effective index (approximately) */
    double n_eff = k_spp_single / k0 * sqrt(1.0 + coupling);
    return n_eff;
}

/* L3 IMI (Insulator-Metal-Insulator) antisymmetric SPP mode.
 * Long-range SPP (LRSPP) for thin metal films.
 * Returns effective refractive index.
 */
double np_imim_spp_antisymmetric(double omega, double eps_diel,
                                  npx eps_metal, double gap) {
    if (gap <= 0.0) return sqrt(eps_diel);
    double k0 = np_omega_to_k0(omega);
    npx eps_ratio = eps_metal * eps_diel / (eps_metal + eps_diel);
    double k_spp_single = k0 * creal(csqrt(eps_ratio));
    if (k_spp_single <= 0.0) return sqrt(eps_diel);
    double kappa_d = sqrt(k_spp_single * k_spp_single - eps_diel * k0 * k0);
    if (kappa_d <= 0.0) kappa_d = 1e-10;
    double coupling = exp(-kappa_d * gap);
    /* Antisymmetric mode (LRSPP): weaker confinement, lower loss */
    double n_eff = k_spp_single / k0 * sqrt(1.0 - coupling);
    if (n_eff < sqrt(eps_diel)) n_eff = sqrt(eps_diel);
    return n_eff;
}

/* ================================================================
 * L3 NANOANTENNA PLASMONIC RESONANCE
 * ================================================================ */

/* L3 Quasi-static resonance frequency for a nanorod (prolate spheroid).
 * Using the modified depolarization factor approach.
 * Returns the real part of eps_metal at resonance.
 */
double np_nanorod_resonance(double L, double D, npx eps_metal,
                             double eps_diel, double omega) {
    double a = L / 2.0;  /* semi-major axis */
    double b = D / 2.0;  /* semi-minor axis */
    if (a <= b) return np_lspr_condition_sphere(eps_diel);
    double L_d = np_depol_factor_prolate(a, b);
    return np_lspr_condition_ellipsoid(eps_diel, L_d);
}

/* ================================================================
 * L8 ADVANCED: FANO RESONANCE & PLASMON RULER
 * ================================================================ */

/* L8 Fano resonance lineshape.
 *
 * Theorem (Fano 1961): Interference of discrete state with continuum.
 *   sigma(omega) = sigma_0 * (q + eps)^2 / (1 + eps^2)
 * where eps = (omega - omega_res) / (Gamma/2) is reduced energy,
 * q is the Fano asymmetry parameter.
 *
 * q -> infinity: symmetric Lorentzian.
 * q = 1: characteristic asymmetric Fano lineshape.
 * q = 0: antiresonance (window resonance).
 */
double np_fano_asymmetry(double omega, double omega_res,
                          double Gamma, double q) {
    if (Gamma <= 0.0) return 1.0;
    double eps = (omega - omega_res) / (Gamma * 0.5);
    double denom = 1.0 + eps * eps;
    double num = (q + eps) * (q + eps);
    return num / denom;
}

/* L8 Plasmon ruler equation.
 *
 * Theorem (Jain et al. 2007): For coupled plasmonic nanoparticles,
 * the fractional resonance shift follows a universal scaling:
 *   Delta_lambda / lambda_0 = A * exp(-d / (tau * D))
 * where d = gap distance, D = particle diameter, tau ~ 0.2.
 *
 * Returns Delta_lambda/lambda_0 for given gap d.
 */
double np_plasmon_ruler_shift(double d, double D, double n) {
    if (D <= 0.0) return 0.0;
    double tau = 0.18; /* universal decay constant for Au dimers */
    double A = 1.0;    /* amplitude depends on material, shape */
    return A * exp(-d / (tau * D));
}
