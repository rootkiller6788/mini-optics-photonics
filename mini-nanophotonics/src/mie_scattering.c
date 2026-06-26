/* mie_scattering.c -- Mie Theory for Spherical Particles
 *
 * Implements:
 *   L1: Mie size parameter
 *   L3: Mie scattering coefficients a_n, b_n
 *   L4: Full Mie solution for homogeneous sphere (Bohren & Huffman)
 *   L3: Riccati-Bessel functions, angular functions S1, S2
 *   L3: Cross sections (extinction, scattering, absorption, backscattering)
 *   L3: Phase function, asymmetry parameter
 *   L6: Rayleigh limit (x << 1), core-shell Mie (Aden-Kerker)
 *
 * References:
 *   C. F. Bohren & D. R. Huffman, "Absorption and Scattering of Light
 *     by Small Particles" (Wiley, 1983), Ch.4
 *   H. C. van de Hulst, "Light Scattering by Small Particles" (Dover, 1981)
 *   W. J. Wiscombe, "Improved Mie scattering algorithms", Appl. Opt. 19(9), 1980
 *
 * Numerical considerations: Uses logarithmic derivative method
 * (D_(n)(z) = d/dz ln psi_n(z)) for numerical stability at large n.
 */

#include "nanophotonics.h"
#include <stdlib.h>
#include <math.h>
#include <string.h>

/* ================================================================
 * L1 MIE SIZE PARAMETER
 * ================================================================ */

/* x = 2*pi*n_medium*a/lambda0 -- the fundamental dimensionless parameter
 * controlling the scattering regime:
 *   x << 1: Rayleigh scattering
 *   x ~ 1: Mie scattering (resonant)
 *   x >> 1: Geometric optics limit
 */
double np_mie_size_param(double radius, double lambda, double n_medium) {
    if (lambda <= 0.0) return 0.0;
    return NP_TWOPI * n_medium * radius / lambda;
}

/* ================================================================
 * L3 RICCATI-BESSEL FUNCTIONS
 * ================================================================ */

/* Riccati-Bessel function psi_n(x) = x * j_n(x).
 * Uses recurrence: psi_{n+1} = (2n+1)/x * psi_n - psi_{n-1}
 * with psi_0 = sin(x), psi_{-1} = cos(x).
 */
int np_riccati_bessel_psi(int n, double x, double *psi_n) {
    if (!psi_n || n < 0) return -1;
    if (x <= 0.0) { *psi_n = 0.0; return 0; }
    double psi_nm1 = sin(x);           /* psi_0 */
    if (n == 0) { *psi_n = psi_nm1; return 0; }
    double psi_nm2 = cos(x);           /* psi_{-1} (used only for n=1) */
    double psi_cur = psi_nm1;
    for (int k = 1; k <= n; k++) {
        psi_cur = (2.0 * k - 1.0) / x * psi_nm1 - psi_nm2;
        psi_nm2 = psi_nm1;
        psi_nm1 = psi_cur;
    }
    *psi_n = psi_cur;
    return 0;
}

/* Riccati-Bessel function chi_n(x) = -x * y_n(x).
 * Recurrence identical but with chi_0 = cos(x), chi_{-1} = -sin(x).
 * chi_n diverges as x -> 0 (irregular at origin).
 */
int np_riccati_bessel_chi(int n, double x, double *chi_n) {
    if (!chi_n || n < 0) return -1;
    if (x <= 1e-60) { *chi_n = -1e100; return 0; } /* diverges at x=0 */
    double chi_nm1 = cos(x);           /* chi_0 */
    if (n == 0) { *chi_n = chi_nm1; return 0; }
    double chi_nm2 = -sin(x);          /* chi_{-1} */
    double chi_cur = chi_nm1;
    for (int k = 1; k <= n; k++) {
        chi_cur = (2.0 * k - 1.0) / x * chi_nm1 - chi_nm2;
        chi_nm2 = chi_nm1;
        chi_nm1 = chi_cur;
    }
    *chi_n = chi_cur;
    return 0;
}

/* Riccati-Bessel function xi_n(x) = psi_n(x) + i*chi_n(x).
 * xi_n(x) = x * h_n^(1)(x) where h_n^(1) is spherical Hankel of 1st kind.
 * Used in Mie outgoing wave condition.
 */
int np_riccati_bessel_xi(int n, double x, npx *xi_n) {
    double psi_n, chi_n;
    if (np_riccati_bessel_psi(n, x, &psi_n) != 0) return -1;
    if (np_riccati_bessel_chi(n, x, &chi_n) != 0) return -1;
    *xi_n = psi_n + I * chi_n;
    return 0;
}

/* ================================================================
 * L3 LOGARITHMIC DERIVATIVE D_n(z) = d/dz ln psi_n(z)
 * ================================================================ */

/* Compute D_n(z) using downward recurrence (numerically stable).
 * D_n(z) = psi'_n(z) / psi_n(z).
 * Recurrence: D_{n-1}(z) = n/z - 1/(D_n(z) + n/z)
 * Starting value: D_N(z) = 0 + 0i for sufficiently large N.
 *
 * Internal helper, not in header.
 */
static npx mie_Dn(int n, npx z) {
    /* Downward recurrence from N_max = n + 50 (ensures convergence) */
    int N_max = n + 50;
    npx D = 0.0; /* starting value for large N */
    for (int k = N_max; k >= 1; k--) {
        npx term = (double)k / z;
        D = term - 1.0 / (D + term);
    }
    return D;
}

/* ================================================================
 * L3 MIE SCATTERING COEFFICIENTS a_n, b_n
 * ================================================================ */

/* Mie coefficients for order n.
 *
 * Theorem (Mie 1908, Debye 1909):
 *   a_n = [m*psi_n(mx)*psi'_n(x) - psi_n(x)*psi'_n(mx)] /
 *         [m*psi_n(mx)*xi'_n(x) - xi_n(x)*psi'_n(mx)]
 *   b_n = [psi_n(mx)*psi'_n(x) - m*psi_n(x)*psi'_n(mx)] /
 *         [psi_n(mx)*xi'_n(x) - m*xi_n(x)*psi'_n(mx)]
 *
 * Using logarithmic derivative D_n(z) = psi'_n(z)/psi_n(z):
 *   a_n = [D_n(mx)/m + n/x] * psi_n(x) - psi_{n-1}(x) /
 *         [D_n(mx)/m + n/x] * xi_n(x) - xi_{n-1}(x)
 *
 * m = n_sphere / n_medium (relative refractive index).
 * x = k0 * n_medium * a (size parameter in medium).
 */
int np_mie_coefficients(double x, npx m, int n, npx *a_n, npx *b_n) {
    if (!a_n || !b_n || n < 1) return -1;
    if (x < 1e-60) { *a_n = 0.0; *b_n = 0.0; return 0; }

    npx mx = m * x;

    /* Compute logarithmic derivative for argument mx */
    npx Dn_mx = mie_Dn(n, mx);

    /* Compute Riccati-Bessel psi_n(x), xi_n(x) */
    double psi_n_x, psi_nm1_x;
    np_riccati_bessel_psi(n, x, &psi_n_x);
    np_riccati_bessel_psi(n - 1, x, &psi_nm1_x);

    npx xi_n_x;
    np_riccati_bessel_xi(n, x, &xi_n_x);
    npx xi_nm1_x;
    if (n > 1) {
        np_riccati_bessel_xi(n - 1, x, &xi_nm1_x);
    } else {
        /* xi_0 = sin(x) + i*cos(x) = -i * exp(ix) */
        xi_nm1_x = -I * cexp(I * x);
    }

    /* a_n = (Dn_mx/m + n/x)*psi_n - psi_{n-1}
     *      / (Dn_mx/m + n/x)*xi_n - xi_{n-1} */
    npx factor_a = Dn_mx / m + (double)n / x;
    npx num_a = factor_a * psi_n_x - psi_nm1_x;
    npx den_a = factor_a * xi_n_x - xi_nm1_x;
    if (cabs(den_a) < 1e-60) *a_n = 0.0;
    else *a_n = num_a / den_a;

    /* b_n = (m*Dn_mx + n/x)*psi_n - psi_{n-1}
     *      / (m*Dn_mx + n/x)*xi_n - xi_{n-1} */
    npx factor_b = m * Dn_mx + (double)n / x;
    npx num_b = factor_b * psi_n_x - psi_nm1_x;
    npx den_b = factor_b * xi_n_x - xi_nm1_x;
    if (cabs(den_b) < 1e-60) *b_n = 0.0;
    else *b_n = num_b / den_b;

    return 0;
}

/* ================================================================
 * L4 FULL MIE SOLUTION
 * ================================================================ */

/* Full Mie theory computation for a homogeneous isotropic sphere.
 *
 * Computes a_n, b_n for n = 1..n_max and derived quantities:
 *   Q_ext, Q_sca, Q_abs, Q_back (efficiency factors = cross-section / pi*a^2)
 *
 * n_max selection (Wiscombe criterion):
 *   n_max = floor(x + 4*x^{1/3} + 2) for x < 8
 *   n_max = floor(x + 4.05*x^{1/3} + 1) for 8 <= x < 4200
 *   n_max = floor(x + 4*x^{1/3} + 2) for x >= 4200
 */
np_mie_result *np_mie_full(double lambda, double radius,
                            npx m_sphere, npx m_medium, int n_max) {
    if (lambda <= 0.0 || radius <= 0.0) return NULL;

    /* Compute size parameter in medium */
    double n_med = creal(csqrt(m_medium));
    double x = NP_TWOPI * n_med * radius / lambda;
    npx m = m_sphere / m_medium;

    /* Auto-determine n_max if not specified */
    if (n_max <= 0) {
        if (x < 8.0)
            n_max = (int)(x + 4.0 * pow(x, 1.0/3.0) + 2.0);
        else if (x < 4200.0)
            n_max = (int)(x + 4.05 * pow(x, 1.0/3.0) + 1.0);
        else
            n_max = (int)(x + 4.0 * pow(x, 1.0/3.0) + 2.0);
    }
    if (n_max < 1) n_max = 1;

    np_mie_result *result = malloc(sizeof(np_mie_result));
    if (!result) return NULL;
    memset(result, 0, sizeof(np_mie_result));
    result->x = x;
    result->m = m;
    result->n_terms = n_max;
    result->a_n = malloc(n_max * sizeof(npx));
    result->b_n = malloc(n_max * sizeof(npx));
    if (!result->a_n || !result->b_n) {
        np_mie_result_free(result);
        return NULL;
    }

    /* Compute coefficients */
    double Q_ext_sum = 0.0, Q_sca_sum = 0.0;
    npx Q_back_sum = 0.0;

    for (int n = 1; n <= n_max; n++) {
        npx a_n, b_n;
        if (np_mie_coefficients(x, m, n, &a_n, &b_n) != 0) {
            a_n = 0.0; b_n = 0.0;
        }
        result->a_n[n-1] = a_n;
        result->b_n[n-1] = b_n;

        /* Q_ext = (2/x^2) * sum (2n+1) * Re(a_n + b_n) */
        double coef = (2.0 * n + 1.0);
        Q_ext_sum += coef * (creal(a_n) + creal(b_n));

        /* Q_sca = (2/x^2) * sum (2n+1) * (|a_n|^2 + |b_n|^2) */
        double a2 = cabs(a_n); a2 *= a2;
        double b2 = cabs(b_n); b2 *= b2;
        Q_sca_sum += coef * (a2 + b2);

        /* Q_back = (1/x^2) * |sum (2n+1)*(-1)^n*(a_n - b_n)|^2 */
        double sign = (n % 2 == 0) ? 1.0 : -1.0;
        Q_back_sum += coef * sign * (a_n - b_n);
    }

    double x2 = x * x;
    if (x2 > 1e-100) {
        result->Q_ext = 2.0 * Q_ext_sum / x2;
        result->Q_sca = 2.0 * Q_sca_sum / x2;
        result->Q_back = cabs(Q_back_sum) * cabs(Q_back_sum) / x2;
    }
    result->Q_abs = result->Q_ext - result->Q_sca;
    if (result->Q_abs < 0.0) result->Q_abs = 0.0; /* numerical fix */

    return result;
}

void np_mie_result_free(np_mie_result *r) {
    if (r) {
        free(r->a_n);
        free(r->b_n);
        free(r);
    }
}

/* ================================================================
 * L6 RAYLEIGH LIMIT
 * ================================================================ */

/* Rayleigh scattering efficiency (x << 1, |m|x << 1).
 * Q_sca = (8/3) * x^4 * |(m^2 - 1)/(m^2 + 2)|^2
 * Valid for small, non-absorbing particles.
 * Reference: Bohren & Huffman, Eq.(5.9).
 */
double np_rayleigh_Q_sca(double x, npx m) {
    npx ratio = (m * m - 1.0) / (m * m + 2.0);
    double abs_ratio = cabs(ratio);
    return (8.0 / 3.0) * pow(x, 4.0) * abs_ratio * abs_ratio;
}

/* Rayleigh absorption efficiency.
 * Q_abs = 4 * x * Im((m^2 - 1)/(m^2 + 2))
 * Dominates over scattering for very small particles.
 * Reference: Bohren & Huffman, Eq.(5.11).
 */
double np_rayleigh_Q_abs(double x, npx m) {
    npx ratio = (m * m - 1.0) / (m * m + 2.0);
    return 4.0 * x * cimag(ratio);
}

/* ================================================================
 * L3 ANGULAR FUNCTIONS
 * ================================================================ */

/* Angular scattering amplitudes S1(theta), S2(theta).
 * S1 = sum_n (2n+1)/(n(n+1)) * (a_n*pi_n + b_n*tau_n)
 * S2 = sum_n (2n+1)/(n(n+1)) * (a_n*tau_n + b_n*pi_n)
 * where pi_n, tau_n are angular functions.
 *
 * The differential scattering cross section:
 *   dC_sca/dOmega = (lambda^2/(8*pi^2)) * (|S1|^2 + |S2|^2)
 * For unpolarized incident light.
 */
void np_mie_S12(double theta, double x, int n_max,
                const npx *a_n, const npx *b_n,
                npx *S1, npx *S2) {
    *S1 = 0.0; *S2 = 0.0;
    double cost = cos(theta);

    /* Angular recurrence: pi_n, tau_n */
    double pi_nm1 = 0.0;  /* pi_0 = 0 */
    double pi_n   = 1.0;  /* pi_1 = 1 */

    for (int n = 1; n <= n_max; n++) {
        double coef = (2.0 * n + 1.0) / (double)(n * (n + 1));

        /* tau_n = n*cost*pi_n - (n+1)*pi_{n-1} */
        double tau_n = n * cost * pi_n - (n + 1.0) * pi_nm1;

        npx an = (n <= n_max) ? a_n[n-1] : 0.0;
        npx bn = (n <= n_max) ? b_n[n-1] : 0.0;

        *S1 += coef * (an * pi_n + bn * tau_n);
        *S2 += coef * (an * tau_n + bn * pi_n);

        /* Recurrence for pi_{n+1} */
        double pi_np1 = ((2.0 * n + 1.0) * cost * pi_n - (n + 1.0) * pi_nm1) / (double)n;
        pi_nm1 = pi_n;
        pi_n = pi_np1;
    }
}

/* L3 Normalized scattering phase function p(theta).
 * p(theta) = (|S1|^2 + |S2|^2) / (2*pi*x^2*Q_sca)
 * Integral of p(theta) over 4*pi steradians = 1.
 */
double np_mie_phase_function(double theta, npx S1, npx S2,
                              double x, double Q_sca) {
    double s1_2 = cabs(S1); s1_2 *= s1_2;
    double s2_2 = cabs(S2); s2_2 *= s2_2;
    double denom = 2.0 * NP_PI * x * x * Q_sca;
    if (denom < 1e-60) return 1.0;
    return (s1_2 + s2_2) / denom;
}

/* L3 Asymmetry parameter g = <cos(theta)>.
 * g = (4/(x^2*Q_sca)) * sum_n [n(n+2)/(n+1)*Re(a_n*a_{n+1}^*+b_n*b_{n+1}^*)
 *                                + (2n+1)/(n(n+1))*Re(a_n*b_n^*)]
 * g > 0: forward scattering dominant
 * g < 0: backward scattering dominant
 */
double np_mie_asymmetry(double x, int n_max,
                         const npx *a_n, const npx *b_n) {
    double sum = 0.0;
    for (int n = 1; n < n_max; n++) {
        double t1 = (double)(n * (n + 2)) / (double)(n + 1);
        sum += t1 * (creal(a_n[n-1] * conj(a_n[n]) + b_n[n-1] * conj(b_n[n])));
    }
    for (int n = 1; n <= n_max; n++) {
        double t2 = (2.0 * n + 1.0) / (double)(n * (n + 1));
        sum += t2 * creal(a_n[n-1] * conj(b_n[n-1]));
    }
    /* Need Q_sca for normalization - approximate from coefficients */
    double Q_sca_sum = 0.0;
    for (int n = 1; n <= n_max; n++) {
        double coef = 2.0 * n + 1.0;
        double a2 = cabs(a_n[n-1]); a2 *= a2;
        double b2 = cabs(b_n[n-1]); b2 *= b2;
        Q_sca_sum += coef * (a2 + b2);
    }
    double Q_sca = 2.0 * Q_sca_sum / (x * x);
    if (Q_sca < 1e-60) return 0.0;
    return 4.0 * sum / (x * x * Q_sca);
}

/* L3 Backscattering efficiency Q_back.
 * Q_back = (1/x^2) * |sum_n (2n+1)*(-1)^n*(a_n - b_n)|^2
 */
double np_mie_Q_back(double x, int n_max,
                      const npx *a_n, const npx *b_n) {
    npx sum = 0.0;
    for (int n = 1; n <= n_max; n++) {
        double coef = 2.0 * n + 1.0;
        double sign = (n % 2 == 0) ? 1.0 : -1.0;
        sum += coef * sign * (a_n[n-1] - b_n[n-1]);
    }
    double x2 = x * x;
    if (x2 < 1e-60) return 0.0;
    return cabs(sum) * cabs(sum) / x2;
}

/* L3 Extinction cross-section from Mie coefficients (in units of pi*a^2).
 * Q_ext = (2/x^2) * sum_n (2n+1) * Re(a_n + b_n)
 */
double np_mie_extinction_cross_section(double x, int n_max,
                                        const npx *a_n, const npx *b_n) {
    double sum = 0.0;
    for (int n = 1; n <= n_max; n++) {
        sum += (2.0 * n + 1.0) * (creal(a_n[n-1]) + creal(b_n[n-1]));
    }
    double x2 = x * x;
    if (x2 < 1e-60) return 0.0;
    return 2.0 * sum / x2;
}

/* ================================================================
 * L6 CORE-SHELL MIE (ADEN-KERKER THEORY)
 * ================================================================ */

/* Mie coefficients for a core-shell sphere.
 *
 * Theorem (Aden & Kerker 1951): For a sphere with core (radius r_core,
 * refractive index m1 relative to medium) and shell (radius r_shell,
 * refractive index m2), the Mie coefficients are modified to account
 * for the layered structure.
 *
 * x = k0*n_med*r_shell (outer size parameter)
 * y = k0*n_med*r_core (inner size parameter)
 *
 * This simplified implementation treats the core-shell in the
 * electrostatic approximation (valid for x << 1).
 * For larger particles, full layered Mie theory required.
 */
int np_core_shell_mie_coeff(double x, double y, npx m1, npx m2,
                             int n, npx *a_n, npx *b_n) {
    if (!a_n || !b_n || n < 1) return -1;
    if (x < 1e-60 || y > x) { *a_n = 0.0; *b_n = 0.0; return 0; }

    /* In quasi-static limit (n=1, x<<1):
     * Polarizability = 4*pi*eps0*r_shell^3 *
     *   (eps2-eps_med)(eps1+2*eps2) + f*(2*eps2+eps_med)(eps1-eps2)
     *   ----------------------------------------------------------
     *   (eps2+2*eps_med)(eps1+2*eps2) + f*(2*eps2-2*eps_med)(eps1-eps2)
     * where f = (r_core/r_shell)^3
     *
     * For general n, use the full layered Mie with boundary conditions.
     * This implementation provides approximate a_1 only (dipole term).
     */

    if (n == 1) {
        double f = pow(y / x, 3.0);  /* volume fraction of core */
        npx eps1 = m1 * m1;  /* core permittivity */
        npx eps2 = m2 * m2;  /* shell permittivity */
        npx eps_med = 1.0;   /* medium permittivity */

        npx num = (eps2 - eps_med) * (eps1 + 2.0 * eps2)
                + f * (2.0 * eps2 + eps_med) * (eps1 - eps2);
        npx denom = (eps2 + 2.0 * eps_med) * (eps1 + 2.0 * eps2)
                  + f * (2.0 * eps2 - 2.0 * eps_med) * (eps1 - eps2);

        if (cabs(denom) < 1e-60) {
            *a_n = 0.0; *b_n = 0.0;
        } else {
            npx polarizability = num / denom;
            /* a_1 ~ -i * (2/3) * x^3 * polarizability */
            *a_n = -I * (2.0/3.0) * pow(x, 3.0) * polarizability;
            *b_n = 0.0; /* magnetic dipole vanishes for non-magnetic */
        }
    } else {
        *a_n = 0.0;
        *b_n = 0.0;
    }
    return 0;
}
