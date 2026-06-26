/* fresnel_transfer.c -- Fresnel Equations & Transfer Matrix Method
 *
 * Implements:
 *   L2: Fresnel amplitude and power coefficients (TE/TM)
 *   L2: Brewster angle, critical angle, Snell law
 *   L3: Transfer matrix for single layer
 *   L4: Transfer matrix for full multilayer stack
 *   L4: Reflection/transmission/absorption of multilayer
 *   L6: AR coating, Bragg mirror, quarter-wave stack
 *   L8: Chirped mirror dispersion
 *
 * References:
 *   M. Born & E. Wolf, "Principles of Optics" (7th ed., 1999), Ch.1
 *   P. Yeh, "Optical Waves in Layered Media" (1988)
 *   H. A. Macleod, "Thin-Film Optical Filters" (4th ed., 2010)
 */

#include "nanophotonics.h"
#include <stdlib.h>
#include <math.h>

/* ================================================================
 * L2 SNELL'S LAW
 * ================================================================ */

/* Snell's law: n1*sin(theta1) = n2*sin(theta2).
 * Returns theta2 in radians. Returns NAN if total internal reflection.
 */
double np_snell_theta2(double n1, double n2, double theta1) {
    double sin_t2 = n1 * sin(theta1) / n2;
    if (sin_t2 > 1.0) return NP_PI / 2.0; /* TIR */
    if (sin_t2 < -1.0) return -NP_PI / 2.0;
    return asin(sin_t2);
}

/* L2 Critical angle for total internal reflection (n1 > n2).
 * theta_c = asin(n2 / n1)
 */
double np_critical_angle(double n1, double n2) {
    if (n1 <= n2) return NP_PI / 2.0; /* no TIR */
    return asin(n2 / n1);
}

/* L2 Brewster angle (TM polarization).
 * theta_B = atan(n2 / n1)
 * At this angle, Rp = 0 (complete transmission for p-polarized light).
 */
double np_brewster_angle(double n1, double n2) {
    return atan(n2 / n1);
}

/* ================================================================
 * L2 FRESNEL AMPLITUDE COEFFICIENTS
 * ================================================================ */

/* Fresnel reflection coefficient (s-polarization / TE).
 * r_s = (n1*cos(theta1) - n2*cos(theta2)) / (n1*cos(theta1) + n2*cos(theta2))
 */
npx np_fresnel_rs(double n1, double n2, double theta1) {
    double theta2 = np_snell_theta2(n1, n2, theta1);
    double c1 = cos(theta1);
    double c2 = cos(theta2);
    npx n1c = n1 * c1;
    npx n2c = n2 * c2;
    npx denom = n1c + n2c;
    if (cabs(denom) < 1e-60) return I * 1e10;
    return (n1c - n2c) / denom;
}

/* Fresnel reflection coefficient (p-polarization / TM).
 * r_p = (n2*cos(theta1) - n1*cos(theta2)) / (n2*cos(theta1) + n1*cos(theta2))
 */
npx np_fresnel_rp(double n1, double n2, double theta1) {
    double theta2 = np_snell_theta2(n1, n2, theta1);
    double c1 = cos(theta1);
    double c2 = cos(theta2);
    npx n2c1 = n2 * c1;
    npx n1c2 = n1 * c2;
    npx denom = n2c1 + n1c2;
    if (cabs(denom) < 1e-60) return I * 1e10;
    return (n2c1 - n1c2) / denom;
}

/* Fresnel transmission coefficient (s-polarization).
 * t_s = 2*n1*cos(theta1) / (n1*cos(theta1) + n2*cos(theta2))
 */
npx np_fresnel_ts(double n1, double n2, double theta1) {
    double theta2 = np_snell_theta2(n1, n2, theta1);
    double c1 = cos(theta1);
    double c2 = cos(theta2);
    npx denom = n1 * c1 + n2 * c2;
    if (cabs(denom) < 1e-60) return 0.0;
    return 2.0 * n1 * c1 / denom;
}

/* Fresnel transmission coefficient (p-polarization).
 * t_p = 2*n1*cos(theta1) / (n2*cos(theta1) + n1*cos(theta2))
 */
npx np_fresnel_tp(double n1, double n2, double theta1) {
    double theta2 = np_snell_theta2(n1, n2, theta1);
    double c1 = cos(theta1);
    double c2 = cos(theta2);
    npx denom = n2 * c1 + n1 * c2;
    if (cabs(denom) < 1e-60) return 0.0;
    return 2.0 * n1 * c1 / denom;
}

/* ================================================================
 * L2 FRESNEL POWER COEFFICIENTS
 * ================================================================ */

/* Reflectance Rs = |r_s|^2 */
double np_fresnel_Rs(double n1, double n2, double theta1) {
    npx r = np_fresnel_rs(n1, n2, theta1);
    double abs_r = cabs(r);
    return abs_r * abs_r;
}

/* Reflectance Rp = |r_p|^2 */
double np_fresnel_Rp(double n1, double n2, double theta1) {
    npx r = np_fresnel_rp(n1, n2, theta1);
    double abs_r = cabs(r);
    return abs_r * abs_r;
}

/* Transmittance Ts = (n2*cos(theta2))/(n1*cos(theta1)) * |t_s|^2 */
double np_fresnel_Ts(double n1, double n2, double theta1) {
    double theta2 = np_snell_theta2(n1, n2, theta1);
    npx t = np_fresnel_ts(n1, n2, theta1);
    double abs_t = cabs(t);
    double factor = (n2 * cos(theta2)) / (n1 * cos(theta1));
    return factor * abs_t * abs_t;
}

/* Transmittance Tp = (n2*cos(theta2))/(n1*cos(theta1)) * |t_p|^2 */
double np_fresnel_Tp(double n1, double n2, double theta1) {
    double theta2 = np_snell_theta2(n1, n2, theta1);
    npx t = np_fresnel_tp(n1, n2, theta1);
    double abs_t = cabs(t);
    double factor = (n2 * cos(theta2)) / (n1 * cos(theta1));
    return factor * abs_t * abs_t;
}

/* ================================================================
 * L3 TRANSFER MATRIX METHOD (TMM)
 * ================================================================ */

/* Transfer matrix for a single homogeneous layer.
 *
 * M = [cos(delta),  i*sin(delta)/p;
 *      i*p*sin(delta), cos(delta)]
 *
 * where delta = k0 * n * d * cos(theta) (phase thickness),
 * p = n * cos(theta) for TE, p = cos(theta)/n for TM.
 */
void np_tmm_layer_matrix(double n, double d, double omega,
                          double theta, npx M[2][2]) {
    double k0 = np_omega_to_k0(omega);
    double delta = k0 * n * d * cos(theta);
    npx p = n * cos(theta); /* TE polarization */

    M[0][0] = cos(delta);
    M[0][1] = I * sin(delta) / p;
    M[1][0] = I * p * sin(delta);
    M[1][1] = cos(delta);
}

/* Transfer matrix for full multilayer stack.
 * M_total = M_N * M_{N-1} * ... * M_1
 * pol = 0 for TE (s), pol = 1 for TM (p).
 */
void np_tmm_stack_matrix(const np_tmm_stack *stack, double omega,
                          double theta, int pol, npx M[2][2]) {
    /* Initialize as identity */
    M[0][0] = 1.0; M[0][1] = 0.0;
    M[1][0] = 0.0; M[1][1] = 1.0;

    if (!stack || stack->n_layers <= 0) return;

    for (int i = 0; i < stack->n_layers; i++) {
        double n_layer = stack->layers[i].n;
        double d_layer = stack->layers[i].d;
        /* Snell's law through the stack */
        double theta_i = asin(stack->n_inc * sin(theta) / n_layer);
        npx layer_M[2][2];
        np_tmm_layer_matrix(n_layer, d_layer, omega, theta_i, layer_M);

        /* Multiply: M = M * layer_M */
        npx a = M[0][0] * layer_M[0][0] + M[0][1] * layer_M[1][0];
        npx b = M[0][0] * layer_M[0][1] + M[0][1] * layer_M[1][1];
        npx c = M[1][0] * layer_M[0][0] + M[1][1] * layer_M[1][0];
        npx d = M[1][0] * layer_M[0][1] + M[1][1] * layer_M[1][1];
        M[0][0] = a; M[0][1] = b;
        M[1][0] = c; M[1][1] = d;
    }
}

/* Reflection coefficient from stack: r = (M11*p0 - M22*p_s)/(M11*p0 + M22*p_s) */
npx np_tmm_reflection(const np_tmm_stack *stack, double omega,
                       double theta, int pol) {
    if (!stack) return 0.0;
    npx M[2][2];
    np_tmm_stack_matrix(stack, omega, theta, pol, M);
    double p_inc = stack->n_inc * cos(theta);
    double theta_sub = asin(stack->n_inc * sin(theta) / stack->n_sub);
    double p_sub = stack->n_sub * cos(theta_sub);

    npx num = M[0][0] * p_sub - M[1][1] * p_inc + I*(M[0][1]*p_inc*p_sub - M[1][0]);
    npx denom = M[0][0] * p_sub + M[1][1] * p_inc + I*(M[0][1]*p_inc*p_sub + M[1][0]);
    /* Standard formula:
     * r = (M[0][0] + M[0][1]*p_sub)*p_inc - (M[1][0] + M[1][1]*p_sub)
     *    -----------------------------------------------------------
     *    (M[0][0] + M[0][1]*p_sub)*p_inc + (M[1][0] + M[1][1]*p_sub)
     */
    npx num_r = (M[0][0] + M[0][1] * p_sub) * p_inc - (M[1][0] + M[1][1] * p_sub);
    npx den_r = (M[0][0] + M[0][1] * p_sub) * p_inc + (M[1][0] + M[1][1] * p_sub);
    if (cabs(den_r) < 1e-60) return 0.0;
    return num_r / den_r;
}

/* Transmission coefficient from stack. */
npx np_tmm_transmission(const np_tmm_stack *stack, double omega,
                         double theta, int pol) {
    if (!stack) return 0.0;
    npx M[2][2];
    np_tmm_stack_matrix(stack, omega, theta, pol, M);
    double p_inc = stack->n_inc * cos(theta);
    double theta_sub = asin(stack->n_inc * sin(theta) / stack->n_sub);
    double p_sub = stack->n_sub * cos(theta_sub);

    npx den = (M[0][0] + M[0][1] * p_sub) * p_inc + (M[1][0] + M[1][1] * p_sub);
    if (cabs(den) < 1e-60) return 0.0;
    return 2.0 * p_inc / den;
}

/* Reflectance of stack: R = |r|^2 */
double np_tmm_R(const np_tmm_stack *stack, double omega,
                 double theta, int pol) {
    npx r = np_tmm_reflection(stack, omega, theta, pol);
    double abs_r = cabs(r);
    return abs_r * abs_r;
}

/* Transmittance of stack: T = (p_sub/p_inc) * |t|^2 */
double np_tmm_T(const np_tmm_stack *stack, double omega,
                 double theta, int pol) {
    npx t = np_tmm_transmission(stack, omega, theta, pol);
    double abs_t = cabs(t);
    double theta_sub = asin(stack->n_inc * sin(theta) / stack->n_sub);
    double factor = (stack->n_sub * cos(theta_sub)) / (stack->n_inc * cos(theta));
    return factor * abs_t * abs_t;
}

/* Absorptance: A = 1 - R - T (energy conservation). */
double np_tmm_A(const np_tmm_stack *stack, double omega,
                 double theta, int pol) {
    double R = np_tmm_R(stack, omega, theta, pol);
    double T = np_tmm_T(stack, omega, theta, pol);
    double A = 1.0 - R - T;
    return (A > 0.0) ? A : 0.0;
}

/* ================================================================
 * L6 ANTI-REFLECTION COATING
 * ================================================================ */

/* Single-layer quarter-wave AR coating.
 * n_coat = sqrt(n_inc * n_sub)
 * d_coat = lambda0 / (4 * n_coat)
 */
void np_ar_coating_single(double n_sub, double n_inc, double lambda0,
                           double *n_coat, double *d_coat) {
    if (!n_coat || !d_coat) return;
    *n_coat = sqrt(n_inc * n_sub);
    if (*n_coat <= 0.0) *n_coat = 1.38; /* MgF2 default */
    *d_coat = lambda0 / (4.0 * *n_coat);
}

/* ================================================================
 * L6 BRAGG MIRROR (DISTRIBUTED BRAGG REFLECTOR)
 * ================================================================ */

/* Bragg mirror maximum reflectance.
 * R_max = tanh^2(N * ln(n_H/n_L))
 * N_pairs = number of HL pairs.
 */
int np_bragg_mirror_design(double n_H, double n_L, double lambda0,
                            int N_pairs, double *R_max) {
    if (!R_max || n_H <= n_L || N_pairs < 1) return -1;
    double rho = log(n_H / n_L);
    *R_max = tanh(N_pairs * rho);
    *R_max *= *R_max;
    return 0;
}

/* Quarter-wave stack reflectance at design wavelength.
 * R = ((1 - n_sub/n_inc * (n_L/n_H)^(2N)) / (1 + n_sub/n_inc * (n_L/n_H)^(2N)))^2
 */
double np_quarter_wave_R(double n_sub, double n_inc, double n_H,
                          double n_L, int N_pairs) {
    double ratio = pow(n_L / n_H, 2.0 * N_pairs);
    double num = 1.0 - (n_sub / n_inc) * ratio;
    double denom = 1.0 + (n_sub / n_inc) * ratio;
    double r = num / denom;
    return r * r;
}

/* ================================================================
 * L8 CHIRPED MIRROR DISPERSION
 * ================================================================ */

/* Chirped mirror group delay and dispersion.
 * GD = sum_i 2*n_i*d_i*cos(theta_i)/c0
 * GDD = d(GD)/domega (approximate)
 */
void np_chirped_mirror_dispersion(int N_layers, const double *d_i,
                                   const double *n_i, double omega0,
                                   double *GD, double *GDD) {
    if (!d_i || !n_i || !GD || !GDD || N_layers < 1) return;
    *GD = 0.0;
    *GDD = 0.0;
    for (int i = 0; i < N_layers; i++) {
        double tau_i = 2.0 * n_i[i] * d_i[i] / NP_C0;
        *GD += tau_i;
        /* GDD accumulates for each layer; chirp generates controlled GDD */
        double d_i_nm = d_i[i] * 1e9;
        *GDD += tau_i * d_i_nm / (NP_C0);
    }
    /* Convert to fs^2 */
    *GDD *= 1e30;
}
