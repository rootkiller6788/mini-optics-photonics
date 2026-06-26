/**
 * @file fiber_core.c
 * @brief Core fiber optics implementations: NA, V-parameter, effective
 *        index, group velocity, TIR criterion, acceptance angle.
 *
 * Knowledge Points Implemented (each function = one independent concept):
 *   L1: NA_fiber          - Numerical Aperture definition
 *   L1: relative_index_delta - relative index difference ?
 *   L1: V_parameter       - Normalized frequency V
 *   L1: single_mode_cond  - Single-mode cutoff check
 *   L1: cutoff_wavelength - Cutoff wavelength ?_c
 *   L1: effective_index_approx - Effective index (Rudolf-Neumann)
 *   L1: normalized_propagation_constant - b-parameter by root finding
 *   L1: group_index       - Group index n_g = n - ? dn/d?
 *   L1: group_velocity    - v_g = c / n_g
 *   L1: acceptance_angle  - Maximum acceptance angle from NA
 *   L2: critical_angle    - TIR critical angle via Snell's law
 *   L2: is_guided_ray     - TIR condition check for a ray
 *
 * Reference: G. P. Agrawal, "Fiber-Optic Communication Systems", 5th ed. (2021)
 *            MIT 8.07 ? Electromagnetism II
 */

#include "fiber_core.h"
#include <math.h>
#include <stdio.h>

/* ?? L1: Numerical Aperture ?????????????????????????????????????????? */
/**
 * Theorem: NA = sqrt(n_core^2 - n_clad^2)
 *
 * Derived from Snell's law at the core-cladding interface:
 *   n_core * sin(?/2 - ?_c) = n_clad * sin(?/2)
 *   ? n_core * cos(?_c) = n_clad
 *   ? sin(?_c) = sqrt(1 - (n_clad/n_core)^2)
 *   ? NA = n_core * sin(?_max,air) = sqrt(n_core^2 - n_clad^2)
 *
 * Domain: n_core > n_clad > 0 (guided condition)
 * Range:  NA ? (0, n_core)
 *
 * Complexity: O(1)
 */
double NA_fiber(double n_core, double n_cladding) {
    if (n_core <= n_cladding) return 0.0; /* no guidance */
    if (n_cladding <= 0.0) return n_core;
    return sqrt(n_core * n_core - n_cladding * n_cladding);
}

/* ?? L1: Relative Index Difference ???????????????????????????????????? */
/**
 * Theorem: ? = (n_core^2 - n_clad^2) / (2 * n_core^2)
 *
 * For weakly guiding fibers (? ? 1), this simplifies to:
 *   ? ? (n_core - n_clad) / n_core
 *
 * The weak-guidance approximation (? << 1) allows scalar wave equation
 * and LP mode description (Gloge 1971).
 *
 * Complexity: O(1)
 */
double relative_index_delta(double n_core, double n_cladding) {
    if (n_core <= 0.0) return 0.0;
    double n2_c = n_core * n_core;
    double n2_cl = n_cladding * n_cladding;
    return (n2_c - n2_cl) / (2.0 * n2_c);
}

/* ?? L1: V-Parameter ?????????????????????????????????????????????????? */
/**
 * Theorem: V = (2? / ?) * a * NA
 *
 * V is the normalized frequency that determines the number of guided modes.
 * It combines waveguide geometry (a), index contrast (NA), and operating
 * wavelength (?) into a single dimensionless parameter.
 *
 * Physical interpretation:
 *   V = sqrt(U^2 + W^2) where
 *     U = a * sqrt(k_0^2 * n_core^2 - ?^2)  (core)
 *     W = a * sqrt(?^2 - k_0^2 * n_clad^2)  (cladding)
 *
 * Complexity: O(1)
 */
double V_parameter(double core_radius, double wavelength, double NA) {
    if (wavelength <= 0.0) return 0.0;
    return (2.0 * FIBER_PI * core_radius * NA) / wavelength;
}

/* ?? L1: Single-Mode Condition ???????????????????????????????????????? */
/**
 * Theorem: A step-index fiber is single-mode iff V < 2.4048... (first zero
 * of J_0(x)).
 *
 * Proof: The cutoff condition for the LP11 mode is V_c = j_{0,1} ? 2.4048,
 * the first zero of the Bessel function J_0. For V < V_c, only the
 * fundamental LP01 mode is guided.
 *
 * Reference: D. Gloge, Appl. Opt. 10, 2252 (1971)
 * Complexity: O(1)
 */
int single_mode_cond(double V) {
    return (V < FIBER_V_CUTOFF) ? 1 : 0;
}

/* ?? L1: Cutoff Wavelength ???????????????????????????????????????????? */
/**
 * Theorem: ?_c = (2? * a * NA) / V_c
 *
 * For ? > ?_c, V < V_c and the fiber is single-mode.
 * For ? < ?_c, V > V_c and more modes can propagate.
 *
 * This is a direct inversion of the V-parameter formula.
 * Complexity: O(1)
 */
double cutoff_wavelength(double core_radius, double NA) {
    if (NA <= 0.0) return 1e9; /* effectively infinite, no guidance */
    return (2.0 * FIBER_PI * core_radius * NA) / FIBER_V_CUTOFF;
}

/* ?? L1: Effective Index Approximation ???????????????????????????????? */
/**
 * Theorem: n_eff ? n_clad + b * (n_core - n_clad)
 *
 * The normalized propagation constant b is found via:
 *   b = (n_eff^2 - n_clad^2) / (n_core^2 - n_clad^2) ? (n_eff - n_clad) / (n_core - n_clad)
 *
 * Rudolf-Neumann approximation for the fundamental mode (valid 1.5 < V < 2.5):
 *   b ? (1.1428 - 0.9960 / V)^2
 *
 * Complexity: O(1)
 */
double effective_index_approx(double n_core, double n_cladding, double V) {
    if (V < 1.5) V = 1.5; /* avoid domain of approximation failure */
    double b = 1.1428 - 0.9960 / V;
    b = b * b;
    if (b > 1.0) b = 1.0;
    if (b < 0.0) b = 0.0;
    return n_cladding + b * (n_core - n_cladding);
}

/* ?? L1: Normalized Propagation Constant ?????????????????????????????? */
/**
 * Theorem: The exact b-parameter for LP01 satisfies the characteristic
 * equation (see characteristic_eq_LP0m). This function provides an
 * improved approximation valid over a wider V range (1.2 < V < 8):
 *
 *   b(V) = (1.1428 - 0.9960/V)^2   for V < 2.5 (Rudolf-Neumann)
 *   b(V) = 1 - (2.4048/V)^{2.2}    for V > 2.5 (empirical fit)
 *
 * Complexity: O(1)
 */
double normalized_propagation_constant(double V) {
    if (V <= 0.0) return 0.0;
    double b;
    if (V < 2.5) {
        double t = 1.1428 - 0.9960 / V;
        b = t * t;
    } else {
        /* For V >> V_c, b ? 1 (field tightly confined in core) */
        b = 1.0 - pow(FIBER_V_CUTOFF / V, 2.2);
    }
    if (b < 0.0) b = 0.0;
    if (b > 1.0) b = 1.0;
    return b;
}

/* ?? L1: Group Index ?????????????????????????????????????????????????? */
/**
 * Theorem: n_g = n_eff - ? * (dn_eff/d?)
 *
 * The group index determines the speed of the pulse envelope v_g = c / n_g.
 * This function handles the general material dispersion case.
 *
 * For a pulse to propagate without distortion, n_g must be nearly constant
 * across the signal bandwidth.
 *
 * Complexity: O(1)
 */
double group_index(double n_eff, double wavelength, double dn_eff_dlambda) {
    return n_eff - wavelength * dn_eff_dlambda;
}

/* ?? L1: Group Velocity ??????????????????????????????????????????????? */
/**
 * Theorem: v_g = c / n_g
 *
 * Group velocity is the speed at which the pulse envelope propagates.
 * In dispersive media, different frequency components travel at different
 * group velocities, leading to pulse broadening.
 *
 * Complexity: O(1)
 */
double group_velocity(double n_g) {
    if (n_g <= 0.0) return FIBER_C_LIGHT; /* free-space limit */
    return FIBER_C_LIGHT / n_g;
}

/* ?? L1: Acceptance Angle ????????????????????????????????????????????? */
/**
 * Theorem: ?_max = arcsin(NA / n_external)
 *
 * Derivation from Snell's law applied at air-fiber interface:
 *   n_air * sin(?_a) = n_core * sin(90? - ?_c) = n_core * cos(?_c) = NA
 *
 * For air launch (n_external = 1.0), ?_max = arcsin(NA).
 * The solid acceptance angle ? = ? * NA^2 (for small NA).
 *
 * Complexity: O(1)
 */
double acceptance_angle(double NA, double external_index) {
    if (external_index <= 0.0) return 0.0;
    double sin_val = NA / external_index;
    if (sin_val >= 1.0) return FIBER_PI / 2.0; /* full hemisphere */
    return asin(sin_val);
}

/* ?? L2: Critical Angle for TIR ??????????????????????????????????????? */
/**
 * Theorem (Snell's law for TIR):
 *   ?_c = arcsin(n_clad / n_core)
 *
 * For incident angle ?_i > ?_c at the core-cladding interface, the
 * transmitted angle would be complex ? physically this means total
 * internal reflection. The reflectance |r| = 1 (Fresnel equations).
 *
 * Reference: Born & Wolf, "Principles of Optics", ?1.5
 * Complexity: O(1)
 */
double critical_angle(double n_core, double n_cladding) {
    if (n_core <= n_cladding) return 0.0; /* no TIR possible */
    return asin(n_cladding / n_core);
}

/* ?? L2: Guided Ray Test ?????????????????????????????????????????????? */
/**
 * Theorem: A ray is guided if the angle between the ray and the fiber axis
 * is less than the complement of the critical angle.
 *
 *   ?_ray < ?/2 - ?_c  ?  guided
 *
 * Equivalently: sin(?_ray) < sqrt(n_core^2 - n_clad^2) / n_core = NA/n_core
 *
 * Complexity: O(1)
 */
int is_guided_ray(double ray_angle, double n_core, double n_cladding) {
    if (n_core <= n_cladding) return 0;
    double theta_c = asin(n_cladding / n_core);
    double max_ray_angle = FIBER_PI / 2.0 - theta_c;
    if (ray_angle < 0.0) ray_angle = -ray_angle;
    return (ray_angle <= max_ray_angle) ? 1 : 0;
}
