/**
 * optical_cavity.h - Optical Resonator & Cavity Physics
 * =====================================================
 * References:
 *   - Siegman Ch. 11 (Fabry-Perot), Ch. 19 (stable resonators)
 *   - Svelto Ch. 5 (passive optical resonators)
 *   - Kogelnik & Li (1966), Proc. IEEE 54, 1312-1329
 *   - Fox & Li (1961), "Resonant Modes in a Maser Interferometer"
 *
 * Knowledge:
 *   L1: FSR, finesse, Q-factor, photon lifetime definitions
 *   L2: Cavity resonance, mode structure, stability diagram
 *   L3: Cavity eigenmodes, round-trip operator, ABCD stability
 *   L4: Fabry-Perot transmission/reflection, resonance condition
 *   L5: Cavity design optimization, mode-matching, Fox-Li iteration
 */

#ifndef OPTICAL_CAVITY_H
#define OPTICAL_CAVITY_H

#include "laser_physics.h"

/* ===== L1: Cavity Fundamental Parameters ===== */

/* cavity_free_spectral_range: FSR = c/(2*n*L)
 * Frequency spacing between adjacent longitudinal modes.
 * For L=1m, n=1: FSR = 150 MHz. O(1). */
double cavity_free_spectral_range(double length, double n);

/* cavity_finesse_from_reflectivity: F = pi*sqrt(R)/(1-R)
 * For R=0.99, F~312. Assumes symmetric cavity, low loss.
 * More general: F = pi*(R1*R2)^0.25/(1-sqrt(R1*R2)). O(1). */
double cavity_finesse(double R);

/* cavity_finesse_general: F from asymmetric mirror reflectivities
 * F = pi*(R1*R2)^0.25 / (1 - sqrt(R1*R2)) */
double cavity_finesse_asymmetric(double R1, double R2);

/* cavity_finesse_from_loss: F = 2*pi / L_rt
 * where L_rt is total round-trip loss (including transmission and internal). */
double cavity_finesse_from_loss(double round_trip_loss);

/* cavity_photon_lifetime: tau_c = 2*n*L / (c * L_rt)
 * Average time a photon spends in the cavity.
 * Related to cavity linewidth: Delta_nu_c = 1/(2*pi*tau_c). */
double cavity_photon_lifetime(double length, double n, double round_trip_loss);

/* cavity_q_factor: Q = 2*pi*nu * (stored energy)/(power loss)
 * Q = nu/Delta_nu_c = 2*pi*nu*tau_c
 * High-Q cavities have narrow linewidth. */
double cavity_q_factor(double frequency, double tau_c);

/* cavity_linewidth: Delta_nu_c = 1/(2*pi*tau_c) = FSR/F
 * Full width at half-maximum of cavity transmission peak. */
double cavity_linewidth(double tau_c);

/* cavity_resonance_condition: m*lambda = 2*n*L  (standing wave)
 * Returns the order m closest to the given frequency.
 * m = 2*n*L*freq/c (rounded to nearest integer). */
int cavity_mode_order(double length, double n, double frequency);

/* cavity_mode_frequency: nu_m = m*c/(2*n*L)
 * Frequency of the m-th longitudinal mode. */
double cavity_mode_frequency(int m, double length, double n);

/* ===== L2: Cavity Stability ===== */

/* cavity_g_parameters: compute g1, g2 stability parameters
 * g1 = 1 - L/R1, g2 = 1 - L/R2
 * where R>0 for concave mirrors (toward cavity). */
void cavity_g_parameters(double L, double R1, double R2,
                         double *g1, double *g2);

/* cavity_stability_check: determine stability from g1, g2
 * Stable if 0 < g1*g2 < 1. Returns CavityStability enum. */
CavityStability cavity_stability_check(double g1, double g2);

/* cavity_spot_size_mirror1: w1^2 = (lambda*L/pi) * sqrt(g2/(g1*(1-g1*g2)))
 * Gaussian mode spot size on mirror 1 (Siegman Ch. 19). */
double cavity_spot_size_mirror1(double wavelength, double L,
                                double g1, double g2);

/* cavity_spot_size_mirror2: w2^2 = (lambda*L/pi) * sqrt(g1/(g2*(1-g1*g2)))
 * Gaussian mode spot size on mirror 2. */
double cavity_spot_size_mirror2(double wavelength, double L,
                                double g1, double g2);

/* cavity_waist_size: w0^4 = (lambda/pi)^2 * L^2 * g1*g2*(1-g1*g2)/(g1+g2-2*g1*g2)^2
 * Beam waist in a general two-mirror cavity (located inside or outside). */
double cavity_waist_size(double wavelength, double L, double g1, double g2);

/* cavity_waist_position: distance of waist from mirror 1
 * z1 = L*g2*(1-g1)/(g1+g2-2*g1*g2) */
double cavity_waist_position(double L, double g1, double g2);

/* ===== L4: Fabry-Perot Interferometer ===== */

/* fabry_perot_transmission: T_FP = T_max / (1 + (2*F/pi)^2 * sin^2(delta/2))
 * where delta = 4*pi*n*L*cos(theta)/lambda is round-trip phase.
 * Airy function describing cavity transmission. */
double fabry_perot_transmission(double F, double delta);

/* fabry_perot_reflection: R_FP = 1 - T_FP (lossless case)
 * Complement of transmission for a lossless cavity. */
double fabry_perot_reflection(double F, double delta);

/* fabry_perot_round_trip_phase: delta = 4*pi*n*L*cos(theta)/lambda
 * Phase accumulated in one round trip. */
double fabry_perot_round_trip_phase(double n, double L, double lambda,
                                    double angle);

/* cavity_build_up_time: tau_build = tau_c * ln(P_ss/P_init)
 * Time for cavity intensity to reach steady state.
 * After one cavity lifetime: ~63% of steady state. */
double cavity_build_up_time(double tau_c, double P_ss, double P_init);

/* cavity_ring_down_intensity: I(t) = I0 * exp(-t/tau_c)
 * Exponential decay after input is switched off.
 * Used to measure cavity photon lifetime and finesse. */
double cavity_ring_down_intensity(double I0, double t, double tau_c);

/* cavity_mode_volume: V = pi * w0^2 * L / 4 (standing wave cavity)
 * Approximate mode volume for fundamental Gaussian.
 * Important for Purcell enhancement and threshold calculation. */
double cavity_mode_volume(double w0, double L);

/* ===== L5: Coupled Cavity Analysis ===== */

/* cavity_optimal_output_coupling: T_opt = sqrt(g0*L*L_int) - L_int
 * Output coupling that maximizes output power (Rigrod).
 * g0 is small-signal gain per pass, L_int is internal loss. */
double cavity_optimal_output_coupling(double g0L, double L_int);

/* cavity_round_trip_gain: G_rt = exp(2*g*L_g) * R1 * R2 * (1-L_int)
 * Net round-trip amplitude gain/loss. Lasing requires G_rt >= 1. */
double cavity_round_trip_gain(double gain_coeff, double L_gain,
                              double R1, double R2, double L_int);

/* cavity_diffraction_loss: delta_d = a^2/(b*w) form for aperture loss
 * Approximate clipping loss for a circular aperture of radius a
 * at a position where spot size is w.
 * delta_d ~ exp(-2*a^2/w^2) for large Fresnel number. */
double cavity_diffraction_loss(double aperture_radius, double spot_size);

#endif /* OPTICAL_CAVITY_H */
