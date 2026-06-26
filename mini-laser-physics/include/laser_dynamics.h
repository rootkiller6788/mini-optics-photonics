/**
 * laser_dynamics.h - Laser Dynamics: Q-Switching, Mode-Locking & Transients
 * ========================================================================
 * References:
 *   - Siegman Ch. 25 (laser dynamics), Ch. 26 (Q-switching), Ch. 27 (mode-locking)
 *   - Svelto Ch. 8 (transient), Ch. 9 (pulsed lasers)
 *   - Haus (2000), "Mode-Locking of Lasers", IEEE JSTQE 6, 1173
 *   - Hellwarth (1961), first Q-switched laser
 *
 * Knowledge: L1 defs, L2 core concepts, L4 fundamental laws, L5 computation, L6 canonical
 */

#ifndef LASER_DYNAMICS_H
#define LASER_DYNAMICS_H

#include "laser_physics.h"

/* ===== Relaxation Oscillations ===== */

/* relaxation_oscillation_frequency: f_RO = (1/(2*pi)) * sqrt((r-1)/(tau2*tau_c))
 * Damped oscillation of photon and population densities around steady state.
 * r = P_pump/P_th is pump parameter. Typical: kHz-MHz range. */
double relaxation_oscillation_frequency(double r, double tau2, double tau_c);

/* relaxation_oscillation_damping: gamma_RO = r/(2*tau2)
 * Exponential decay rate of relaxation oscillation envelope. */
double relaxation_oscillation_damping(double r, double tau2);

/* relaxation_oscillation_period: T = 2*pi / sqrt(omega0^2 - gamma^2)
 * For underdamped case (omega0 > gamma). */
double relaxation_oscillation_period(double omega0, double gamma);

/* spiking_peak_power_ratio: P_peak/P_ss ~ 1 + exp(-pi*gamma/omega)
 * First spike amplitude relative to steady state. */
double spiking_peak_power_ratio(double gamma, double omega);

/* ===== Q-Switching Theory ===== */

/* q_switch_energy: E = (h*nu/2) * V * (Ni-Nf) * ln(1/R)/(L_int - ln(R))
 * Total pulse energy for a fast Q-switch.
 * Ni: initial inversion density, Nf: final inversion after pulse. */
double q_switch_energy(double frequency, double mode_volume,
                       double Ni, double Nf, double T, double L);

/* q_switch_final_inversion: solve Nf/Ni = exp((Nf-Ni)/Nth)
 * Transcendental equation via Newton iteration. Returns Nf. */
double q_switch_final_inversion(double Ni, double Nth);

/* q_switch_pulse_width: FWHM duration of Q-switched pulse
 * tau_p = tau_c * (Ni-Nf) / (Ni - Nth*(1+ln(Ni/Nth)))
 * Typically nanosecond range for solid-state lasers. */
double q_switch_pulse_width(double tau_c, double Ni, double Nf, double Nth);

/* q_switch_peak_power: P_peak ~ E / tau_p (for symmetric pulse)
 * More precisely from rate equation solution. */
double q_switch_peak_power(double frequency, double mode_volume,
                           double Ni, double Nth, double tau_c);

/* q_switch_extraction_efficiency: eta = (Ni - Nf)/Ni
 * Fraction of stored energy extracted. Typical: 50-90%. */
double q_switch_extraction_efficiency(double Ni, double Nf);

/* q_switch_build_up_time: t_build ~ tau_c * (Nth/Ni) * ln(Ni/Nth)
 * Time from Q-switch opening to pulse peak. */
double q_switch_build_up_time(double tau_c, double Ni, double Nth);

/* ===== Mode-Locking Theory ===== */

/* mode_lock_pulse_width_active: Kuizenga-Siegman AM mode-locking (1970)
 * tau_p = sqrt( (2*sqrt(2)*ln(2)/pi^2) * g0/(delta_m^2 * f_m^2) )
 * g0: saturated gain, delta_m: modulation depth, f_m: modulation freq. */
double mode_lock_pulse_width_active(double g0, double delta_m,
                                    double f_m, double tau_c);

/* mode_lock_pulse_width_passive: for soliton/fundamental mode-locking
 * tau_p = 0.315 / Delta_nu for Gaussian, 0.441/Delta_nu for sech^2.
 * Uses time-bandwidth product factor. */
double mode_lock_pulse_width_passive(double gain_bandwidth, double tbp_factor);

/* mode_lock_rep_rate: f_rep = c/(2*n*L) = FSR
 * Fundamental repetition rate. */
double mode_lock_rep_rate(double cavity_length, double n);

/* mode_lock_num_modes: N ~ Delta_nu_gain / FSR
 * Number of oscillating longitudinal modes within gain bandwidth. */
int mode_lock_num_modes(double gain_bandwidth, double FSR);

/* mode_lock_peak_power: P_peak = P_avg * T_rt / tau_p
 * Peak power of mode-locked pulse train. */
double mode_lock_peak_power(double P_avg, double rep_rate, double pulse_width);

/* mode_lock_pulse_energy: E = P_avg / f_rep */
double mode_lock_pulse_energy(double P_avg, double rep_rate);

/* ===== Laser Linewidth Theory ===== */

/* schawlow_townes_linewidth: fundamental quantum limit (1958)
 * Delta_nu = (pi * h * nu * Delta_nu_c^2) / P_out
 * Modified by spontaneous emission factor n_sp.
 * n_sp = N2/(N2-N1_th) for quasi-equilibrium. */
double schawlow_townes_linewidth(double frequency, double cavity_linewidth,
                                 double output_power, double n_sp);

/* laser_linewidth_henry: semiconductor laser linewidth enhancement
 * Delta_nu = Delta_nu_ST * (1 + alpha_H^2)
 * Henry factor alpha_H ~ 2-7 for typical diode lasers. */
double laser_linewidth_henry(double schawlow_townes_lw, double alpha_H);

/* ===== Transient Dynamics ===== */

/* laser_turn_on_delay: t_delay = tau2 * ln(Ni/(Ni-Nth))
 * Time from pump onset to first laser output. */
double laser_turn_on_delay(double tau2, double Ni, double Nth);

/* gain_switched_pulse_width: tau_p ~ sqrt(tau_c*tau2/(r-1))
 * Pulse width for gain-switched operation. */
double gain_switched_pulse_width(double tau_c, double tau2, double r);

/* cavity_dumping_energy: E_out = E_stored * (1 - exp(-T_c))
 * Energy extracted by cavity dumping. T_c: dumper transmission. */
double cavity_dumping_energy(double E_stored, double T_c);

/* ===== Amplified Spontaneous Emission (ASE) ===== */

/* ase_intensity: I_ASE = I_sat * (G-1) * Omega/(4*pi)
 * Amplified spontaneous emission intensity.
 * Omega: solid angle of collection, G: amplifier gain. */
double ase_intensity(double I_sat, double gain, double solid_angle);

/* ase_parasitic_limit: maximum gain before ASE depletes inversion
 * G_max ~ ln(4*pi/Omega) for a single-pass amplifier. */
double ase_parasitic_limit(double solid_angle);

#endif /* LASER_DYNAMICS_H */
