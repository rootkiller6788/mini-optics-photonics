/**
 * rate_equations.h - Laser Rate Equations & Population Dynamics
 * ==============================================================
 * References:
 *   - Einstein (1917), "Zur Quantentheorie der Strahlung"
 *   - Siegman Ch. 2-4 (transitions), Ch. 6-7 (rate eqs)
 *   - Svelto Ch. 2 (Einstein coeffs), Ch. 7 (CW & pulsed)
 *   - Maiman (1960), "Stimulated Optical Radiation in Ruby"
 *
 * Knowledge: L1 definitions, L2 core concepts, L4 fundamental laws, L5 methods
 */

#ifndef RATE_EQUATIONS_H
#define RATE_EQUATIONS_H

#include "laser_physics.h"

/* ===== L2/L4: Einstein Coefficient Relations ===== */

/* einstein_A_to_B: B21 = A21 * c^3 / (8*pi*h*nu^3)
 * From Planck law equilibrium. O(1). */
double einstein_A_to_B(double A, double freq);

/* einstein_B12_from_B21: B12 = (g2/g1) * B21
 * From detailed balance: g1*B12 = g2*B21. O(1). */
double einstein_B12_from_B21(double B21, double g1, double g2);

/* ===== L2: Population Inversion Conditions ===== */

/* population_inversion_check: returns 1 if N2/g2 > N1/g1
 * This is the fundamental condition for optical amplification.
 * In thermal equilibrium, Boltzmann gives N2/g2 = N1/g1 * exp(-h*nu/kT),
 * which is always < N1/g1. Inversion requires non-equilibrium pumping. */
int population_inversion_check(double N2, double N1, double g2, double g1);

/* population_inversion_density: DeltaN = N2 - (g2/g1)*N1
 * Returns negative if not inverted. */
double population_inversion_density(double N2, double N1, double g2, double g1);

/* ===== L4: Gain and Threshold Physics ===== */

/* small_signal_gain_coefficient: gamma0 = DeltaN * sigma
 * Unsaturated gain per unit length. O(1). */
double small_signal_gain_coefficient(double delta_N, double cross_sec);

/* gain_cross_section_lorentzian: peak sigma for homogeneous broadening
 * sigma_peak = (A21 * lambda0^2) / (4*pi^2 * n^2 * Delta_nu)
 * At line center of a Lorentzian lineshape. */
double gain_cross_section_lorentzian(double A21, double wavelength,
                                     double n, double linewidth);

/* gain_cross_section_gaussian: peak sigma for Doppler broadening
 * sigma_peak = (A21 * lambda0^2 / (4*pi * n^2)) * sqrt(ln(2)/pi) / Delta_nu_D */
double gain_cross_section_gaussian(double A21, double wavelength,
                                   double n, double doppler_width);

/* doppler_linewidth: FWHM Doppler width
 * Delta_nu_D = (nu0/c) * sqrt(8*kB*T*ln(2)/m)
 * Dominant in low-pressure gas lasers. */
double doppler_linewidth(double freq0, double temperature, double mass);

/* saturation_intensity: I_sat = h*nu / (sigma * tau)
 * At I=I_sat, gain reduced to half its small-signal value. */
double saturation_intensity(double frequency, double cross_sec,
                            double upper_lifetime);

/* saturated_gain: gamma(I) = gamma0 / (1 + I/I_sat)
 * Homogeneous broadening saturation. O(1). */
double saturated_gain(double g0, double I, double I_sat);

/* saturated_gain_inhomogeneous: gamma(I) = gamma0 / sqrt(1 + I/I_sat)
 * Inhomogeneous broadening (weaker saturation due to spectral hole burning). */
double saturated_gain_inhomogeneous(double g0, double I, double I_sat);

/* threshold_gain: g_th = alpha_i + (1/(2*L)) * ln(1/(R1*R2))
 * Schawlow-Townes threshold condition. Minimum gain to overcome losses. */
double threshold_gain(double R1, double R2, double L, double alpha_i);

/* threshold_population_inversion: DeltaN_th = g_th / sigma */
double threshold_population_inversion(double g_th, double cross_sec);

/* threshold_pump_power: P_th = (h*nu_p * V * DeltaN_th) / (eta_q * tau)
 * Minimum pump power for lasing threshold. */
double threshold_pump_power(double pump_freq, double mode_volume,
                            double delta_N_th, double quantum_eff,
                            double upper_lifetime);

/* ===== L4: Laser Output Power ===== */

/* rigrod_output_power: Output power from Rigrod analysis (1965)
 * Accounts for axial gain saturation in standing-wave cavity.
 * P_out = A * I_sat * T2 * F(R1,R2,g0,L) */
double rigrod_output_power(double beam_area, double I_sat, double g0,
                           double gain_length, double R1, double R2,
                           double internal_loss);

/* slope_efficiency: eta_slope = eta_q * (nu_l/nu_p) * T_oc/(T_oc + L_int)
 * Fraction of pump power above threshold converted to laser output. */
double slope_efficiency(double quantum_eff, double laser_freq,
                        double pump_freq, double T_oc, double L_int);

/* ===== L5: Rate Equation ODE Integration ===== */

/* rate_eq_derivative: compute d/dt of state vector for N-level system.
 * dNi/dt = sum_j (Wji*Nj - Wij*Ni) + pump_i - decay_i
 * dphi/dt = phi*(c*sigma/V)*DeltaN - phi/tau_c + beta*N_u/tau_sp
 * O(n_levels^2) time, O(n_levels) space. */
void rate_eq_derivative(double t, const double *state, double *deriv,
                        int n_levels, const LaserConfig *config);

/* rate_eq_rk4_step: one classical RK4 step.
 * Butcher tableau: 0|1/2|1/2; 0|1/2|0|1/2; 0|1|0|0|1; 1/6,1/3,1/3,1/6 */
void rate_eq_rk4_step(double *state, int n_levels, double dt,
                      const LaserConfig *config);

/* rate_eq_rk4_solve: full RK4 integration from t0 to t_end.
 * Returns number of steps taken. */
int rate_eq_rk4_solve(double *state, int n_levels, double t0, double t_end,
                      double dt, const LaserConfig *config);

/* steady_state_populations: solve dNi/dt = 0 linear system.
 * Returns 0 on success, -1 if singular. */
int steady_state_populations(double *N, int n_levels,
                             const LaserConfig *config, double pump_rate);

#endif /* RATE_EQUATIONS_H */
