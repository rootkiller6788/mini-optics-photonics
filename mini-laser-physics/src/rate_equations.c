/**
 * rate_equations.c - Laser Rate Equations Implementation
 * ======================================================
 * References: Einstein (1917), Siegman Ch. 2-7, Svelto Ch. 2,7
 * Knowledge Coverage: L1-L5
 *
 * Implements all functions declared in rate_equations.h.
 */

#include "rate_equations.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ================================================================
 * L2/L4: Einstein Coefficient Relations
 * ================================================================ */

double einstein_A_to_B(double A, double freq)
{
    double nu3 = freq * freq * freq;
    double factor = 8.0 * LASER_PI * LASER_H * nu3;
    if (factor == 0.0) return 0.0;
    return A * LASER_C * LASER_C * LASER_C / factor;
}

double einstein_B12_from_B21(double B21, double g1, double g2)
{
    if (g1 == 0.0) return 0.0;
    return B21 * g2 / g1;
}

/* ================================================================
 * L2: Population Inversion
 * ================================================================ */

int population_inversion_check(double N2, double N1, double g2, double g1)
{
    if (g2 <= 0.0 || g1 <= 0.0) return 0;
    return (N2 * g1 > N1 * g2) ? 1 : 0;
}

double population_inversion_density(double N2, double N1, double g2, double g1)
{
    if (g1 == 0.0) return 0.0;
    return N2 - (g2 / g1) * N1;
}

/* ================================================================
 * L4: Gain and Threshold Physics
 * ================================================================ */

double small_signal_gain_coefficient(double delta_N, double cross_sec)
{
    return delta_N * cross_sec;
}

double gain_cross_section_lorentzian(double A21, double wavelength,
                                     double n, double linewidth)
{
    if (linewidth <= 0.0 || n <= 0.0) return 0.0;
    double lambda2 = wavelength * wavelength;
    double denom = 4.0 * LASER_PI * LASER_PI * n * n * linewidth;
    return A21 * lambda2 / denom;
}

double gain_cross_section_gaussian(double A21, double wavelength,
                                   double n, double doppler_width)
{
    if (doppler_width <= 0.0 || n <= 0.0) return 0.0;
    double lambda2 = wavelength * wavelength;
    double factor = sqrt(log(2.0) / LASER_PI);
    double denom = 4.0 * LASER_PI * n * n * doppler_width;
    return A21 * lambda2 * factor / denom;
}

double doppler_linewidth(double freq0, double temperature, double mass)
{
    if (mass <= 0.0 || temperature < 0.0) return 0.0;
    double factor = 8.0 * LASER_K_B * temperature * log(2.0) / mass;
    if (factor < 0.0) return 0.0;
    return (freq0 / LASER_C) * sqrt(factor);
}

double saturation_intensity(double frequency, double cross_sec,
                            double upper_lifetime)
{
    if (cross_sec <= 0.0 || upper_lifetime <= 0.0) return 0.0;
    return LASER_H * frequency / (cross_sec * upper_lifetime);
}

double saturated_gain(double g0, double I, double I_sat)
{
    if (I_sat <= 0.0) return g0;
    return g0 / (1.0 + I / I_sat);
}

double saturated_gain_inhomogeneous(double g0, double I, double I_sat)
{
    if (I_sat <= 0.0) return g0;
    return g0 / sqrt(1.0 + I / I_sat);
}

double threshold_gain(double R1, double R2, double L, double alpha_i)
{
    if (R1 <= 0.0 || R2 <= 0.0 || L <= 0.0) return 0.0;
    return alpha_i + log(1.0 / (R1 * R2)) / (2.0 * L);
}

double threshold_population_inversion(double g_th, double cross_sec)
{
    if (cross_sec <= 0.0) return 0.0;
    return g_th / cross_sec;
}

double threshold_pump_power(double pump_freq, double mode_volume,
                            double delta_N_th, double quantum_eff,
                            double upper_lifetime)
{
    if (quantum_eff <= 0.0 || upper_lifetime <= 0.0) return 0.0;
    return LASER_H * pump_freq * mode_volume * delta_N_th
           / (quantum_eff * upper_lifetime);
}

/* ================================================================
 * L4: Laser Output Power (Rigrod Analysis)
 * ================================================================ */

double rigrod_output_power(double beam_area, double I_sat, double g0,
                           double gain_length, double R1, double R2,
                           double internal_loss)
{
    if (beam_area <= 0.0 || I_sat <= 0.0) return 0.0;
    double g0L = g0 * gain_length;
    double sqrtR1R2 = sqrt(R1 * R2);
    double ln_R1R2 = log(R1 * R2);
    double T2 = 1.0 - R2;
    double numerator = T2 * (g0L + 0.5 * ln_R1R2 - internal_loss);
    double denominator = (sqrt(R1) + sqrt(R2)) * (1.0 - sqrtR1R2);
    if (denominator == 0.0 || numerator < 0.0) return 0.0;
    return beam_area * I_sat * numerator / denominator;
}

double slope_efficiency(double quantum_eff, double laser_freq,
                        double pump_freq, double T_oc, double L_int)
{
    if (pump_freq <= 0.0) return 0.0;
    double freq_ratio = laser_freq / pump_freq;
    double coupling_eff = T_oc / (T_oc + L_int);
    return quantum_eff * freq_ratio * coupling_eff;
}

/* ================================================================
 * L5: Rate Equation ODE Solvers
 * ================================================================ */

void rate_eq_derivative(double t, const double *state, double *deriv,
                        int n_levels, const LaserConfig *config)
{
    (void)t;
    int n_vars = n_levels + 1;
    for (int i = 0; i < n_vars; i++) deriv[i] = 0.0;
    if (!config || config->gain_medium.num_transitions == 0) return;

    const AtomicTransition *tr = &config->gain_medium.transitions[0];
    double sigma = tr->cross_section;
    double nu_laser = tr->frequency;
    int u = tr->upper_idx;
    int l = tr->lower_idx;
    double gu = config->gain_medium.levels[u].degeneracy;
    double gl = config->gain_medium.levels[l].degeneracy;

    double L_cav = config->cavity.length;
    double n_idx = config->cavity.refractive_index;
    double R1 = config->cavity.mirror1_reflectivity;
    double R2 = config->cavity.mirror2_reflectivity;
    double L_rt = 1.0 - R1 * R2 + config->cavity.internal_loss;
    double tau_c = (L_rt > 0.0) ? (2.0 * n_idx * L_cav / (LASER_C * L_rt)) : 1.0;

    double w0 = config->fundamental_mode.w0;
    double A_beam = LASER_PI * w0 * w0;
    double V_a = A_beam * config->cavity.gain_medium_length;
    if (V_a <= 0.0) V_a = 1.0;

    double phi = state[n_levels];
    double Delta_N = population_inversion_density(state[u], state[l], gu, gl);
    double B_coeff = LASER_C * sigma / (n_idx * V_a);

    deriv[n_levels] = B_coeff * V_a * phi * Delta_N;
    deriv[n_levels] -= phi / tau_c;

    double tau_u = config->gain_medium.levels[u].lifetime;
    if (tau_u > 0.0) {
        deriv[n_levels] += 1.0e-6 * state[u] / tau_u;
    }

    double pump_rate = 0.0;
    if (nu_laser > 0.0) {
        pump_rate = config->cavity.pump_power * config->pump_coupling
                    * config->quantum_efficiency
                    / (LASER_H * nu_laser * V_a);
    }

    double W_stim = B_coeff * phi;
    deriv[u] -= W_stim * state[u];
    deriv[l] += W_stim * state[u];
    deriv[u] += pump_rate;

    for (int i = 0; i < n_levels; i++) {
        double tau_i = config->gain_medium.levels[i].lifetime;
        if (tau_i > 0.0 && state[i] > 0.0) {
            double decay_rate = state[i] / tau_i;
            deriv[i] -= decay_rate;
            if (i != 0) deriv[0] += decay_rate;
        }
    }
}

void rate_eq_rk4_step(double *state, int n_levels, double dt,
                      const LaserConfig *config)
{
    int n_vars = n_levels + 1;
    double *k1 = (double*)malloc(n_vars * sizeof(double));
    double *k2 = (double*)malloc(n_vars * sizeof(double));
    double *k3 = (double*)malloc(n_vars * sizeof(double));
    double *k4 = (double*)malloc(n_vars * sizeof(double));
    double *tmp = (double*)malloc(n_vars * sizeof(double));

    if (!k1 || !k2 || !k3 || !k4 || !tmp) {
        free(k1); free(k2); free(k3); free(k4); free(tmp);
        return;
    }

    rate_eq_derivative(0.0, state, k1, n_levels, config);
    for (int i = 0; i < n_vars; i++) tmp[i] = state[i] + 0.5*dt*k1[i];
    rate_eq_derivative(0.0, tmp, k2, n_levels, config);
    for (int i = 0; i < n_vars; i++) tmp[i] = state[i] + 0.5*dt*k2[i];
    rate_eq_derivative(0.0, tmp, k3, n_levels, config);
    for (int i = 0; i < n_vars; i++) tmp[i] = state[i] + dt*k3[i];
    rate_eq_derivative(0.0, tmp, k4, n_levels, config);

    for (int i = 0; i < n_vars; i++) {
        state[i] += dt*(k1[i] + 2.0*k2[i] + 2.0*k3[i] + k4[i])/6.0;
        if (state[i] < 0.0) state[i] = 0.0;
    }

    free(k1); free(k2); free(k3); free(k4); free(tmp);
}

int rate_eq_rk4_solve(double *state, int n_levels, double t0,
                      double t_end, double dt, const LaserConfig *config)
{
    if (dt <= 0.0 || t_end <= t0) return 0;
    int n_steps = (int)((t_end - t0) / dt);
    if (n_steps <= 0 || n_steps > 10000000) return 0;
    for (int s = 0; s < n_steps; s++) {
        rate_eq_rk4_step(state, n_levels, dt, config);
    }
    return n_steps;
}

int steady_state_populations(double *N, int n_levels,
                             const LaserConfig *config, double pump_rate)
{
    if (n_levels < 2 || !N || !config) return -1;
    if (config->gain_medium.num_transitions == 0) return -1;

    const AtomicTransition *tr = &config->gain_medium.transitions[0];
    int u = tr->upper_idx;
    int l = tr->lower_idx;
    double N_tot = config->gain_medium.doping_concentration;
    if (N_tot <= 0.0) return -1;

    double tau_u = config->gain_medium.levels[u].lifetime;
    if (tau_u <= 0.0) return -1;

    for (int i = 0; i < n_levels; i++) N[i] = 0.0;

    double N_u = pump_rate * tau_u * N_tot;
    if (N_u > N_tot) N_u = N_tot;
    if (N_u < 0.0) N_u = 0.0;
    N[u] = N_u;
    N[l] = 0.0;
    N[0] = N_tot - N_u;
    if (N[0] < 0.0) N[0] = 0.0;

    return 0;
}
