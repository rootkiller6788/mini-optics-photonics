/**
 * @file fiber_amplifier.c
 * @brief Erbium-doped fiber amplifier (EDFA) model, Raman amplifier.
 *
 * Knowledge Points:
 *   L1: EDFA_small_signal_gain_dB   - Small-signal gain
 *   L1: EDFA_noise_figure_dB        - Noise figure from n_sp
 *   L2: population_inversion_factor - N2/(N1+N2) ratio
 *   L2: spontaneous_emission_factor - n_sp = N2/(N2-N1)
 *   L4: gain_cross_section          - McCumber theory
 *   L5: EDFA_giles_model            - Giles propagation model
 *   L5: EDFA_saturated_gain_dB      - Gain saturation
 *   L1: Raman_amplifier_gain_dB     - Raman gain
 *   L2: Raman_noise_figure_dB       - Raman NF
 *   L7: link_budget_OSNR_dBm        - OSNR link budget
 *   L7: ASE_limited_reach_km        - Maximum reach from ASE
 *
 * Reference: C. R. Giles & E. Desurvire, J. Lightwave Technol. 9, 271 (1991)
 *            E. Desurvire, "Erbium-Doped Fiber Amplifiers" (1994)
 */

#include "fiber_amplifier.h"
#include <math.h>
#include <stdio.h>

/* ?? L2: Population Inversion Factor ??????????????????????????????????? */
/**
 * n_sp = N_2 / (N_2 - N_1)
 *
 * For a two-level system (Er^{3+} at 980 nm pumping approximates this),
 * N_1 + N_2 = N_total (total Er concentration).
 *
 * Complete inversion (N_1 ? 0, N_2 ? N_total): n_sp ? 1 (quantum limit)
 * No inversion (N_2 < N_1): n_sp > 1, eventually diverges.
 *
 * The minimum noise figure is NF_min = 2 * n_sp = 3 dB (quantum limit).
 *
 * Complexity: O(1)
 */
double population_inversion_factor(double N2, double N_total) {
    if (N_total <= 0.0 || N2 <= 0.5 * N_total) return 2.0; /* transparency */
    /* n_sp = N2 / (N2 - N1) = N2 / (2*N2 - N_total) */
    double denominator = 2.0 * N2 - N_total;
    if (denominator < 1e-30) return 100.0;
    return N2 / denominator;
}

/* ?? L4: Gain Cross-Section (McCumber) ????????????????????????????????? */
/**
 * McCumber theory relates absorption and emission cross-sections:
 *   ?_e(?) = ?_a(?) * exp( (h*c/k_B*T) * (1/?_0 - 1/?) )
 *
 * where ?_0 is the wavelength where ?_e = ?_a (for Er: ~1530 nm).
 *
 * Simplified Gaussian model:
 *   ?(?) = ?_peak * exp(-(?-?_peak)^2 / (2*??^2))
 *
 * Complexity: O(1)
 */
double gain_cross_section(double lambda, double lambda_peak,
                           double sigma_peak, double Delta_lambda) {
    double diff = lambda - lambda_peak;
    return sigma_peak * exp(-diff * diff / (2.0 * Delta_lambda * Delta_lambda));
}

/* ?? L1: EDFA Small-Signal Gain ???????????????????????????????????????? */
/**
 * G_ss (dB) = (g*_s - ?_s) * L * ?N2/N_total?
 *
 * Where g*_s is the small-signal gain coefficient (dB/m, fully inverted)
 * and ?_s is the absorption coefficient (dB/m, unpumped).
 *
 * The average inversion ?N2/N_total? depends on pump and signal powers
 * along the fiber.
 *
 * Complexity: O(1)
 */
double EDFA_small_signal_gain_dB(double g_star, double alpha,
                                  double L_m, double N2_avg) {
    return (g_star - alpha) * L_m * N2_avg;
}

/* ?? L5: EDFA Giles Model ?????????????????????????????????????????????? */
/**
 * Solves the simplified Giles model for a single-channel EDFA:
 *
 *   dP_s/dz = (?_s + g*_s) * (N2/N_t) * P_s - ?_s * P_s + 2*g*_s*(N2/N_t)*h?_s*??
 *   dP_p/dz = -?_p * (1 - N2/N_t) * P_p  (or with g* for 1480 nm pumping)
 *
 * Analytical solution for the unsaturated regime (P_s << P_sat):
 *   G_dB = (?_s + g*_s) * L * ?n_2? - ?_s * L
 *
 * where ?n_2? is the average fractional inversion.
 *
 * Saturated regime uses the implicit equation.
 *
 * Complexity: O(1) ? analytical model
 */
EDFAResult EDFA_giles_model(const EDFAParams *params) {
    EDFAResult result;
    double L = params->L;

    /* Average inversion estimated from pump absorption
     * For 980 nm pumping (complete inversion possible):
     *   n_2_avg ? 1 - exp(-?_p * L) / (?_p * L)  (simplified)
     */
    double pump_abs_length = params->alpha_p * L;
    double n2_avg;
    if (pump_abs_length > 0.01) {
        n2_avg = 1.0 - exp(-pump_abs_length * 0.693) / pump_abs_length;
        if (n2_avg > 1.0) n2_avg = 1.0;
        if (n2_avg < 0.0) n2_avg = 0.0;
    } else {
        n2_avg = 0.3; /* weakly pumped */
    }

    /* Unsaturated gain coefficient */
    double g_net = (params->g_star_s + params->alpha_s) * n2_avg - params->alpha_s;

    /* Account for gain saturation */
    double P_sat = 1.0 / params->zeta; /* saturation power in mW */
    double P_in = params->P_signal_in;
    double G_linear = exp(g_net * L);

    /* Implicit gain saturation equation:
     *   G = G_0 * exp(-(G-1)*P_in/P_sat)   (output saturation model)
     * Solve iteratively
     */
    double G = G_linear;
    for (int iter = 0; iter < 20; iter++) {
        double G_prev = G;
        G = G_linear * exp(-(G - 1.0) * P_in / P_sat);
        if (fabs(G - G_prev) < 1e-6) break;
    }
    if (G < 1.0) G = 1.0;

    result.P_signal_out = P_in * G;
    result.gain_dB = 10.0 * log10(G);

    /* Residual pump (simplified) */
    double pump_absorbed_frac = n2_avg;
    result.P_pump_out = params->P_pump_in * (1.0 - pump_absorbed_frac * 0.9);
    if (result.P_pump_out < 0.0) result.P_pump_out = 0.0;

    /* ASE power (simplified, forward only)
     * P_ASE ? 2 * n_sp * (G-1) * h? * ??
     */
    double n_sp = (n2_avg > 0.5) ? n2_avg / (2.0 * n2_avg - 1.0) : 2.0;
    double h_nu = params->h_planck * params->nu_s;
    result.P_ASE_forward = 2.0 * n_sp * (G - 1.0) * h_nu * params->Delta_nu * 1e3; /* mW */
    result.P_ASE_backward = result.P_ASE_forward * 0.5; /* backward is smaller */

    /* Noise figure */
    result.noise_figure = 10.0 * log10(2.0 * n_sp);
    if (G <= 1.0) result.noise_figure = 10.0;

    /* Saturation output power */
    result.saturation_power_out = P_sat * log(2.0);

    return result;
}

/* ?? L1: EDFA Noise Figure ???????????????????????????????????????????? */
/**
 * NF [dB] = 10 * log10(2 * n_sp)
 *
 * The quantum limit is 3 dB (n_sp = 1, complete inversion).
 * Practical EDFAs achieve NF ? 4-6 dB.
 *
 * Complexity: O(1)
 */
double EDFA_noise_figure_dB(double n_sp) {
    if (n_sp < 1.0) n_sp = 1.0;
    return 10.0 * log10(2.0 * n_sp);
}

/* ?? L2: Spontaneous Emission Factor ??????????????????????????????????? */
double spontaneous_emission_factor(double N2, double N1,
                                    double sigma_e, double sigma_a) {
    (void)sigma_e; (void)sigma_a;
    double denominator = sigma_e * N2 - sigma_a * N1;
    if (fabs(denominator) < 1e-30) return 100.0;
    return sigma_e * N2 / denominator;
}

/* ?? L5: EDFA Saturated Gain ??????????????????????????????????????????? */
/**
 * Saturated amplifier gain model:
 *
 *   G = G_0 / (1 + P_in / P_sat_in)  (input saturation)
 *
 * or more accurately:
 *   G = 1 + (G_0 - 1) * P_sat_out / P_out
 *
 * This uses the simple input-saturation form.
 *
 * Complexity: O(1)
 */
double EDFA_saturated_gain_dB(double G0_dB, double P_in_mW, double P_sat_mW) {
    double G0_linear = pow(10.0, G0_dB / 10.0);
    double G_sat_linear = G0_linear / (1.0 + P_in_mW / P_sat_mW);
    if (G_sat_linear < 1.0) G_sat_linear = 1.0;
    return 10.0 * log10(G_sat_linear);
}

/* ?? L1: Raman Amplifier Gain ?????????????????????????????????????????? */
/**
 * On-off Raman gain:
 *   G_R (dB) = 4.34 * g_R * P_pump * L_eff / A_eff
 *
 * where g_R ? 1e-13 / ? [m/W] is the Raman gain coefficient.
 *
 * For distributed Raman amplification, this provides gain across the
 * entire transmission fiber.
 *
 * Complexity: O(1)
 */
double Raman_amplifier_gain_dB(double g_R, double P_pump_W,
                                double A_eff, double L_eff) {
    if (A_eff <= 0.0) return 0.0;
    double G_linear = g_R * P_pump_W * L_eff / A_eff;
    return 4.34 * G_linear; /* convert to dB */
}

/* ?? L2: Raman Amplifier Noise Figure ?????????????????????????????????? */
/**
 * Equivalent noise figure for a distributed Raman amplifier:
 *
 *   NF_Raman ? 1 + (k_B * T / (h * ?_s)) * (1/G)
 *
 * At room temperature, the thermal contribution is negligible at optical
 * frequencies. The quantum-limited NF approaches 0 dB (unlike EDFA's 3 dB)
 * because Raman gain is essentially "cold" (no population inversion needed).
 *
 * Complexity: O(1)
 */
double Raman_noise_figure_dB(double G_dB, double T_K,
                               double h, double nu_s) {
    double G_linear = pow(10.0, G_dB / 10.0);
    double thermal_noise = 1.380649e-23 * T_K / (h * nu_s);
    double NF_linear = 1.0 + thermal_noise / G_linear;
    return 10.0 * log10(NF_linear);
}

/* ?? L7: Link Budget OSNR ?????????????????????????????????????????????? */
/**
 * OSNR after one amplifier span:
 *
 *   OSNR [dB] = P_signal [dBm] - NF [dB] - 10*log10(h*?*B) + 30
 *
 * where B is the optical bandwidth (typically 0.1 nm ? 12.5 GHz),
 * and the +30 converts dBm to dB scale:
 *   10*log10(h*?*B) in dBm.
 *
 * Example: h*? ? 0.8 eV = 1.28e-19 J at 1550 nm
 *          B = 12.5 GHz ? h*?*B ? 1.6e-9 mW ? 10*log10(1.6e-9) ? -58 dBm
 *          P_sig = 0 dBm, NF = 5 dB ? OSNR ? 0 - 5 + 58 = 53 dB
 *
 * Complexity: O(1)
 */
double link_budget_OSNR_dBm(double P_signal_dBm, double NF_dB,
                             double h, double nu, double BW_Hz) {
    double noise_reference_dBm = 10.0 * log10(h * nu * BW_Hz * 1000.0);
    return P_signal_dBm - NF_dB - noise_reference_dBm + 30.0;
}

/* ?? L7: ASE-Limited Maximum Reach ????????????????????????????????????? */
/**
 * Maximum reach limited by accumulated ASE noise:
 *
 * Required OSNR at receiver: OSNR_req [dB]
 * OSNR at receiver = P_out [dBm] - NF [dB] - 10*log10(N_spans) - 58 [dBm/0.1nm]
 *
 * Solving for N_spans:
 *   N_spans = 10^((P_out - NF - OSNR_req - 58) / 10)
 *
 * Reach = N_spans * span_length
 *
 * Complexity: O(1)
 */
double ASE_limited_reach_km(int N_spans, double span_loss_dB,
                             double G_dB, double NF_dB,
                             double OSNR_threshold_dB) {
    (void)G_dB;
    (void)N_spans;
    /* Per-span OSNR: OSNR_span = P_out - NF - 58 (dB)
     * After N spans: OSNR = OSNR_span - 10*log10(N)
     * N_max where OSNR = OSNR_threshold:
     * N_max = 10^((OSNR_span - OSNR_threshold) / 10)
     */

    /* Assume launch power = 0 dBm for simplicity */
    double P_launch_dBm = 0.0;
    double OSNR_span = P_launch_dBm - span_loss_dB - NF_dB - (-58.0); /* ref level */

    double N_max = pow(10.0, (OSNR_span - OSNR_threshold_dB) / 10.0);
    if (N_max < 1.0) N_max = 1.0;

    /* Span length is encoded in span_loss_dB (e.g., 100 km ? ~20 dB) */
    double span_length_km = span_loss_dB / 0.2; /* assume 0.2 dB/km */
    return N_max * span_length_km;
}
