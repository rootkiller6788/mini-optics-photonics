/* quantum_optomechanics.c - Optomechanics (L8 Advanced) */
/* Radiation pressure, sideband cooling, quantum cooperativity */
/* Ref: Aspelmeyer, Kippenberg, Marquardt, RMP 86, 1391 (2014) */
#include "quantum_optics.h"

/* Optomechanical cooling rate (resolved sideband regime).
 * In the weak coupling limit (g_om << kappa):
 * Gamma_cool = g_om^2 * kappa / ((kappa/2)^2 + (Delta + omega_m)^2)
 * Optimal for Delta = -omega_m (red sideband).
 * The cooling rate sets the minimum phonon occupation. */
double qo_optomech_cooling_rate(const QOOptomechanics *om) {
    if (!om) return 0.0;
    double Delta = om->omega_cav - 2.0*M_PI*QO_C / 1.064e-6; /* typical Nd:YAG */
    /* Red sideband detuning */
    double det = -om->omega_m;
    double k = om->kappa_cav;
    double g2 = om->g_om * om->g_om;
    double denom = (k*k/4.0) + (det + om->omega_m)*(det + om->omega_m);
    if (denom < 1e-30) return 0.0;
    return g2 * k / denom;
}

/* Red sideband cooling limit: minimum phonon occupation.
 * n_min = (kappa/(4*omega_m))^2 for resolved sideband (kappa << omega_m).
 * Ground state cooling (n_min < 1) requires kappa < omega_m. */
double qo_optomech_red_sideband_limit(const QOOptomechanics *om) {
    if (!om || om->omega_m <= 0.0) return 0.0;
    double ratio = om->kappa_cav / (4.0 * om->omega_m);
    double n_min = ratio * ratio;
    /* Add quantum backaction limit: n_min >= (kappa/(4*omega_m))^2 */
    double n_backaction = om->kappa_cav / (4.0 * om->omega_m);
    n_backaction *= n_backaction;
    /* Add thermal bath contribution */
    double T = 300.0; /* Room temperature */
    double n_th = QO_KB * T / (QO_HBAR * om->omega_m);
    double Gamma_cool = qo_optomech_cooling_rate(om);
    double n_final = (om->gamma_m * n_th + Gamma_cool * n_min) / (om->gamma_m + Gamma_cool);
    return n_final > n_min ? n_final : n_min;
}

/* Quantum cooperativity: C_q = 4*g_om^2 / (kappa * gamma_m).
 * C_q > 1 required for quantum effects (optomechanical entanglement,
 * squeezed light generation, quantum state transfer). */
double qo_optomech_quantum_cooperativity(const QOOptomechanics *om) {
    if (!om || om->kappa_cav <= 0.0 || om->gamma_m <= 0.0) return 0.0;
    return 4.0 * om->g_om * om->g_om / (om->kappa_cav * om->gamma_m);
}

/* Radiation pressure force: F_rad = 2*P*R/c for perfect reflector.
 * P: incident power [W], R: reflectivity (0 to 1).
 * This is the classical radiation pressure in an optical cavity. */
double qo_optomech_radiation_pressure_force(double power, double reflectivity) {
    return 2.0 * power * reflectivity / QO_C;
}

/* Shot noise limit for optomechanical displacement sensing.
 * S_x^shot(omega) = (hbar*kappa) / (4*P_detected)
 * Minimum displacement sensitivity limited by photon shot noise. */
double qo_optomech_shot_noise_limit(const QOOptomechanics *om) {
    if (!om || om->laser_power <= 0.0) return 0.0;
    /* For a cavity with coupling kappa_ex, detected power ~ P_in * kappa_ex/kappa */
    double P_detected = om->laser_power * 0.5; /* 50% detection efficiency */
    return QO_HBAR * om->kappa_cav / (4.0 * P_detected);
}

/* ================================================================
 * L8: Bloch-Siegert shift and higher-order effects
 * ================================================================ */

/* Bloch-Siegert shift: correction to resonance frequency due to
 * counter-rotating terms in Rabi Hamiltonian.
 * delta_BS = g^2 / (omega_a + omega_L)
 * This is a higher-order correction beyond the rotating wave approximation. */
double qo_bloch_siegert_shift(double omega_a, double omega_L, double g) {
    double denom = omega_a + omega_L;
    if (denom < 1e-30) return 0.0;
    return g * g / denom;
}

/* AC Stark shift (light shift): energy shift of atomic levels due to
 * off-resonant driving field.
 * delta_AC = g^2 / Delta, where Delta = omega_L - omega_a. */
double qo_ac_stark_shift(double omega_a, double omega_L, double g) {
    double Delta = omega_L - omega_a;
    if (fabs(Delta) < 1e-30) return 0.0;
    return g * g / Delta;
}

/* Dynamical Lamb shift: cavity-induced shift of atomic transition
 * due to vacuum field modifications.
 * delta_Lamb ~ g^2 * Delta / (Delta^2 + kappa^2/4) */
double qo_dynamical_lamb_shift(const QOJCSystem *jc) {
    if (!jc) return 0.0;
    double g = jc->cavity.g_coupling;
    double D = jc->detuning;
    double k = jc->cavity.kappa;
    double denom = D*D + k*k/4.0;
    if (denom < 1e-30) return 0.0;
    return g * g * D / denom;
}

/* ================================================================
 * L9 Research Frontiers: Quantum repeaters, boson sampling, GKP codes
 * ================================================================ */

/* Quantum repeater rate scaling with distance.
 * Rate ~ exp(-L/L_att) * (p_swap * p_purify)^N
 * L_att = attenuation length ~ 22 km for standard fiber (0.2 dB/km).
 * N = number of repeater nodes. */
double qo_repeater_rate_loss(double distance_km, double attenuation_dB_per_km,
                              double swap_success_prob, double purification_prob) {
    double L_att = 4.34 / attenuation_dB_per_km; /* attenuation length [km] */
    double n_segments = distance_km / L_att;
    if (n_segments < 1.0) n_segments = 1.0;
    double prob_per_segment = swap_success_prob * purification_prob;
    return exp(-distance_km / L_att) * pow(prob_per_segment, n_segments);
}

/* Boson sampling complexity: number of possible output configurations.
 * For n photons in m modes: C(n+m-1, n) configurations.
 * For m = n^2, this scales super-exponentially, demonstrating
 * quantum computational advantage. */
double qo_boson_sampling_complexity(int n_photons, int m_modes) {
    /* Stirling approximation for binomial coefficient C(n+m-1, n) */
    if (n_photons <= 0 || m_modes <= 0) return 1.0;
    double N = (double)(n_photons + m_modes - 1);
    double ln_C = qo_factorial_ln(n_photons + m_modes - 1)
                 - qo_factorial_ln(n_photons)
                 - qo_factorial_ln(m_modes - 1);
    return exp(ln_C);
}

/* GKP (Gottesman-Kitaev-Preskill) code threshold.
 * Squeezing required for fault-tolerant quantum computation with bosonic codes.
 * Threshold ~ 10 dB squeezing for error correction. */
double qo_gkp_code_threshold(double squeezing_dB) {
    /* GKP error probability scaling with squeezing:
     * p_error ~ exp(-pi * Delta^2) where Delta = 10^(-squeezing_dB/20) */
    double Delta = pow(10.0, -squeezing_dB / 20.0);
    double p_error = exp(-M_PI * Delta * Delta);
    /* Return logical error rate after GKP correction */
    return p_error * p_error; /* Quadratic suppression */
}
