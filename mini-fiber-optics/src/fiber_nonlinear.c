/**
 * @file fiber_nonlinear.c
 * @brief Nonlinear fiber optics: Kerr effect, SPM, XPM, FWM, SRS, SBS,
 *        soliton dynamics, supercontinuum.
 *
 * Knowledge Points:
 *   L1: nonlinear_coefficient       - ? = (2?/?)*(n2/A_eff)
 *   L1: effective_area_gaussian     - A_eff from Gaussian spot size
 *   L1: nonlinear_length            - L_NL = 1/(?*P_0)
 *   L1: effective_length            - L_eff = (1-e^{-?L})/?
 *   L2: SPM_phase_shift             - ?_NL = ?*P_0*L_eff
 *   L2: SPM_max_chirp               - SPM-induced frequency chirp
 *   L2: SPM_spectral_broadening     - ??_SPM ~ ?_max * ??_initial
 *   L2: XPM_phase_shift             - Cross-phase modulation
 *   L2: FWM_phase_mismatch          - Four-wave mixing ?k
 *   L2: FWM_gain                    - Parametric gain
 *   L2: MI_gain                     - Modulation instability gain
 *   L2: Raman_gain_peak, Raman_threshold_power
 *   L2: Brillouin_gain_peak, Brillouin_threshold_power
 *   L6: soliton_order               - N^2 = L_D/L_NL
 *   L6: fundamental_soliton_power   - P_0 for N=1 soliton
 *   L6: soliton_period              - z_0 = ?*L_D/2
 *   L8: Raman_frequency_shift_rate  - Soliton self-frequency shift
 *   L8: supercontinuum_bandwidth_estimate
 *
 * Reference: G. P. Agrawal, "Nonlinear Fiber Optics", 6th ed. (2019)
 */

#include "fiber_nonlinear.h"
#include <math.h>

/* ?? L1: Nonlinear Coefficient ????????????????????????????????????????? */
/**
 * Theorem: ? = (2? * n2) / (? * A_eff)
 *
 * The nonlinear coefficient ? quantifies the strength of the Kerr effect
 * in an optical fiber. n2 is the nonlinear refractive index (Kerr
 * coefficient), and A_eff is the effective mode area.
 *
 * For standard SMF: n2 ? 2.6e-20 m^2/W, A_eff ? 80 ?m^2
 *   ? ? ? 1.1 W^{-1} km^{-1} at 1550 nm
 *
 * Complexity: O(1)
 */
double nonlinear_coefficient(double n2, double wavelength, double A_eff) {
    if (A_eff <= 0.0) return 0.0;
    return (2.0 * FIBER_PI * n2) / (wavelength * A_eff);
}

/* ?? L1: Effective Mode Area (Gaussian) ???????????????????????????????? */
/**
 * For a Gaussian beam: A_eff = ? * w_0^2
 * w_0 = spot size (1/e field radius), so the intensity 1/e^2 radius is
 * w_0 (field) ? A_eff accounts for the integral of the intensity profile.
 *
 * More precisely: A_eff = (?|E|^2 dA)^2 / ?|E|^4 dA = 2? * w_0^2 (for Gaussian)
 *
 * Complexity: O(1)
 */
double effective_area_gaussian(double spot_size) {
    /* For Gaussian: A_eff = ? * w^2  (where w is the 1/e field radius)
     * The Petermann convention uses 2?*?|E|^2 r dr etc. For a Gaussian
     * |E|^2 ? exp(-2r^2/w^2), we get A_eff = ? * w^2 */
    return FIBER_PI * spot_size * spot_size;
}

/* ?? L1: Nonlinear Length ?????????????????????????????????????????????? */
double nonlinear_length(double gamma, double P_0) {
    if (gamma <= 0.0 || P_0 <= 0.0) return 1e300;
    return 1.0 / (gamma * P_0);
}

/* ?? L1: Effective Length ?????????????????????????????????????????????? */
/**
 * Effective length accounting for fiber loss:
 *   L_eff = (1 - exp(-? * L)) / ?
 *
 * For ? ? 0: L_eff ? L (lossless limit)
 * For ?L >> 1: L_eff ? 1/? (asymptotic limit: only first ~1/? km matter)
 *
 * Complexity: O(1)
 */
double effective_length(double alpha, double L) {
    if (alpha <= 0.0) return L;
    return (1.0 - exp(-alpha * L)) / alpha;
}

/* ?? L2: SPM Nonlinear Phase Shift ????????????????????????????????????? */
/**
 * ?_NL = ? * P_0 * L_eff
 *
 * SPM induces a time-dependent phase shift proportional to the pulse
 * intensity envelope. This leads to spectral broadening.
 *
 * Maximum phase shift occurs at the pulse peak.
 * Complexity: O(1)
 */
double SPM_phase_shift(double gamma, double P_0, double L_eff) {
    return gamma * P_0 * L_eff;
}

/* ?? L2: SPM Maximum Chirp ????????????????????????????????????????????? */
/**
 * ??_max ? ?_max / T_0  for Gaussian pulses
 *
 * The SPM-induced frequency chirp is proportional to the derivative of
 * the intensity profile, leading to a characteristic S-broadened spectrum
 * with oscillatory features for large ?_max.
 *
 * Complexity: O(1)
 */
double SPM_max_chirp(double gamma, double P_0, double L_eff, double T_0) {
    if (T_0 <= 0.0) return 0.0;
    double phi_max = SPM_phase_shift(gamma, P_0, L_eff);
    return phi_max / T_0;
}

/* ?? L2: SPM Spectral Broadening Factor ???????????????????????????????? */
/**
 * For ?_max >> 1, the number of spectral peaks is approximately ?_max / ?,
 * and the total spectral width scales roughly as ??_SPM ? ?_max * ??_0.
 *
 * This factor gives the ratio of broadened to transform-limited width.
 * Complexity: O(1)
 */
double SPM_spectral_broadening(double phi_max) {
    if (phi_max < 1.0) return 1.0;
    return 1.0 + 0.86 * phi_max; /* empirical fit */
}

/* ?? L2: XPM Phase Shift ??????????????????????????????????????????????? */
/**
 * Cross-phase modulation: a pump pulse at ?_1 induces a phase shift on a
 * probe pulse at ?_2:
 *
 *   ?_XPM = 2 * ? * P_pump * L_eff  (parallel polarizations)
 *   ?_XPM = (2/3) * ? * P_pump * L_eff  (orthogonal)
 *
 * The factor 2 (or 2/3) comes from the ?^(3) tensor symmetry
 * (b = 2 for parallel, b = 2/3 for orthogonal).
 *
 * @param polarization_factor  2 for parallel, 2/3 for orthogonal
 * Complexity: O(1)
 */
double XPM_phase_shift(double gamma, double P_pump, double L_eff,
                       int polarization_factor) {
    double factor = (polarization_factor == 0) ? (2.0 / 3.0) : 2.0;
    return factor * gamma * P_pump * L_eff;
}

/* ?? L2: FWM Phase Mismatch ???????????????????????????????????????????? */
/**
 * Four-wave mixing: 2?_1 ? ?_3 + ?_4 (degenerate case)
 *
 * Linear phase mismatch: ?k_L = ?(?_3) + ?(?_4) - 2?(?_1)
 *   ? ?2 * (??)^2  (to second order in ??)
 *
 * Nonlinear contribution: ?k_NL = 2? * P_0
 *
 * Total mismatch: ?k = ?k_L + ?k_NL = ?2*??^2 + 2?*P_0
 *
 * Phase matching (?k = 0) is possible in anomalous dispersion (?2 < 0).
 *
 * Complexity: O(1)
 */
double FWM_phase_mismatch(double beta2, double delta_omega,
                          double gamma, double P_0) {
    return beta2 * delta_omega * delta_omega + 2.0 * gamma * P_0;
}

/* ?? L2: FWM Gain Coefficient ?????????????????????????????????????????? */
/**
 * Parametric gain: g = sqrt((?*P_0)^2 - (?k/2)^2)
 *
 * Maximum gain g_max = ? * P_0 occurs at ?k = -2?*P_0 (perfect phase
 * matching in anomalous dispersion).
 *
 * Complexity: O(1)
 */
double FWM_gain(double gamma_P0, double delta_k) {
    double g_sq = gamma_P0 * gamma_P0 - (delta_k / 2.0) * (delta_k / 2.0);
    if (g_sq <= 0.0) return 0.0;
    return sqrt(g_sq);
}

/* ?? L2: Modulation Instability Gain ??????????????????????????????????? */
/**
 * MI gain (for CW or quasi-CW pump in anomalous dispersion):
 *
 *   g_MI(?) = |?2 ?| * sqrt(?_c^2 - ?^2)
 *   where ?_c^2 = 4?*P_0 / |?2|
 *
 * The peak gain g_max = 2?*P_0 occurs at ? = ?_c/?2.
 *
 * Complexity: O(1)
 */
double MI_gain(double beta2, double omega, double gamma, double P_0) {
    if (beta2 >= 0.0) return 0.0; /* only in anomalous dispersion */
    double omega_c_sq = 4.0 * gamma * P_0 / fabs(beta2);
    double omega_sq = omega * omega;
    if (omega_sq >= omega_c_sq) return 0.0;
    return fabs(beta2) * omega * sqrt(omega_c_sq - omega_sq);
}

/* ?? L2: Raman Gain Peak ??????????????????????????????????????????????? */
/**
 * Peak Raman gain coefficient for fused silica:
 *   g_R ? 1e-13 m/W at ? = 1 ?m, scaling ~ 1/?
 *
 * At 1.55 ?m: g_R ? 6.5e-14 m/W
 *
 * Complexity: O(1)
 */
double Raman_gain_peak(double wavelength_um) {
    return 1.0e-13 / wavelength_um;
}

/* ?? L2: Raman Threshold Power ????????????????????????????????????????? */
/**
 * Raman threshold (approximate, CW):
 *   P_th ? 16 * A_eff / (g_R * L_eff)
 *
 * Above this pump power, stimulated Raman scattering rapidly transfers
 * pump energy to the Stokes wave.
 *
 * Complexity: O(1)
 */
double Raman_threshold_power(double A_eff, double g_R, double L_eff) {
    if (g_R <= 0.0 || L_eff <= 0.0) return 1e300;
    return 16.0 * A_eff / (g_R * L_eff);
}

/* ?? L2: Brillouin Gain Peak ??????????????????????????????????????????? */
/**
 * Peak Brillouin gain: g_B ? 5e-11 m/W (silica, narrowband pump).
 * The Brillouin linewidth ??_B ? 20-100 MHz (depends on doping).
 *
 * Complexity: O(1)
 */
double Brillouin_gain_peak(double wavelength_um) {
    return 5.0e-11 / wavelength_um;
}

/* ?? L2: Brillouin Threshold Power ????????????????????????????????????? */
/**
 * SBS threshold:
 *   P_th ? 21 * A_eff * (??_p + ??_B) / (g_B * L_eff * ??_B)
 *
 * where ??_p is the pump linewidth and ??_B is the Brillouin linewidth.
 * For a narrow-line pump (??_p << ??_B), this simplifies to:
 *   P_th ? 21 * A_eff / (g_B * L_eff)
 *
 * SBS has a much lower threshold than SRS for narrow-line sources,
 * making it a key limitation in long-haul optical communications.
 *
 * Complexity: O(1)
 */
double Brillouin_threshold_power(double A_eff, double g_B, double L_eff,
                                  double delta_nu_B, double delta_nu_p) {
    if (g_B <= 0.0 || L_eff <= 0.0 || delta_nu_B <= 0.0) return 1e300;
    double ratio = (delta_nu_p + delta_nu_B) / delta_nu_B;
    return 21.0 * A_eff * ratio / (g_B * L_eff);
}

/* ?? L6: Soliton Order ????????????????????????????????????????????????? */
/**
 * N^2 = L_D / L_NL = (? * P_0 * T_0^2) / |?2|
 *
 * N = 1: fundamental soliton (shape-invariant propagation)
 * N = 2,3,...: higher-order solitons (periodic evolution, soliton period z_0)
 *
 * Complexity: O(1)
 */
double soliton_order(double L_D, double L_NL) {
    if (L_NL <= 0.0) return 1e300;
    return sqrt(L_D / L_NL);
}

/* ?? L6: Fundamental Soliton Peak Power ???????????????????????????????? */
/**
 * Setting N = 1: P_0 = |?2| / (? * T_0^2)
 *
 * For a 1-ps soliton in standard SMF (?2 ? -20 ps^2/km, ? ? 1.1 W^{-1}km^{-1}):
 *   P_0 ? 20 / (1.1 * 1) ? 18 W
 *
 * Complexity: O(1)
 */
double fundamental_soliton_power(double beta2, double gamma, double T_0) {
    if (gamma <= 0.0 || T_0 <= 0.0) return 1e300;
    return fabs(beta2) / (gamma * T_0 * T_0);
}

/* ?? L6: Soliton Period ???????????????????????????????????????????????? */
/**
 * z_0 = (?/2) * L_D = (?/2) * (T_0^2 / |?2|)
 *
 * The soliton period is the distance over which higher-order solitons
 * (N > 1) recover their initial shape. For the fundamental soliton
 * (N = 1), the pulse shape is invariant along the entire fiber.
 *
 * Complexity: O(1)
 */
double soliton_period(double T_0, double beta2) {
    return (FIBER_PI / 2.0) * T_0 * T_0 / fabs(beta2);
}

/* ?? L8: Raman Self-Frequency Shift Rate ??????????????????????????????? */
/**
 * The Raman-induced frequency shift (RIFS) causes solitons to continuously
 * shift to longer wavelengths:
 *
 *   d?_R / dz ? - (8 * T_R * |?2|) / (15 * ? * T_0^4)   (per unit length)
 *
 * or in approximate form:
 *   ?? ? - C_R * z / T_0^4   where C_R incorporates ?2, T_R
 *
 * T_R ? 3 fs for fused silica (first moment of the Raman response).
 *
 * Complexity: O(1)
 */
double Raman_frequency_shift_rate(double T_0, double tau_R) {
    if (T_0 <= 0.0) return 0.0;
    return -(8.0 * tau_R) / (15.0 * FIBER_PI * T_0 * T_0 * T_0 * T_0);
}

/* ?? L8: Supercontinuum Bandwidth Estimate ????????????????????????????? */
/**
 * Approximate 20-dB bandwidth of a supercontinuum:
 *
 *   ?? ? ?_c * sqrt(? * P_0 * L / |?2|)  (for anomalous dispersion pumping)
 *
 * More accurate models require full NLSE simulation including higher-order
 * dispersion and Raman effects.
 *
 * Complexity: O(1)
 */
double supercontinuum_bandwidth_estimate(double gamma, double P_0,
                                          double L, double beta2) {
    if (fabs(beta2) < 1e-30) return 0.0;
    return sqrt(gamma * P_0 * L / fabs(beta2));
}
