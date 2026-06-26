#ifndef NLO_CHI3_H
#define NLO_CHI3_H

#include "nlo_defs.h"

/*
 * nlo_chi3.h - Third-order nonlinear optical processes
 * Covers: Kerr effect, SPM, XPM, FWM, self-focusing, Z-scan, TPA
 * Course: MIT 8.07 S14, Boyd Ch.4, Agrawal Ch.2-5
 *
 * chi^(3) processes are four-wave mixing interactions:
 *   w4 = w1 + w2 + w3  or  w4 = w1 + w2 - w3  etc.
 * In centro-symmetric materials, chi^(2)=0 and chi^(3) dominates.
 * Kerr effect: n = n0 + n2*I (intensity-dependent refractive index)
 */

/*
 * === L1: Kerr Effect ===
 * Intensity-dependent refractive index: n = n0 + n2 * I
 * n2 in [cm^2/W] or [m^2/W] (SI), I in [W/cm^2]
 *
 * Physical origin:
 *   n2 [cm^2/W] = (12*pi^2 / (n0^2 * c)) * Re{chi^(3)_{xxxx}} * 1e4
 * Typical values: silica fiber n2 ~ 2.6e-16 cm^2/W
 *                  CS2 n2 ~ 3e-14 cm^2/W
 */

/* Kerr-modified refractive index */
double nlo_kerr_index(double n0, double n2_cm2_W, double I_wcm2);

/* Nonlinear phase shift from SPM: phi_NL = (2*pi/lambda) * n2 * I * L_eff */
double nlo_spm_phase_shift(double n2_cm2_W, double I_wcm2,
                            double lambda_nm, double L_eff_m);

/* Effective length including loss: L_eff = (1 - exp(-alpha*L)) / alpha */
double nlo_effective_length(double L_m, double alpha_per_m);

/*
 * === L2: Self-Phase Modulation (SPM) ===
 * Spectral broadening due to intensity-dependent phase
 * Maximum frequency chirp: delta_w_max = -d(phi_NL)/dt
 *
 * For Gaussian pulse I(t) = I0*exp(-t^2/tau^2):
 *   delta_w_max = (2*pi/lambda) * n2 * I0 * L_eff / tau
 */

/* SPM-induced maximum frequency shift for Gaussian pulse [rad/s] */
double nlo_spm_max_chirp(double n2_cm2_W, double I0_wcm2,
                          double lambda_nm, double L_eff_m,
                          double tau_fs);

/* SPM spectral broadening factor: delta_lambda/lambda */
double nlo_spm_spectral_broadening(double n2_cm2_W, double I0_wcm2,
                                    double lambda_nm, double L_eff_m,
                                    double tau_fs);

/*
 * === L2: Cross-Phase Modulation (XPM) ===
 * Nonlinear phase shift on probe due to pump
 * phi_XPM = 2 * (2*pi/lambda_probe) * n2 * I_pump * L_eff
 * The factor 2 arises from the permutation symmetry of chi^(3)
 */
double nlo_xpm_phase_shift(double n2_cm2_W, double I_pump_wcm2,
                            double lambda_probe_nm, double L_eff_m);

/*
 * === L2: Four-Wave Mixing (FWM) ===
 * Degenerate FWM: 2*w_pump -> w_signal + w_idler
 * Phase matching condition: Dk = 2*k_pump - k_signal - k_idler
 *   Dk = Dk_L + Dk_NL   (linear + nonlinear contributions)
 *
 * Linear phase mismatch for degenerate FWM in fiber:
 *   Dk_L = beta_2 * (w_signal - w_pump)^2
 *   where beta_2 is the GVD parameter [s^2/m]
 *
 * Nonlinear phase mismatch:
 *   Dk_NL = 2 * gamma * P_pump
 *   where gamma = (2*pi/lambda) * n2 / A_eff  [1/(W*m)]
 */

/* FWM linear phase mismatch */
double nlo_fwm_linear_dk(double beta2_s2_m, double w_s_pump, double w_s_signal);

/* Nonlinear coefficient: gamma = (2*pi/lambda) * n2 / A_eff */
double nlo_nonlinear_coefficient(double lambda_nm, double n2_m2_W,
                                  double A_eff_um2);

/* FWM conversion efficiency: eta = P_idler(L) / P_signal(0) */
double nlo_fwm_efficiency(double gamma, double P_pump_W,
                           double L_m, double Dk);

/* FWM signal gain: G_s = P_s(L) / P_s(0) */
double nlo_fwm_signal_gain(double gamma, double P_pump_W,
                            double L_m, double Dk);

/*
 * === L3: Self-Focusing and Critical Power ===
 * When n2 > 0, the Kerr lens can overcome diffraction
 * Critical power for self-focusing (Chiao et al. 1964):
 *   P_cr = alpha * lambda^2 / (4*pi*n0*n2)
 *   alpha = 1.8622 for Gaussian beam (lowest-order mode)
 */
double nlo_critical_power_self_focusing(double lambda_nm, double n0,
                                         double n2_cm2_W);

/*
 * Self-focusing distance for P > P_cr (Marburger 1975):
 *   z_sf = 0.367 * z_R / sqrt( [sqrt(P/P_cr) - 0.852]^2 - 0.0219 )
 */
double nlo_self_focusing_distance(double P_W, double P_cr_W,
                                   double z_R_mm);

/*
 * === L4: Z-scan Technique ===
 * Measures n2 and TPA coefficient
 *
 * Closed-aperture Z-scan transmittance (Sheik-Bahae et al. 1990):
 *   T(x, Dphi0) ~ 1 + 4*Dphi0*x / [(x^2+9)(x^2+1)]
 *   where x = z/z_R, Dphi0 = (2*pi/lambda)*n2*I0*L_eff
 */
double nlo_zscan_closed_aperture_T(double z_over_zR, double Dphi0);

/*
 * Open-aperture Z-scan transmittance (for TPA measurement):
 *   T(x) = sum_{m=0}^{inf} [-q0(x)]^m / (m+1)^(3/2)
 *   q0(x) = beta * I0 * L_eff / (1 + x^2)
 */
double nlo_zscan_open_aperture_T(double z_over_zR, double q0_peak);

/* Z-scan q0 parameter */
double nlo_zscan_q0(double z_over_zR, double beta_cm_GW, double I0_wcm2,
                     double L_eff_m);

/*
 * === L5: Two-Photon Absorption (TPA) ===
 * Intensity attenuation: dI/dz = -alpha*I - beta*I^2
 * where beta is the TPA coefficient [cm/GW]
 *
 * Transmittance through TPA medium:
 *   T = I(L)/I0 = 1 / [1 + beta*I0*L_eff]
 */
double nlo_tpa_transmittance(double beta_cm_GW, double I0_wcm2,
                              double L_eff_cm);

/*
 * Optical limiting: output intensity saturates
 * I_out = I_in / (1 + beta*I_in*L_eff)
 */
double nlo_optical_limiting_output(double I_in_wcm2, double beta_cm_GW,
                                    double L_eff_cm);

/*
 * === L8: Stimulated Raman Scattering (SRS) ===
 * Raman gain: g_R is the Raman gain coefficient [m/W]
 * SRS threshold power (Smith 1972):
 *   P_th = 16 * A_eff / (g_R * L_eff)
 */
double nlo_srs_threshold_power(double A_eff_m2, double g_R_m_W,
                                double L_eff_m);

/* Stimulated Brillouin Scattering (SBS) threshold */
double nlo_sbs_threshold_power(double A_eff_m2, double g_B_m_W,
                                double L_eff_m, double Dnu_B_MHz,
                                double Dnu_p_MHz);

#endif /* NLO_CHI3_H */
