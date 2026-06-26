#ifndef NLO_PHASE_H
#define NLO_PHASE_H

#include "nlo_defs.h"

/*
 * nlo_phase.h - Phase matching techniques for nonlinear optics
 * Course: MIT 8.07, Boyd Ch.2, Sutherland Ch.2
 *
 * Efficient frequency conversion requires phase matching: Dk = 0
 * Methods: birefringent phase matching (BPM), quasi-phase matching (QPM)
 * Dk = k_out - sum(k_in)
 */

/* === Phase matching types === */
#define NLO_PM_TYPE_I    0  /* o + o -> e  (Type I, negative uniaxial) */
#define NLO_PM_TYPE_II   1  /* o + e -> e  (Type II, negative uniaxial) */

/*
 * L2: Phase mismatch calculation
 * For SHG: Dk = k(2w) - 2*k(w) = (4*pi/lambda_w) * [n(2w) - n(w)]
 */
double nlo_phase_mismatch_shg(double lambda_nm, double n_fund, double n_shg);

/*
 * For SFG: Dk = k3 - k1 - k2
 */
double nlo_phase_mismatch_sfg(double lambda1_nm, double lambda2_nm, double lambda3_nm,
                               double n1, double n2, double n3);

/*
 * General phase mismatch for 3-wave mixing: Dk = k_out - k_in1 - k_in2
 */
double nlo_phase_mismatch_3wave(double k_out, double k_in1, double k_in2);

/*
 * Check if phase matching is achieved (within tolerance)
 */
int nlo_is_phase_matched(double Dk, double L_m, double tolerance);

/*
 * L2: Birefringent Phase Matching (BPM)
 *
 * Uses crystal birefringence to compensate dispersion.
 * Negative uniaxial (n_e < n_o): Type I: o+o->e, Type II: o+e->e
 * Positive uniaxial (n_e > n_o): Type I: e+e->o, Type II: e+o->o
 */

/*
 * Phase matching angle theta_pm for Type I SHG in negative uniaxial:
 * n_o(w)^2 = n_e(2w, theta_pm)^2
 *
 * cos^2(theta_pm) = [(n_o(w))^{-2} - (n_o(2w))^{-2}] /
 *                    [(n_e(2w))^{-2} - (n_o(2w))^{-2}]
 *
 * Returns theta_pm in radians, or -1 if no solution exists
 */
double nlo_pm_angle_typeI_neg_uniaxial(double n_o_w, double n_o_2w,
                                        double n_e_2w);

/*
 * Phase matching angle for Type II in negative uniaxial
 */
double nlo_pm_angle_typeII_neg_uniaxial(double n_o_w, double n_e_w,
                                         double n_o_2w, double n_e_2w);

/*
 * Compute phase matching angle for general SHG
 * @param n_fast_fund  Fast axis index at fundamental
 * @param n_slow_fund  Slow axis index at fundamental
 * @param n_fast_shg   Fast axis index at SHG
 * @param n_slow_shg   Slow axis index at SHG
 * @param pm_type      0=Type I, 1=Type II
 * @param uniaxial_sign +1=positive, -1=negative
 * @return theta_pm [rad], -1 if no solution
 */
double nlo_pm_angle_shg(double n_fast_fund, double n_slow_fund,
                         double n_fast_shg, double n_slow_shg,
                         int pm_type, int uniaxial_sign);

/*
 * Walk-off angle (Poynting vector walk-off) for extraordinary beam
 * tan(rho) = -(1/n_e) * dn_e/dtheta at theta_pm
 * rho = arctan[ (n_e^2 - n_o^2)/(2*n_e^2*n_o^2) * sin(2*theta_pm) * n_e(theta_pm)^2 ]
 */
double nlo_walkoff_angle(double n_o, double n_e, double theta_pm);

/*
 * L3: Acceptance bandwidths
 * Limited phase matching range due to spectral, angular, or thermal spread
 */

/*
 * Spectral acceptance bandwidth (FWHM) for SHG
 * Dlambda_FWHM [nm] = 0.4429 * lambda / [L * |dn/dlambda(at w) - dn/dlambda(at 2w)|]
 *
 * @return Dlambda_FWHM in nm
 */
double nlo_spectral_acceptance_shg(double lambda_nm, double L_mm,
                                    double dndl_fund, double dndl_shg);

/*
 * Angular acceptance bandwidth (FWHM internal angle) for SHG
 * Dtheta_FWHM [rad] ~ 2*pi / (L * |dk/dtheta|)
 */
double nlo_angular_acceptance_shg(double lambda_nm, double L_mm,
                                   double n_o_w, double n_e_w,
                                   double n_o_2w, double n_e_2w,
                                   double theta_pm, int pm_type);

/*
 * Thermal acceptance bandwidth (FWHM) for SHG
 * DT_FWHM [K] ~ 2*pi / (L * |dk/dT|)
 */
double nlo_thermal_acceptance_shg(double L_mm, double dk_dT);

/*
 * L4: Quasi-Phase Matching (QPM)
 *
 * Periodically poled materials (PPLN, PPKTP, etc.)
 * Grating period Lambda needed:
 *   Lambda = 2*pi / |Dk| = lambda_w / [2*(n_2w - n_w)]  (for 1st-order QPM)
 *
 * Effective d coefficient: d_Q = (2/pi) * d_eff  (for 1st-order QPM)
 */
double nlo_qpm_period(double Dk, int order);

/* QPM effective nonlinear coefficient */
double nlo_qpm_deff(double d_eff_pm_V, int order);

/*
 * Optimal QPM period for SHG at given wavelengths and temperatures
 * Uses Sellmeier equations for the specified crystal
 */
double nlo_qpm_period_for_shg(const NLOCrystal *crystal,
                               double lambda_fund_nm, double T_C, int order);

/*
 * Temperature tuning rate for QPM period
 * dLambda/dT [um/K] via Sellmeier thermal coefficients
 */
double nlo_qpm_temperature_tuning(const NLOCrystal *crystal,
                                   double lambda_fund_nm, double T_C);

/* Maximum conversion efficiency for m-th order QPM: eta_max = (2/(m*pi))^2 */
double nlo_qpm_max_efficiency(int order);

#endif /* NLO_PHASE_H */
