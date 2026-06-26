#ifndef NLO_CHI2_H
#define NLO_CHI2_H

#include "nlo_defs.h"

/*
 * nlo_chi2.h - Second-order nonlinear optical processes
 * Covers: SHG, SFG, DFG, OPA, OPO, Pockels effect
 * Course: MIT 8.07 S14, Boyd Ch.2-3
 *
 * chi^(2) processes: three-wave mixing where
 *   w3 = w1 + w2 (sum frequency) or w3 = w1 - w2 (difference frequency)
 * Energy conservation: hbar*w3 = hbar*w1 + hbar*w2
 * Momentum conservation (phase matching): k3 = k1 + k2
 */

/*
 * L2: Second-Harmonic Generation (SHG)
 *   w + w -> 2w
 * Fundamental process: input at w, output at 2w
 * Conversion efficiency: eta = P_2w / P_w
 */

/*
 * SHG conversion efficiency - plane wave, undepleted pump
 * Boyd Eq.(2.7.10):
 *   eta = [8*pi^2*d_eff^2*L^2 / (n1*n2*lambda^2*eps0*c)] * I1 * sinc^2(Dk*L/2)
 * where Dk = k_2w - 2*k_w, L=crystal length
 */
double nlo_shg_efficiency_undepleted(double d_eff_pm_V, double L_m,
                                      double lambda_nm, double n_w, double n_2w,
                                      double I_w_wcm2, double Dk);

/*
 * SHG conversion efficiency - plane wave, with pump depletion
 * Boyd Eq.(2.8.6): tanh solution
 *   eta = tanh^2[ L * sqrt(2*w^2*d_eff^2*I_w / (n_w^2*n_2w*eps0*c^3)) ]
 */
double nlo_shg_efficiency_depleted(double d_eff_pm_V, double L_m,
                                    double lambda_nm, double n_w, double n_2w,
                                    double I_w_wcm2);

/*
 * SHG with focused Gaussian beams - Boyd-Kleinman theory
 * Boyd Eq.(2.10.25): optimal focusing parameter xi = L / (2*z_R)
 * Returns efficiency factor h(alpha, xi, sigma)
 * alpha = Dk * z_R (phase mismatch parameter)
 */
double nlo_shg_boyd_kleinman_h(double alpha, double xi, double sigma);

/*
 * SHG efficiency with Gaussian beams
 * eta = [16*pi^2*d_eff^2*L / (n_w*n_2w*lambda_w^3*eps0*c)] * P_w * h(alpha,xi,sigma)
 */
double nlo_shg_efficiency_gaussian(double d_eff_pm_V, double L_m,
                                    double lambda_nm, double n_w, double n_2w,
                                    double P_w, double waist_um, double Dk);

/*
 * L2: Sum-Frequency Generation (SFG)
 *   w1 + w2 -> w3
 * Output intensity:
 *   I3 = [8*pi^2*d_eff^2*L^2 / (n1*n2*n3*lambda3^2*eps0*c)] * I1*I2 * sinc^2(Dk*L/2)
 */
double nlo_sfg_intensity(double d_eff_pm_V, double L_m,
                          double lambda1_nm, double lambda2_nm, double lambda3_nm,
                          double n1, double n2, double n3,
                          double I1_wcm2, double I2_wcm2, double Dk);

/*
 * L2: Difference-Frequency Generation (DFG)
 *   w1 - w2 -> w3  (w1 > w2)
 * Also called optical parametric amplification at the idler frequency
 * Output intensity at the difference frequency:
 *   I3 = [8*pi^2*d_eff^2*L^2 / (n1*n2*n3*lambda3^2*eps0*c)] * I1*I2 * sinc^2(Dk*L/2)
 * where lambda3 = c / (c/lambda1 - c/lambda2)
 */
double nlo_dfg_intensity(double d_eff_pm_V, double L_m,
                          double lambda1_nm, double lambda2_nm, double lambda3_nm,
                          double n1, double n2, double n3,
                          double I1_wcm2, double I2_wcm2, double Dk);

/*
 * L2: Optical Parametric Amplification (OPA)
 * Signal amplification gain: G = I_s(L) / I_s(0)
 * Boyd Eq.(2.9.13):
 *   G = 1 + [Gamma^2/g^2] * sinh^2(g*L)
 * where Gamma^2 = [8*pi^2*d_eff^2 / (n_s*n_i*n_p*lambda_s*lambda_i*eps0*c)] * I_p
 *       g^2 = Gamma^2 - (Dk/2)^2
 */
double nlo_opa_gain(double d_eff_pm_V, double L_m,
                     double lambda_s_nm, double lambda_i_nm, double lambda_p_nm,
                     double n_s, double n_i, double n_p,
                     double I_p_wcm2, double Dk);

/*
 * L2: Optical Parametric Oscillator (OPO) threshold
 * Singly-resonant OPO threshold:
 *   I_p_th = [n_p*n_s*n_i*lambda_s*lambda_i*eps0*c] / [8*pi^2*d_eff^2*L^2] * (1-R_s)/2
 * where R_s is the signal mirror reflectivity
 */
double nlo_opo_threshold_intensity(double d_eff_pm_V, double L_m,
                                    double lambda_s_nm, double lambda_i_nm, double lambda_p_nm,
                                    double n_p, double n_s, double n_i,
                                    double R_s);

/* L2: Pockels (linear electro-optic) effect */
/*
 * Pockels refractive index change: Dn = -(1/2) * n^3 * r_eff * E
 * where r_eff = effective electro-optic coefficient [pm/V], E = applied field
 */
double nlo_pockels_delta_n(double n0, double r_eff_pm_V, double E_field_Vm);

/*
 * Pockels half-wave voltage: V_pi = lambda / (n^3 * r_eff)
 * Voltage required to induce pi phase shift
 */
double nlo_pockels_halfwave_voltage(double lambda_nm, double n, double r_eff_pm_V);

/*
 * L4: Manley-Rowe relations - energy conservation in chi^(2)
 * d/dz (I1/w1) = d/dz (I2/w2) = -d/dz (I3/w3)
 * Verifies photon number conservation
 * Returns the maximum relative deviation from conservation
 */
double nlo_manley_rowe_check(double I1, double w1,
                              double I2, double w2,
                              double I3, double w3);

/*
 * Phase mismatch: Dk = k3 - k1 - k2
 * For SHG: Dk = 2*k_w - k_2w = (4*pi/lambda) * (n_w - n_2w)
 */
double nlo_delta_k_shg(double lambda_nm, double n_w, double n_2w);

/*
 * Coherence length: L_coh = pi / |Dk|
 * Maximum useful crystal length without phase matching
 */
double nlo_coherence_length(double Dk);

#endif /* NLO_CHI2_H */
