/**
 * @file fiber_nonlinear.h
 * @brief Nonlinear optical effects in fibers: Kerr effect, SPM, XPM, FWM,
 *        SRS, SBS, nonlinear coefficient, effective area.
 *
 * Reference: G. P. Agrawal, "Nonlinear Fiber Optics", 6th ed. (2019)
 *            R. H. Stolen & C. Lin, "Self-phase-modulation in silica
 *            optical fibers", Phys. Rev. A 17, 1448 (1978)
 *
 * Level Coverage:
 *   L1: nonlinear coefficient ?, nonlinear length L_NL, effective area
 *   L2: SPM spectral broadening, XPM coupling, FWM phase matching
 *   L3: Nonlinear Schr?dinger Equation (NLSE)
 *   L4: ?^(3) tensor symmetry, phase-matching conditions
 *   L6: Soliton formation, modulation instability
 *   L8: Supercontinuum generation, Raman soliton self-frequency shift
 */

#ifndef FIBER_NONLINEAR_H
#define FIBER_NONLINEAR_H

#include "fiber_core.h"

/* Nonlinear parameters */
typedef struct {
    double n2;              /* nonlinear refractive index (m^2/W) */
    double gamma;           /* nonlinear coefficient (1/(W?m)) */
    double A_eff;           /* effective mode area (m^2) */
    double L_NL;            /* nonlinear length (m) */
    double P_0;             /* peak power (W) */
    double Raman_fraction;  /* fractional Raman contribution (~0.18 silica) */
} NonlinearParams;

/* Default n2 for fused silica: 2.6e-20 m^2/W */
#define FIBER_N2_SILICA 2.6e-20

/* L1: Nonlinear coefficient ? = (2?/?) * (n2/A_eff) */
double nonlinear_coefficient(double n2, double wavelength, double A_eff);

/* L1: Effective mode area for Gaussian approximation */
double effective_area_gaussian(double spot_size);

/* L1: Nonlinear length L_NL = 1/(? * P_0) */
double nonlinear_length(double gamma, double P_0);

/* L1, L2: Self-phase modulation - nonlinear phase shift */
double SPM_phase_shift(double gamma, double P_0, double L_eff);

/* L1, L5: Effective interaction length accounting for attenuation */
double effective_length(double alpha, double L);

/* L2: SPM-induced frequency chirp (maximum) */
double SPM_max_chirp(double gamma, double P_0, double L_eff,
                     double T_0);

/* L2: SPM spectral broadening factor */
double SPM_spectral_broadening(double phi_max);

/* L2: Cross-phase modulation - nonlinear phase shift on probe */
double XPM_phase_shift(double gamma, double P_pump, double L_eff,
                       int polarization_factor);

/* L2: Four-wave mixing phase-matching condition */
double FWM_phase_mismatch(double beta2, double delta_omega,
                          double gamma, double P_0);

/* L2: FWM gain coefficient */
double FWM_gain(double gamma_P0, double delta_k);

/* L2: Modulation instability gain */
double MI_gain(double beta2, double omega, double gamma, double P_0);

/* L2: Stimulated Raman scattering - Raman gain (simplified) */
double Raman_gain_peak(double wavelength_um);

/* L2: Raman threshold power */
double Raman_threshold_power(double A_eff, double g_R,
                              double L_eff);

/* L2: Stimulated Brillouin scattering gain coefficient */
double Brillouin_gain_peak(double wavelength_um);

/* L2: Brillouin threshold power */
double Brillouin_threshold_power(double A_eff, double g_B,
                                  double L_eff, double delta_nu_B,
                                  double delta_nu_p);

/* L6: Soliton order N = sqrt(L_D / L_NL) */
double soliton_order(double L_D, double L_NL);

/* L6: Fundamental soliton peak power */
double fundamental_soliton_power(double beta2, double gamma, double T_0);

/* L6: Soliton period */
double soliton_period(double T_0, double beta2);

/* L8: Raman self-frequency shift rate (approximate) */
double Raman_frequency_shift_rate(double T_0, double tau_R);

/* L8: Supercontinuum broadening estimate */
double supercontinuum_bandwidth_estimate(double gamma, double P_0,
                                          double L, double beta2);

#endif /* FIBER_NONLINEAR_H */
