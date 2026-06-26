/**
 * @file fiber_amplifier.h
 * @brief Optical fiber amplifiers: Erbium-doped fiber amplifier (EDFA) model,
 *        Raman amplifier, parametric amplifier.
 *
 * Reference: C. R. Giles & E. Desurvire, "Modeling erbium-doped fiber
 *            amplifiers", J. Lightwave Technol. 9, 271-283 (1991)
 *            E. Desurvire, "Erbium-Doped Fiber Amplifiers" (1994)
 *
 * Level Coverage:
 *   L1: EDFA gain, noise figure, saturation power
 *   L2: Three-level vs two-level laser system, population inversion
 *   L4: Einstein rate equations, McCumber theory
 *   L5: Giles model numerical solution, ASE modeling
 *   L6: EDFA in telecom systems (C-band, L-band)
 *   L7: Applications - submarine cables, metro networks, NASA optical links
 */

#ifndef FIBER_AMPLIFIER_H
#define FIBER_AMPLIFIER_H

#include "fiber_core.h"

/* EDFA Parameters (Giles model) */
typedef struct {
    double alpha_s;       /* small-signal absorption at signal ? (dB/m) */
    double g_star_s;      /* small-signal gain at signal ? (dB/m) */
    double alpha_p;       /* pump absorption (dB/m) */
    double g_star_p;      /* pump emission (dB/m) */
    double zeta;           /* saturation parameter (1/mW) */
    double L;             /* EDF length (m) */
    double P_pump_in;     /* input pump power (mW) */
    double P_signal_in;   /* input signal power (mW) */
    double lambda_signal; /* signal wavelength (nm) */
    double lambda_pump;   /* pump wavelength (nm, typically 980 or 1480) */
    double h_planck;      /* Planck constant (J?s) */
    double nu_s;          /* signal frequency (Hz) */
    double nu_p;          /* pump frequency (Hz) */
    double Delta_nu;      /* ASE bandwidth (Hz) */
    int n_ASE_spatial;    /* number of spatial modes for ASE (1 SMF) */
} EDFAParams;

/* EDFA Output */
typedef struct {
    double P_signal_out;  /* output signal power (mW) */
    double P_pump_out;    /* residual pump power (mW) */
    double P_ASE_forward; /* forward ASE power (mW) */
    double P_ASE_backward;/* backward ASE power (mW) */
    double gain_dB;       /* signal gain (dB) */
    double noise_figure;  /* noise figure (dB) */
    double saturation_power_out; /* 3-dB saturation output power (mW) */
} EDFAResult;

/* L2: Population inversion factor */
double population_inversion_factor(double N2, double N_total);

/* L4: Two-level gain cross-section model */
double gain_cross_section(double lambda, double lambda_peak,
                           double sigma_peak, double Delta_lambda);

/* L1, L2: EDFA small-signal gain */
double EDFA_small_signal_gain_dB(double g_star, double alpha,
                                  double L_m, double N2_avg);

/* L5: EDFA Giles model - solve for output powers (analytical for
 *     unsaturated/saturated regimes) */
EDFAResult EDFA_giles_model(const EDFAParams *params);

/* L1: EDFA noise figure from population inversion */
double EDFA_noise_figure_dB(double n_sp);

/* L2: Spontaneous emission factor */
double spontaneous_emission_factor(double N2, double N1,
                                    double sigma_e, double sigma_a);

/* L5: EDFA gain saturation */
double EDFA_saturated_gain_dB(double G0_dB, double P_in_mW,
                               double P_sat_mW);

/* L1, L2: Raman amplifier gain (lumped or distributed) */
double Raman_amplifier_gain_dB(double g_R, double P_pump_W,
                                double A_eff, double L_eff);

/* L2: Raman amplifier noise figure */
double Raman_noise_figure_dB(double G_dB, double T_K,
                               double h, double nu_s);

/* L7: Link budget with amplifiers */
double link_budget_OSNR_dBm(double P_signal_dBm, double NF_dB,
                             double h, double nu, double BW_Hz);

/* L7: Maximum reach limited by ASE accumulation */
double ASE_limited_reach_km(int N_spans, double span_loss_dB,
                             double G_dB, double NF_dB,
                             double OSNR_threshold_dB);

#endif /* FIBER_AMPLIFIER_H */
