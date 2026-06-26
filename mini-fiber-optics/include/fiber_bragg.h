/**
 * @file fiber_bragg.h
 * @brief Fiber Bragg gratings (FBG): coupled-mode theory, reflection spectrum,
 *        apodization, chirped gratings for dispersion compensation.
 *
 * Reference: T. Erdogan, "Fiber grating spectra", J. Lightwave Technol.
 *            15, 1277-1294 (1997)
 *            R. Kashyap, "Fiber Bragg Gratings", 2nd ed. (2010)
 *
 * Level Coverage:
 *   L1: Bragg wavelength, grating period, coupling coefficient
 *   L2: Coupled-mode theory, forward/backward coupling
 *   L3: Transfer matrix method for gratings
 *   L4: Phase-matching condition (Bragg condition)
 *   L5: Numerical integration of coupled-mode equations
 *   L6: Uniform grating, chirped grating, apodized grating
 *   L7: Applications - dispersion compensation, sensing, WDM filters
 */

#ifndef FIBER_BRAGG_H
#define FIBER_BRAGG_H

#include "fiber_core.h"
#include <complex.h>

/* FBG Parameters */
typedef struct {
    double n_eff;           /* effective index of the fiber mode */
    double delta_n;         /* index modulation amplitude */
    double period;          /* grating period ? (m) */
    double length;          /* grating length (m) */
    double chirp;           /* chirp rate d?/dz (dimensionless) */
    int N_periods;          /* number of periods */
    int apodization_type;   /* 0=uniform, 1=Gaussian, 2=raised-cosine, 3=Hamming */
} FBGParams;

/* FBG spectral response at a given wavelength */
typedef struct {
    double wavelength;      /* (m) */
    double reflectivity;    /* |?|^2 */
    double transmission;    /* |t|^2 */
    double phase_reflection; /* phase of ? (rad) */
    double group_delay;     /* d?/d? (s) */
    double dispersion_ps_nm; /* dispersion (ps/nm) */
    double bandwidth_3dB;   /* 3-dB bandwidth (m) */
    double detuning;        /* ?? from Bragg wavelength (m) */
} FBGResponse;

/* L1: Bragg wavelength ?_B = 2 * n_eff * ? */
double bragg_wavelength(double n_eff, double period);

/* L1: Coupling coefficient ? for sinusoidal index modulation */
double coupling_coefficient_AC(double delta_n, double eta, double lambda_B);

/* L1: DC coupling coefficient (effective index shift) */
double coupling_coefficient_DC(double delta_n, double eta, double lambda_B);

/* L2: Uniform FBG reflectivity (analytical, no apodization) */
double FBG_uniform_reflectivity(double kappa_AC, double kappa_DC,
                                 double L);

/* L2: Uniform FBG peak reflectivity */
double FBG_peak_reflectivity(double kappa_AC, double L);

/* L2: Uniform FBG 3-dB bandwidth (approximate) */
double FBG_bandwidth_3dB(double kappa_AC, double L, double n_eff,
                          double lambda_B);

/* L3: FBG transfer matrix method - compute spectrum */
void FBG_transfer_matrix_spectrum(const FBGParams *params,
                                   double lambda_start, double lambda_end,
                                   int N_points,
                                   FBGResponse *responses);

/* L2: Grating detuning parameter ? = 2?*n_eff*(1/? - 1/?_B) */
double grating_detuning(double n_eff, double wavelength, double lambda_B);

/* L2: Effective coupling parameter ? = ? + ?_DC */
double effective_coupling(double detuning, double kappa_DC);

/* L5: Apodization profile at position z */
double apodization_profile(int apod_type, double z, double L);

/* L3: Single transfer matrix element for uniform section */
void grating_transfer_matrix(double kappa_AC, double sigma,
                              double dz, double complex *T11,
                              double complex *T12, double complex *T21,
                              double complex *T22);

/* L6: Chirped FBG dispersion at center wavelength */
double CFBG_dispersion_at_center(double n_eff, double chirp_rate,
                                  double c_light);

/* L7: FBG temperature sensitivity (sensing application) */
double FBG_temperature_sensitivity(double lambda_B,
                                    double thermo_optic_coeff,
                                    double thermal_expansion);

/* L7: FBG strain sensitivity */
double FBG_strain_sensitivity(double lambda_B,
                               double photoelastic_coeff);

/* L7: WDM channel filter - check if wavelength is within FBG stopband */
int FBG_is_in_stopband(double wavelength, double lambda_B,
                        double bandwidth);

/* L2: Group delay of uniform FBG */
double FBG_group_delay_uniform(double kappa_AC, double L,
                                double n_eff, double c_light);

#endif /* FIBER_BRAGG_H */
