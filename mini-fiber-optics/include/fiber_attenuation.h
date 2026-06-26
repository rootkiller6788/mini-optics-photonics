/**
 * @file fiber_attenuation.h
 * @brief Fiber attenuation models: Rayleigh scattering, infrared absorption,
 *        OH^- absorption peaks, bend loss, splice loss, connector loss.
 *
 * Reference: T. Miya et al., "Ultimate low-loss single-mode fibre at
 *            1.55 ?m", Electron. Lett. 15, 106 (1979)
 *            D. Marcuse, "Curvature loss formula for optical fibers",
 *            JOSA 66, 216-220 (1976)
 *
 * Level Coverage:
 *   L1: Attenuation coefficient, Rayleigh scattering, bend loss types
 *   L2: Intrinsic vs extrinsic losses, spectral attenuation windows
 *   L4: Beer-Lambert law, Rayleigh ?^{-4} dependence
 *   L5: Bend loss calculation (Marcuse formula)
 *   L6: Standard telecom fiber attenuation curve (1310/1550 nm windows)
 */

#ifndef FIBER_ATTENUATION_H
#define FIBER_ATTENUATION_H

#include "fiber_core.h"

/* Attenuation model result */
typedef struct {
    double rayleigh;         /* Rayleigh scattering loss (dB/km) */
    double infrared_abs;     /* Infrared absorption (dB/km) */
    double oh_absorption;    /* OH^- absorption (dB/km) */
    double bend_loss_macro;  /* Macrobend loss (dB/km) */
    double bend_loss_micro;  /* Microbend loss (dB/km) */
    double total;            /* Total attenuation (dB/km) */
    double rayleigh_coeff_A; /* Rayleigh coefficient A (dB/km??m^4) */
} AttenuationModel;

/* L1: Attenuation coefficient from power measurements */
double attenuation_coeff(double P_in, double P_out, double L_km);

/* L1, L4: Rayleigh scattering coefficient (?^-4 dependence) */
double rayleigh_scattering_loss(double A, double wavelength_um);

/* L1, L2: Infrared absorption tail (Urbach tail model) */
double infrared_absorption_loss(double C_ir, double wavelength_um);

/* L1, L2: OH^- absorption peak (Gaussian) */
double OH_absorption_peak(double amplitude, double center_um,
                           double width_um, double wavelength_um);

/* L2: Multi-peak OH absorption model */
double OH_absorption_spectrum(double wavelength_um);

/* L5: Macrobend loss - Marcuse formula for single-mode fiber */
double macrobend_loss_marcuse(double V, double core_radius,
                               double bend_radius, double wavelength,
                               double delta, double n_core);

/* L5: Simplified macrobend loss */
double macrobend_loss_simple(double core_radius, double bend_radius,
                              double NA, double wavelength);

/* L2: Microbend loss model */
double microbend_loss(double microbend_amplitude, double spatial_freq,
                       double core_radius, double NA);

/* L2: Splice loss (intrinsic, from MFD mismatch) */
double splice_loss_MFD(double MFD1, double MFD2);

/* L2: Splice loss with lateral offset */
double splice_loss_offset(double MFD, double offset);

/* L2: Splice loss with angular misalignment */
double splice_loss_angular(double MFD, double angle_rad,
                            double wavelength, double n_core);

/* L2: Connector return loss */
double return_loss_fresnel(double n1, double n2);

/* L5: Compute full attenuation model at a wavelength */
AttenuationModel compute_attenuation(double wavelength_um,
                                      double A_rayleigh,
                                      double C_ir);

/* L6: Standard telecom fiber attenuation (ITU-T G.652 compatible) */
double itu_g652_attenuation(double wavelength_um);

/* L2: Fiber figure of merit (ratio of nonlinear to loss) */
double fiber_figure_of_merit(double gamma, double alpha);

/* L5: Power evolution along fiber (Beer-Lambert) */
double power_after_length(double P_0, double alpha, double L);

#endif /* FIBER_ATTENUATION_H */
