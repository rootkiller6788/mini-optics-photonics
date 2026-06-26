/**
 * @file fiber_dispersion.h
 * @brief Chromatic dispersion, polarization mode dispersion (PMD),
 *        group velocity dispersion models, Sellmeier equation.
 *
 * Reference: I. H. Malitson, "Interspecimen Comparison of the Refractive Index
 *            of Fused Silica", JOSA 55, 1205-1209 (1965)
 *            G. P. Agrawal, "Nonlinear Fiber Optics", 6th ed. (2019), Ch.1-3
 *
 * Level Coverage:
 *   L1: GVD, dispersion parameter D, dispersion slope, PMD coefficient
 *   L2: Material vs waveguide vs total dispersion
 *   L3: Sellmeier equation (empirical), Taylor expansion of ?(?)
 *   L4: Kramers-Kronig relations (implied by Sellmeier)
 *   L5: Numerical differentiation for dispersion curves
 */

#ifndef FIBER_DISPERSION_H
#define FIBER_DISPERSION_H

#include "fiber_core.h"

/* Sellmeier coefficients for fused silica (SiO2) - Malitson (1965) */
#define SELLMEIER_FUSED_SILICA_COUNT 3
typedef struct {
    double B[3];  /* oscillator strengths (dimensionless) */
    double C[3];  /* resonance wavelengths squared (?m^2) */
} SellmeierCoefs;

/* Standard Sellmeier sets */
extern const SellmeierCoefs SELLMEIER_SIO2;    /* fused silica */
extern const SellmeierCoefs SELLMEIER_GERMANIA; /* GeO2-doped silica */

/* Dispersion parameters at a given wavelength */
typedef struct {
    double n;          /* refractive index */
    double dn_dlambda; /* dn/d? (?m^-1) */
    double d2n_dlambda2;
    double D;          /* dispersion parameter (ps/(nm?km)) */
    double D_slope;    /* dD/d? (ps/(nm^2?km)) */
    double beta2;      /* GVD (ps^2/km) */
    double beta3;      /* third-order dispersion (ps^3/km) */
    double zero_disp_wavelength; /* ?_ZD (?m) */
} DispersionData;

/* L3: Sellmeier equation - refractive index vs wavelength */
double sellmeier_index(double wavelength_um, const SellmeierCoefs *coef);

/* L3: Sellmeier dn/d? (first derivative) */
double sellmeier_dn_dlambda(double wavelength_um, const SellmeierCoefs *coef);

/* L3: Sellmeier d^2n/d?^2 (second derivative) */
double sellmeier_d2n_dlambda2(double wavelength_um, const SellmeierCoefs *coef);

/* L1: Group velocity dispersion ?2 from D parameter */
double GVD_from_D(double D, double wavelength_um);

/* L1: Dispersion parameter D from ?2 */
double D_from_GVD(double beta2, double wavelength_um);

/* L5: Compute full dispersion data at a given wavelength */
DispersionData compute_dispersion(double wavelength_um,
                                  const SellmeierCoefs *coef);

/* L2: Material dispersion contribution */
double material_dispersion_D(double wavelength_um, const SellmeierCoefs *coef);

/* L2: Waveguide dispersion contribution (approximate for step-index) */
double waveguide_dispersion_D(double V, double core_radius,
                               double delta, double wavelength_um);

/* L2: Total chromatic dispersion (material + waveguide) */
double total_dispersion_D(double D_material, double D_waveguide);

/* L2: Zero-dispersion wavelength via root-finding */
double zero_dispersion_wavelength(const SellmeierCoefs *coef);

/* L1, L2: Dispersion slope at a given wavelength */
double dispersion_slope(double wavelength_um, const SellmeierCoefs *coef);

/* L1: Third-order dispersion ?3 */
double third_order_dispersion(double D, double S, double lambda_um);

/* PMD Parameters */
typedef struct {
    double pmd_coefficient;  /* ps/?km */
    double beat_length;      /* m */
    double birefringence;    /* ?n = |n_x - n_y| */
    double correlation_length; /* m (random coupling model) */
} PMDParams;

/* L1: PMD-induced differential group delay */
double PMD_differential_group_delay(double pmd_coeff, double length_km);

/* L2: Beat length from birefringence */
double beat_length(double birefringence, double wavelength);

/* L2: Modal birefringence */
double modal_birefringence(double n_eff_x, double n_eff_y);

/* L2: PMD coefficient from beat length and correlation length */
double PMD_coefficient_model(double beat_len, double corr_len,
                              double wavelength);

/* L5: Chromatic dispersion pulse broadening */
double chromatic_disp_broadening(double D, double length_km,
                                  double spectral_width_nm);

/* L5: Dispersion-compensating fiber length required */
double DCF_length_required(double D_fiber, double L_fiber,
                            double D_DCF);

#endif /* FIBER_DISPERSION_H */
