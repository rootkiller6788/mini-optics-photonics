/**
 * @file optical_instrument.h
 * @brief Core optical instrument definitions, types, and fundamental quantities.
 *
 * Covers L1 Definitions: optical path length, contrast, visibility,
 * numerical aperture, f-number, magnification, resolution, étendue, throughput.
 *
 * Reference: Hecht "Optics" (5th ed), Born & Wolf "Principles of Optics" (7th ed)
 * Course alignment: MIT 8.07 EM / Stanford PHYSICS 230 GR
 */

#ifndef OPTICAL_INSTRUMENT_H
#define OPTICAL_INSTRUMENT_H

#include <stddef.h>
#include <math.h>

/* -----------------------------------------------------------------------------
 * L1: Fundamental Constants
 * ----------------------------------------------------------------------------- */

/** Speed of light in vacuum [m/s] (CODATA 2018) */
#define OI_C_VACUUM 2.99792458e8

/** Planck constant [J·s] */
#define OI_H_PLANCK 6.62607015e-34

/* Math constants (in case M_PI not defined by system headers) */
#ifndef M_PI
#define M_PI    3.14159265358979323846
#endif
#ifndef M_PI_2
#define M_PI_2  1.57079632679489661923
#endif
#ifndef M_PI_4
#define M_PI_4  0.78539816339744830962
#endif

/* -----------------------------------------------------------------------------
 * L1: Core Optical Types
 * ----------------------------------------------------------------------------- */

/**
 * @brief Optical path length (OPL) through a multi-segment path.
 * OPL = Σ n_i * d_i, fundamental to Fermat's principle.
 */
typedef struct {
    size_t n_segments;
    double *refractive_index;
    double *distance;
    double total_opl;
} OIOpticalPath;

/**
 * @brief Fringe visibility (contrast) parameters.
 * V = (I_max - I_min) / (I_max + I_min)
 */
typedef struct {
    double i_max;
    double i_min;
    double visibility;
} OIVisibility;

/**
 * @brief Optical system basic parameters (first-order optics).
 */
typedef struct {
    double focal_length;
    double aperture_diameter;
    double f_number;
    double numerical_aperture;
    double magnification;
    double field_of_view;
} OISystemParams;

/**
 * @brief Resolution specification (Rayleigh / Abbe / Sparrow criteria).
 */
typedef struct {
    double rayleigh_res;
    double abbe_res;
    double sparrow_res;
    double angular_res;
} OIResolution;

/**
 * @brief Étendue (optical throughput invariant).
 * G = n^2 * A * Ω, conserved in lossless systems.
 */
typedef struct {
    double area;
    double solid_angle;
    double refractive_index;
    double etendue;
} OIEtendue;

/* -----------------------------------------------------------------------------
 * L4: Fundamental Laws - Optical Path & Fermat
 * ----------------------------------------------------------------------------- */

/** Compute optical path length for a single segment: OPL = n * d */
double oi_opl_single(double n, double d);

/** Compute OPL for multi-segment path: OPL = Σ n_i * d_i */
double oi_opl_multi(const double *n, const double *d, size_t count);

/** Phase difference from OPD: Δφ = (2π/λ) * OPD */
double oi_phase_from_opd(double opd, double wavelength);

/** Wavelength in medium: λ_med = λ_vac / n */
double oi_wavelength_in_medium(double lambda_vac, double n);

/* -----------------------------------------------------------------------------
 * L4: Contrast & Visibility
 * ----------------------------------------------------------------------------- */

/** Fringe visibility: V = (I_max - I_min) / (I_max + I_min) */
double oi_visibility(double i_max, double i_min);

/** Visibility from two beam intensities: V = 2√(I1·I2)/(I1+I2) */
double oi_visibility_from_beams(double i1, double i2);

/** Complex degree of coherence |γ_12| from visibility */
double oi_degree_of_coherence(double visibility, double i1, double i2);

/* -----------------------------------------------------------------------------
 * L1: System Parameters
 * ----------------------------------------------------------------------------- */

/** f-number: f/# = f / D */
double oi_f_number(double focal_length, double aperture_diameter);

/** Numerical aperture: NA = n * sin(θ) */
double oi_numerical_aperture(double n, double half_angle);

/** NA from f-number (paraxial): NA ≈ 1/(2 f/#) */
double oi_na_from_fnumber(double f_number);

/** Transverse magnification: M_T = -s_i / s_o */
double oi_transverse_magnification(double image_dist, double object_dist);

/** Angular magnification for simple magnifier: M_α = 25cm / f */
double oi_angular_magnification(double focal_length);

/** Rayleigh resolution for circular aperture: θ = 1.22 λ / D */
double oi_rayleigh_resolution(double wavelength, double aperture_diameter);

/** Abbe resolution for coherent imaging: d = λ / (2 NA) */
double oi_abbe_resolution(double wavelength, double na);

/** Sparrow resolution limit: θ = 0.5 λ / D for slit aperture */
double oi_sparrow_resolution(double wavelength, double aperture_diameter);

/** Étendue (optical invariant): G = n² A Ω */
double oi_etendue(double n, double area, double solid_angle);

/** Solid angle subtended by circular aperture: Ω = 2π(1 - cos(θ)) */
double oi_solid_angle_circular(double half_angle);

/** Optical throughput: Φ = L * G * T */
double oi_throughput(double radiance, double etendue, double transmission);

/* -----------------------------------------------------------------------------
 * L3: ABCD Matrix for Ray Tracing
 * ----------------------------------------------------------------------------- */

/** ABCD (ray transfer) matrix for first-order optics:
 *  [y'] = [A B] [y]
 *  [θ']   [C D] [θ]   */
typedef struct {
    double a, b, c, d;
    double det;
} OIABCDMatrix;

/* -----------------------------------------------------------------------------
 * L1: Optical Material Dispersion
 * ----------------------------------------------------------------------------- */

/** Sellmeier dispersion: n²(λ) = 1 + Σ B_i λ²/(λ² - C_i) */
typedef struct {
    size_t n_terms;
    double *b_coeffs;
    double *c_coeffs;
} OISellmeierCoeffs;

/** Cauchy dispersion: n(λ) = A + B/λ² + C/λ⁴ */
typedef struct {
    double a, b, c;
} OICauchyCoeffs;

double oi_cauchy_index(const OICauchyCoeffs *coeffs, double wavelength);
double oi_sellmeier_index(const OISellmeierCoeffs *s, double wavelength);

#endif /* OPTICAL_INSTRUMENT_H */
