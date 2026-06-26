/**
 * @file thin_film.h
 * @brief Thin film optics: transfer matrix method, AR coatings, multilayer stacks.
 *
 * Covers:
 * L1: Fresnel amplitude coefficients (r_s, r_p, t_s, t_p)
 * L2: Thin film interference, admittance
 * L3: Transfer matrix method (characteristic matrix)
 * L4: Fresnel equations, Brewster's angle
 * L6: Anti-reflection coating (single layer, double layer, V-coat, W-coat)
 * L7: Optical coating design (Bragg mirrors, edge filters, bandpass filters)
 *
 * Reference: Macleod "Thin-Film Optical Filters" (4th ed), Hecht Ch.9
 * Course: MIT 8.07, ETH 402-0891
 */

#ifndef THIN_FILM_H
#define THIN_FILM_H

#include <math.h>
#include <complex.h>
#include <stddef.h>

/* Math constants from optical_instrument.h (guard against missing system M_PI) */
#ifndef M_PI
#define M_PI    3.14159265358979323846
#endif
#ifndef M_PI_2
#define M_PI_2  1.57079632679489661923
#endif

/* -----------------------------------------------------------------------------
 * L1: Fresnel Coefficients
 * ----------------------------------------------------------------------------- */

/**
 * @brief Fresnel amplitude coefficients for a single interface.
 * For light incident from medium n1 to n2 at angle theta1:
 *
 * s-polarization (TE, E-field perpendicular to plane of incidence):
 *   r_s = (n1*cosθ1 - n2*cosθ2) / (n1*cosθ1 + n2*cosθ2)
 *   t_s = (2*n1*cosθ1) / (n1*cosθ1 + n2*cosθ2)
 *
 * p-polarization (TM, E-field parallel to plane of incidence):
 *   r_p = (n2*cosθ1 - n1*cosθ2) / (n2*cosθ1 + n1*cosθ2)
 *   t_p = (2*n1*cosθ1) / (n2*cosθ1 + n1*cosθ2)
 *
 * with n1*sinθ1 = n2*sinθ2 (Snell's law).
 */
typedef struct {
    double complex r_s;     /**< s-polarization amplitude reflection */
    double complex r_p;     /**< p-polarization amplitude reflection */
    double complex t_s;     /**< s-polarization amplitude transmission */
    double complex t_p;     /**< p-polarization amplitude transmission */
    double r_s_power;       /**< Power (intensity) reflectance: |r_s|^2 */
    double r_p_power;       /**< Power reflectance: |r_p|^2 */
    double t_s_power;       /**< Power transmittance: (n2*cosθ2)/(n1*cosθ1)*|t_s|^2 */
    double t_p_power;       /**< Power transmittance */
} OIFresnelCoefficients;

/** Snell's law: n1*sin(theta1) = n2*sin(theta2) → theta2 */
double oi_snell_law(double n1, double n2, double theta1);

/** Critical angle for total internal reflection: θ_c = arcsin(n2/n1) */
double oi_critical_angle(double n1, double n2);

/** Brewster's angle: θ_B = arctan(n2/n1) */
double oi_brewster_angle(double n1, double n2);

/** Compute full Fresnel coefficients at dielectric interface */
OIFresnelCoefficients oi_fresnel_coefficients(double n1, double n2, double theta1);

/** Fresnel reflectance at normal incidence: R = ((n1-n2)/(n1+n2))^2 */
double oi_fresnel_normal_reflectance(double n1, double n2);

/** Fresnel transmittance at normal incidence: T = 4*n1*n2/(n1+n2)^2 */
double oi_fresnel_normal_transmittance(double n1, double n2);

/* -----------------------------------------------------------------------------
 * L1/L3: Thin Film Layer
 * ----------------------------------------------------------------------------- */

/**
 * @brief A single thin film layer in a multilayer stack.
 *
 * Characterized by complex refractive index N = n - i*k (k = extinction coeff)
 * and phase thickness δ = (2π/λ) * N * d * cos(θ).
 */
typedef struct {
    double complex refractive_index; /**< N = n - i*k */
    double thickness;                 /**< Physical thickness d [m] */
    double cos_theta;                 /**< cos(θ) inside layer */
    double complex phase_thickness;   /**< δ = (2π/λ)*N*d*cosθ */
} OIThinFilmLayer;

/**
 * @brief Transfer (characteristic) matrix for a thin film layer.
 *
 * For s-polarization:
 *   M = [ cos δ,          (i*sin δ)/η_s ]
 *       [ i*η_s*sin δ,    cos δ         ]
 *
 * For p-polarization:
 *   M = [ cos δ,          (i*sin δ)/η_p ]
 *       [ i*η_p*sin δ,    cos δ         ]
 *
 * where η_s = N*cosθ for s-pol, η_p = N/cosθ for p-pol (optical admittance).
 */
typedef struct {
    double complex m11, m12;
    double complex m21, m22;
} OITransferMatrix;

/**
 * @brief Complete multilayer stack.
 */
typedef struct {
    size_t n_layers;               /**< Number of layers */
    OIThinFilmLayer *layers;       /**< Array of layers */
    double n_incident;             /**< Incident medium index */
    double n_substrate;            /**< Substrate index (complex for metals) */
    double complex n_substrate_c;  /**< Complex substrate index */
} OIMultilayerStack;

/* -----------------------------------------------------------------------------
 * L3: Transfer Matrix Computation
 * ----------------------------------------------------------------------------- */

/**
 * @brief Compute the characteristic matrix for a single layer.
 * @param layer Thin film layer parameters
 * @param wavelength Vacuum wavelength [m]
 * @param polarization 's' or 'p'
 * @return Transfer matrix
 */
OITransferMatrix oi_tf_characteristic_matrix(const OIThinFilmLayer *layer,
                                               double wavelength, char polarization);

/**
 * @brief Compute the phase thickness of a layer.
 * δ = (2π/λ) * N * d * cos(θ)
 */
double complex oi_tf_phase_thickness(double complex n, double d,
                                       double cos_theta, double wavelength);

/**
 * @brief Optical admittance of a medium for given polarization.
 * η_s = N * cos(θ)   for s-polarization
 * η_p = N / cos(θ)   for p-polarization
 */
double complex oi_tf_optical_admittance(double complex n, double cos_theta,
                                          char polarization);

/**
 * @brief Compute the total transfer matrix for a multilayer stack.
 * M_total = M_1 * M_2 * ... * M_N (ordered from incident medium to substrate).
 */
OITransferMatrix oi_tf_multilayer_matrix(const OIMultilayerStack *stack,
                                           double wavelength, double theta_incident,
                                           char polarization);

/**
 * @brief Compute reflectance and transmittance from transfer matrix.
 * R = | (η_inc*m11 + η_inc*η_sub*m12 - m21 - η_sub*m22) /
 *        (η_inc*m11 + η_inc*η_sub*m12 + m21 + η_sub*m22) |^2
 * T = (η_sub/η_inc) * | 2*η_inc / (η_inc*m11 + η_inc*η_sub*m12 + m21 + η_sub*m22) |^2
 */
void oi_tf_r_t_from_matrix(OITransferMatrix m, double complex eta_inc,
                             double complex eta_sub, double *reflectance,
                             double *transmittance);

/**
 * @brief Compute R, T, A for a complete multilayer stack at given wavelength.
 */
void oi_tf_multilayer_rt(const OIMultilayerStack *stack, double wavelength,
                           double theta_incident, char polarization,
                           double *reflectance, double *transmittance,
                           double *absorptance);

/* -----------------------------------------------------------------------------
 * L6: Anti-Reflection (AR) Coating Design
 * ----------------------------------------------------------------------------- */

/**
 * @brief Single-layer AR coating: quarter-wave layer.
 *
 * Condition for zero reflection at normal incidence at λ_0:
 *   n_film = sqrt(n_inc * n_sub)
 *   d = λ_0 / (4 * n_film)  (quarter-wave optical thickness)
 *
 * This is the simplest AR coating. MgF2 (n≈1.38) on glass (n≈1.52)
 * is a classic example.
 *
 * @param n_inc Incident medium index
 * @param n_sub Substrate index
 * @param lambda0 Design wavelength [m]
 * @param n_film Output: optimal film index
 * @param d_film Output: optimal film thickness [m]
 */
void oi_ar_single_layer_design(double n_inc, double n_sub, double lambda0,
                                 double *n_film, double *d_film);

/**
 * @brief Single-layer AR coating reflectance vs wavelength.
 * R(λ) = (r1^2 + r2^2 + 2*r1*r2*cos(2δ)) / (1 + r1^2*r2^2 + 2*r1*r2*cos(2δ))
 * where r1 = (n_inc-n_film)/(n_inc+n_film), r2 = (n_film-n_sub)/(n_film+n_sub)
 */
double oi_ar_single_layer_reflectance(double n_inc, double n_film,
                                        double n_sub, double thickness,
                                        double wavelength, double theta);

/**
 * @brief Double-layer AR coating (V-coat): zero reflectance at two wavelengths
 * or broadband low reflectance.
 *
 * Design: n1*d1 = λ0/4, n2*d2 = λ0/4, n1^2 = n_inc*n_sub/n2^2 condition.
 */
void oi_ar_double_layer_vcoat(double n_inc, double n_sub, double lambda0,
                                double *n1, double *d1, double *n2, double *d2);

/**
 * @brief Broadband AR coating reflectance (approximate Chebyshev design).
 * Evaluates R(λ) for a quarter-half-quarter (QHQ) design:
 * n_sub | n1(λ0/4) | n2(λ0/2) | n1(λ0/4) | incident medium
 */
double oi_ar_broadband_reflectance(double n_inc, double n_sub,
                                     double n1, double d1,
                                     double n2, double d2,
                                     double wavelength);

/* -----------------------------------------------------------------------------
 * L6: High-Reflectance (HR) Coating (Bragg Mirror)
 * ----------------------------------------------------------------------------- */

/**
 * @brief Bragg mirror (quarter-wave stack): alternating high/low index layers.
 *
 * Each layer is λ_0/4 optical thickness.
 * Maximum reflectance at λ_0 = 4*n*d for each layer.
 *
 * R_max ≈ 1 - 4*(n_sub/n_inc)*(n_L/n_H)^(2N) for N pairs on substrate.
 */
typedef struct {
    double n_high;          /**< High refractive index */
    double n_low;           /**< Low refractive index */
    double lambda0;         /**< Design wavelength [m] */
    int n_pairs;            /**< Number of HL pairs */
    double n_substrate;     /**< Substrate index */
    double n_incident;      /**< Incident medium index */
} OIBraggMirror;

/**
 * @brief Design a single HL pair thicknesses for Bragg mirror.
 */
void oi_bragg_mirror_layer_thickness(double lambda0, double n_high,
                                       double n_low, double *d_high,
                                       double *d_low);

/**
 * @brief Peak reflectance of Bragg mirror at λ_0.
 * R = [(1 - (n_H/n_L)^(2N) * (n_inc/n_sub)) / (1 + (n_H/n_L)^(2N) * (n_inc/n_sub))]^2
 *
 * Uses the equivalence of the quarter-wave stack to a single effective interface.
 */
double oi_bragg_mirror_peak_reflectance(const OIBraggMirror *bm);

/**
 * @brief Stopband width of Bragg mirror.
 * Δλ/λ_0 = (4/π) * arcsin[(n_H - n_L)/(n_H + n_L)]
 *
 * This is the high-reflectance zone width at normal incidence.
 */
double oi_bragg_mirror_stopband_width(const OIBraggMirror *bm);

/**
 * @brief Number of layer pairs needed for target reflectance.
 * N = ceil[ ln((n_sub/n_inc) * (1+sqrt(R))/(1-sqrt(R))) / (2*ln(n_H/n_L)) ]
 */
int oi_bragg_mirror_required_pairs(double n_high, double n_low,
                                     double n_sub, double n_inc,
                                     double target_reflectance);

/* -----------------------------------------------------------------------------
 * L7: Coating Spectral Analysis
 * ----------------------------------------------------------------------------- */

/**
 * @brief Compute reflectance spectrum for a multilayer coating.
 * Evaluates R(λ) over a wavelength range at normal incidence.
 * @param stack Multilayer coating
 * @param lambda_start Start wavelength [m]
 * @param lambda_end End wavelength [m]
 * @param n_points Number of spectral points
 * @param wavelengths Output wavelength array
 * @param reflectance Output reflectance array
 * @param polarization 's', 'p', or 'u' (unpolarized average)
 */
void oi_coating_spectrum(const OIMultilayerStack *stack,
                          double lambda_start, double lambda_end,
                          int n_points, double *wavelengths,
                          double *reflectance, char polarization);

/**
 * @brief Compute color coordinates (CIE 1931) from reflectance spectrum.
 * Placeholder for colorimetry extension.
 */

/**
 * @brief Group delay dispersion (GDD) from multilayer coating.
 * GDD = d^2(phi)/dω^2 where phi = arg(r) of the reflected wave.
 * Important for ultrafast optics (femtosecond pulses).
 *
 * Uses numerical differentiation of the reflected phase.
 */
double oi_coating_gdd(const OIMultilayerStack *stack, double wavelength,
                       double theta_incident, char polarization);

#endif /* THIN_FILM_H */
