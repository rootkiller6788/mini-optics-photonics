/**
 * @file spectroscopy.h
 * @brief Spectrometer optics: diffraction gratings, prisms, resolving power.
 *
 * Covers:
 * L1: Grating equation, blaze condition, angular dispersion, resolving power
 * L2: Diffraction theory (Fraunhofer / Fresnel)
 * L3: Fourier transform of grating, grating transfer function
 * L4: Bragg's law, grating equation (Huygens-Fresnel principle)
 * L6: Echelle grating, Czerny-Turner, Littrow configuration
 *
 * Reference: Hecht "Optics" Ch.10, Born & Wolf Ch.8
 * Course: MIT 8.07, Stanford PHYSICS 230
 */

#ifndef SPECTROSCOPY_H
#define SPECTROSCOPY_H

#include <math.h>
#include <stddef.h>

/* Math constants from optical_instrument.h (guard against missing system M_PI) */
#ifndef M_PI
#define M_PI    3.14159265358979323846
#endif
#ifndef M_PI_2
#define M_PI_2  1.57079632679489661923
#endif

/* -----------------------------------------------------------------------------
 * L1: Grating & Spectrometer Types
 * ----------------------------------------------------------------------------- */

/** Grating types */
typedef enum {
    GRATING_TRANSMISSION = 0,
    GRATING_REFLECTION,
    GRATING_ECHELLE,
    GRATING_HOLOGRAPHIC,
    GRATING_BLAZED
} OIGratingType;

/** Spectrometer mount types */
typedef enum {
    MOUNT_CZERNY_TURNER = 0,
    MOUNT_LITTROW,
    MOUNT_EBERT_FASTIE,
    MOUNT_WADSWORTH,
    MOUNT_PASCHEN_RUNGE
} OISpectrometerMount;

/**
 * @brief Diffraction grating parameters.
 */
typedef struct {
    OIGratingType type;
    double groove_density;      /**< Lines per meter [m^-1] */
    double groove_spacing;      /**< d = 1/groove_density [m] */
    double blaze_angle;         /**< theta_b [rad] */
    double blaze_wavelength;    /**< lambda_b for Littrow [m] */
    double width;               /**< Grating width [m] */
    int diffraction_order;      /**< m: order number */
} OIGrating;

/**
 * @brief Prism spectrometer parameters.
 */
typedef struct {
    double apex_angle;          /**< A: prism apex angle [rad] */
    double base_length;         /**< t: base length [m] */
    double refractive_index;    /**< n(λ) at center wavelength */
    double dispersion;          /**< dn/dλ [m^-1] */
    double beam_width;          /**< Illuminated width [m] */
} OIPrism;

/**
 * @brief Spectrometer system parameters.
 */
typedef struct {
    double focal_length;        /**< f: collimator/camera focal length [m] */
    double slit_width;          /**< w: entrance slit width [m] */
    double detector_pixel_size; /**< Pixel pitch [m] */
    double wavelength_center;   /**< λ_c: center wavelength [m] */
    double wavelength_range;    /**< Δλ: spectral range [m] */
} OISpectrometer;

/* -----------------------------------------------------------------------------
 * L4: Grating Equation & Dispersion
 * ----------------------------------------------------------------------------- */

/**
 * @brief General grating equation.
 * d * (sin α + sin β) = m * λ
 * where α = incident angle, β = diffraction angle,
 * d = groove spacing, m = order, λ = wavelength.
 *
 * Signs: α and β on same side of normal → both positive.
 * Reflection grating: angles measured from grating normal.
 *
 * @return Diffraction angle β [rad]
 */
double oi_grating_equation(double wavelength, double groove_spacing,
                            int order, double incident_angle);

/**
 * @brief Littrow configuration: α = β = θ_b (autocollimation).
 * m * λ_b = 2 * d * sin(θ_b)
 */
double oi_grating_littrow_wavelength(double groove_spacing, int order,
                                      double blaze_angle);

/**
 * @brief Angular dispersion of a grating.
 * dβ/dλ = m / (d * cos β)
 * Linear dispersion: dx/dλ = f * dβ/dλ
 */
double oi_grating_angular_dispersion(double groove_spacing, int order,
                                      double diffraction_angle);

/**
 * @brief Linear dispersion at detector plane.
 * dx/dλ = f * m / (d * cos β)
 */
double oi_grating_linear_dispersion(double groove_spacing, int order,
                                     double diffraction_angle, double focal_length);

/**
 * @brief Reciprocal linear dispersion (plate factor) [nm/mm].
 * P = dλ/dx = d*cos(β)/(f*m) * 10^6
 */
double oi_grating_reciprocal_dispersion(double groove_spacing, int order,
                                         double diffraction_angle,
                                         double focal_length);

/**
 * @brief Free spectral range for a grating in order m.
 * FSR_λ = λ / |m|  (wavelength range before overlap with adjacent orders)
 */
double oi_grating_free_spectral_range(double wavelength, int order);

/* -----------------------------------------------------------------------------
 * L4: Resolving Power
 * ----------------------------------------------------------------------------- */

/**
 * @brief Chromatic resolving power of a grating.
 * R = λ / Δλ = m * N
 * where N = W/d is the total number of illuminated grooves,
 * W is the grating width.
 *
 * Theorem (Rayleigh criterion): Two wavelengths are resolved when
 * the principal maximum of one falls on the first minimum of the other.
 */
double oi_grating_resolving_power(const OIGrating *grating);

/**
 * @brief Resolving power of a prism.
 * R = t * |dn/dλ|
 * where t is the base length (maximum optical path difference
 * through the prism).
 */
double oi_prism_resolving_power(const OIPrism *prism);

/**
 * @brief Resolving power of Fabry-Perot etalon (already in interferometry.h,
 * but also accessible from spectroscopy context).
 * Included here for completeness of spectrometer comparison.
 */
double oi_spectrometer_resolving_power_fp(double wavelength, double finesse,
                                           double mirror_separation,
                                           double refractive_index);

/**
 * @brief Spectrometer-limited resolution (combining all effects).
 * Δλ_total = sqrt(Δλ_slit^2 + Δλ_detector^2 + Δλ_grating^2)
 */
double oi_spectrometer_total_resolution(const OIGrating *grating,
                                         const OISpectrometer *spec);

/**
 * @brief Slit-width-limited resolution.
 * Δλ_slit = w * dλ/dx = w * d*cos(β)/(f*m)
 */
double oi_spectrometer_slit_resolution(const OIGrating *grating,
                                        const OISpectrometer *spec);

/**
 * @brief Detector-pixel-limited resolution.
 * Δλ_pixel = pixel_size * dλ/dx
 */
double oi_spectrometer_pixel_resolution(const OIGrating *grating,
                                         const OISpectrometer *spec);

/* -----------------------------------------------------------------------------
 * L6: Blaze Condition & Efficiency
 * ----------------------------------------------------------------------------- */

/**
 * @brief Blaze wavelength for Littrow configuration.
 * lambda_b = 2*d*sin(theta_b) / m
 */
double oi_blaze_wavelength(double groove_spacing, double blaze_angle, int order);

/**
 * @brief Scalar grating efficiency (approximate).
 * For a blazed grating, efficiency peaks when the blaze condition is satisfied.
 * η(λ) = sinc^2(pi * (λ_b/λ - 1)) for first-order approximation.
 */
double oi_grating_efficiency_scalar(double wavelength, double blaze_wavelength);

/**
 * @brief Optimum blaze angle for given wavelength and groove density.
 * theta_b = arcsin(m * lambda / (2 * d))
 */
double oi_blaze_angle_optimum(double wavelength, double groove_spacing, int order);

/* -----------------------------------------------------------------------------
 * L6: Echelle Grating
 * ----------------------------------------------------------------------------- */

/**
 * @brief Echelle grating characteristics.
 * Uses high diffraction orders (m ~ 10-1000) with coarse grooves,
 * operated in Littrow at high blaze angle.
 */
typedef struct {
    double groove_spacing;      /**< d [m] (coarse: 10-300 lines/mm) */
    double blaze_angle;         /**< theta_b [rad] (large: >63 degrees) */
    int order;                  /**< High order m */
    double free_spectral_range; /**< FSR in current order */
    double resolving_power;     /**< R = λ/Δλ */
} OIEchelleGrating;

/**
 * @brief Echelle free spectral range in frequency [Hz].
 */
double oi_echelle_fsr_hz(double groove_spacing, double blaze_angle,
                          int order, double wavelength);

/**
 * @brief Cross-dispersion angle for echelle spectrograph.
 * Required to separate overlapping orders.
 */
double oi_echelle_cross_dispersion_angle(double echelle_blaze,
                                          double cross_groove_spacing,
                                          int echelle_order, double wavelength);

/* -----------------------------------------------------------------------------
 * L6: Prism Spectrometer
 * ----------------------------------------------------------------------------- */

/**
 * @brief Minimum deviation angle for a prism.
 * delta_min = 2*arcsin(n*sin(A/2)) - A
 * Used in spectrometers for symmetric ray path.
 */
double oi_prism_minimum_deviation(double apex_angle, double refractive_index);

/**
 * @brief Angular dispersion at minimum deviation.
 * dδ/dλ = [sin(A) / cos((A+δ_min)/2)] * dn/dλ
 */
double oi_prism_angular_dispersion(double apex_angle, double refractive_index,
                                    double dispersion_dndlambda);

/**
 * @brief Prism spectrometer design: required base length for given resolution.
 * t = R / |dn/dλ|
 */
double oi_prism_base_length_for_resolution(double resolving_power,
                                            double dispersion_dndlambda);

/* -----------------------------------------------------------------------------
 * L1: Wavenumber Conversion
 * ----------------------------------------------------------------------------- */

/** Wavelength [m] to wavenumber [cm^-1] */
double oi_wavelength_to_wavenumber(double wavelength_m);

/** Wavenumber [cm^-1] to wavelength [m] */
double oi_wavenumber_to_wavelength(double wavenumber_cm1);

/** Wavelength [m] to frequency [Hz] */
double oi_wavelength_to_frequency(double wavelength_m);

/** Frequency [Hz] to wavelength [m] */
double oi_frequency_to_wavelength(double frequency_hz);

/** Photon energy from wavelength: E = h*c/λ [J] */
double oi_photon_energy_wavelength(double wavelength_m);

/** Photon energy in eV: E[eV] = 1240 / λ[nm] */
double oi_photon_energy_ev_from_nm(double wavelength_nm);

#endif /* SPECTROSCOPY_H */
