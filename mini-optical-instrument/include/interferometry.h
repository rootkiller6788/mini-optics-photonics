/**
 * @file interferometry.h
 * @brief Interferometer types and analysis: Fabry-Perot, Michelson,
 *        Mach-Zehnder, Sagnac, Twyman-Green.
 *
 * Covers:
 * L1: Finesse, free spectral range, resolving power, OPD
 * L2: Two-beam and multiple-beam interference
 * L3: Airy function, fringe pattern analysis
 * L4: Fabry-Perot transmission formula, interference condition
 * L6: All canonical interferometer types
 *
 * Reference: Born & Wolf "Principles of Optics", Hecht "Optics" Ch.9
 * Course: MIT 8.07, Cambridge Part II Theo Phys
 */

#ifndef INTERFEROMETRY_H
#define INTERFEROMETRY_H

#include <math.h>

/* Math constants from optical_instrument.h (guard against missing system M_PI) */
#ifndef M_PI
#define M_PI    3.14159265358979323846
#endif
#ifndef M_PI_2
#define M_PI_2  1.57079632679489661923
#endif

/* -----------------------------------------------------------------------------
 * L1: Interferometer Base Types
 * ----------------------------------------------------------------------------- */

/** Type of interferometer */
typedef enum {
    INTERF_MICHELSON = 0,
    INTERF_MACH_ZEHNDER,
    INTERF_FABRY_PEROT,
    INTERF_SAGNAC,
    INTERF_TWYMAN_GREEN,
    INTERF_FIZEAU
} OIInterferometerType;

/**
 * @brief Fabry-Perot etalon parameters.
 *
 * Two parallel, partially reflecting mirrors separated by distance d
 * filled with medium of refractive index n.
 */
typedef struct {
    double mirror_separation;   /**< d: distance between mirrors [m] */
    double refractive_index;    /**< n: medium refractive index */
    double mirror_reflectance;  /**< R: power reflectivity of each mirror */
    double mirror_transmittance;/**< T: power transmittance of each mirror */
    double mirror_absorption;   /**< A: absorption per mirror (1 - R - T) */
} OIFabryPerot;

/**
 * @brief Michelson interferometer parameters.
 */
typedef struct {
    double arm1_length;         /**< L1: reference arm [m] */
    double arm2_length;         /**< L2: measurement arm [m] */
    double beam_splitter_r;     /**< BS power reflectivity */
    double beam_splitter_t;     /**< BS power transmittance */
    double wavelength;          /**< Operating wavelength [m] */
} OIMichelson;

/**
 * @brief Mach-Zehnder interferometer parameters.
 */
typedef struct {
    double arm1_length;         /**< L1 [m] */
    double arm2_length;         /**< L2 [m] */
    double phase_shift;         /**< Additional phase in arm 2 [rad] */
    double bs1_reflectance;     /**< First beam splitter R */
    double bs2_reflectance;     /**< Second beam splitter R */
} OIMachZehnder;

/**
 * @brief Sagnac interferometer parameters.
 */
typedef struct {
    double loop_area;           /**< A: enclosed area [m^2] */
    double loop_perimeter;      /**< P: optical path length [m] */
    double rotation_rate;       /**< Omega: angular velocity [rad/s] */
    double wavelength;          /**< Operating wavelength [m] */
    double refractive_index;    /**< n: medium index */
} OISagnac;

/* -----------------------------------------------------------------------------
 * L4: Fabry-Perot Transmission (Airy Function)
 * ----------------------------------------------------------------------------- */

/**
 * @brief Fabry-Perot etalon transmission (Airy function).
 *
 * T_FP = T_max / (1 + F * sin^2(delta/2))
 * where F = 4R/(1-R)^2 is the coefficient of finesse,
 * delta = (4*pi*n*d/lambda)*cos(theta) is the phase difference.
 *
 * Theorem: The transmitted intensity as a function of wavelength shows
 * sharp resonance peaks at wavelengths satisfying 2nd*cos(theta) = m*lambda.
 *
 * @param fp Fabry-Perot parameters
 * @param wavelength Vacuum wavelength [m]
 * @param angle Incidence angle [rad] (0 = normal)
 * @return Transmittance T(λ, θ) ∈ [0, 1]
 */
double oi_fp_transmission(const OIFabryPerot *fp, double wavelength, double angle);

/**
 * @brief Fabry-Perot reflectance R_FP = 1 - T_FP (no absorption).
 */
double oi_fp_reflectance(const OIFabryPerot *fp, double wavelength, double angle);

/**
 * @brief Phase difference per round trip in FP etalon.
 * delta = (4*pi*n*d/lambda)*cos(theta)
 */
double oi_fp_phase_difference(const OIFabryPerot *fp, double wavelength, double angle);

/**
 * @brief Free spectral range (FSR) of FP etalon [Hz].
 * FSR = c / (2*n*d) in frequency space.
 * FSR = lambda^2 / (2*n*d) in wavelength space.
 */
double oi_fp_fsr_hz(const OIFabryPerot *fp);
double oi_fp_fsr_wavelength(const OIFabryPerot *fp, double wavelength);

/**
 * @brief Finesse of FP etalon.
 * Reflection finesse: F_R = pi*sqrt(R)/(1-R)
 * Total finesse: 1/F_total^2 = 1/F_R^2 + 1/F_plate^2 + 1/F_diffraction^2 + ...
 */
double oi_fp_reflection_finesse(double reflectance);

/**
 * @brief Total finesse combining multiple broadening mechanisms.
 * 1/F^2 = sum(1/F_i^2)
 */
double oi_fp_total_finesse(const double *finesse_components, int n_components);

/**
 * @brief Resolving power of FP etalon.
 * R_p = lambda / Delta_lambda = m * F
 * where m = 2nd/lambda is the interference order and F is the finesse.
 */
double oi_fp_resolving_power(const OIFabryPerot *fp, double wavelength);

/**
 * @brief Instrumental line width (FWHM) of FP etalon [m].
 * Delta_lambda = FSR / F
 */
double oi_fp_linewidth(const OIFabryPerot *fp, double wavelength);

/**
 * @brief Transmission peak wavelengths for FP etalon.
 * lambda_m = 2*n*d / m  for normal incidence.
 * Fills array 'peaks' with wavelengths for orders m_start to m_end.
 */
int oi_fp_peak_wavelengths(const OIFabryPerot *fp, int m_start, int m_end,
                            double *peaks, int max_peaks);

/**
 * @brief Coefficient of finesse: F_coeff = 4R/(1-R)^2
 */
double oi_fp_coefficient_of_finesse(double reflectance);

/* -----------------------------------------------------------------------------
 * L4/L6: Michelson Interferometer
 * ----------------------------------------------------------------------------- */

/**
 * @brief Optical path difference in Michelson interferometer.
 * OPD = 2*(L2 - L1) for standard configuration.
 */
double oi_michelson_opd(const OIMichelson *mi);

/**
 * @brief Interference intensity for Michelson with monochromatic source.
 * I = I_0 * [1 + V*cos(2*pi*OPD/lambda)]
 * where V is the fringe visibility.
 */
double oi_michelson_intensity(const OIMichelson *mi, double i0, double visibility);

/**
 * @brief Fringe spacing (change in L2 producing one fringe shift).
 * Delta_L = lambda / 2
 */
double oi_michelson_fringe_spacing(double wavelength);

/**
 * @brief Number of fringes for a given mirror displacement.
 * N = 2 * displacement / lambda
 */
double oi_michelson_fringe_count(double displacement, double wavelength);

/**
 * @brief Michelson spectral resolution (Fourier transform spectroscopy).
 * Delta_sigma = 1 / (2 * L_max) in wavenumber [cm^-1]
 * where L_max is the maximum OPD.
 */
double oi_michelson_spectral_resolution(double max_opd);

/* -----------------------------------------------------------------------------
 * L6: Mach-Zehnder Interferometer
 * ----------------------------------------------------------------------------- */

/**
 * @brief Output intensities for Mach-Zehnder with 50:50 beam splitters.
 * I_out1 = (I_0/2) * (1 + cos(delta_phi))
 * I_out2 = (I_0/2) * (1 - cos(delta_phi))
 * Energy conservation: I_out1 + I_out2 = I_0.
 *
 * @param mz Mach-Zehnder parameters
 * @param i0 Input intensity
 * @param out1 Output port 1 intensity
 * @param out2 Output port 2 intensity
 */
void oi_mz_outputs(const OIMachZehnder *mz, double i0, double *out1, double *out2);

/**
 * @brief Phase difference in Mach-Zehnder.
 * delta_phi = (2*pi/lambda)*(L1 - L2) + phi_shift
 */
double oi_mz_phase_difference(const OIMachZehnder *mz);

/**
 * @brief Visibility at MZ output ports for 50:50 BS.
 * At each output port V = 1 for equal arm lengths (ideal case).
 */
double oi_mz_visibility(void);

/* -----------------------------------------------------------------------------
 * L6: Sagnac Interferometer
 * ----------------------------------------------------------------------------- */

/**
 * @brief Sagnac phase shift due to rotation.
 * delta_phi = (8*pi*A*Omega) / (lambda*c)
 * where A is the enclosed area, Omega is the rotation rate.
 * Theorem (Sagnac 1913): The phase shift is proportional to the rotation
 * rate and enclosed area, independent of the shape of the loop.
 */
double oi_sagnac_phase_shift(const OISagnac *sg);

/**
 * @brief Sagnac scale factor (phase shift per unit rotation rate).
 * SF = 8*pi*A / (lambda*c)  [rad/(rad/s)]
 */
double oi_sagnac_scale_factor(const OISagnac *sg);

/**
 * @brief Minimum detectable rotation rate (shot-noise limited).
 * Omega_min = (lambda*c)/(8*pi*A) * sqrt(h*c*B/(lambda*P*eta))
 * where B is bandwidth, P is power, eta is quantum efficiency.
 */
double oi_sagnac_min_rotation(const OISagnac *sg, double optical_power,
                               double bandwidth, double quantum_efficiency);

/* -----------------------------------------------------------------------------
 * L5: Interferogram Analysis
 * ----------------------------------------------------------------------------- */

/**
 * @brief Compute interferogram for two-beam interference (generic).
 * I(x) = I_0 * [1 + V * cos(2*pi*sigma*x + phi)]
 * where sigma = 1/lambda is the wavenumber, x is the OPD.
 */
double oi_interferogram(double i0, double visibility, double wavenumber,
                         double opd, double phase);

/**
 * @brief Fringe contrast envelope for extended source.
 * For a source of angular radius alpha, the fringe visibility is:
 * V = |sinc(pi*alpha^2*OPD/(2*lambda))|
 * Used in stellar interferometry (Michelson stellar interferometer).
 */
double oi_fringe_contrast_extended(double angular_radius, double opd,
                                    double wavelength);

/**
 * @brief Temporal coherence length L_c = lambda^2 / Delta_lambda.
 * Determines maximum OPD for observable fringes.
 */
double oi_coherence_length(double wavelength, double bandwidth);

/**
 * @brief Spatial coherence area from van Cittert-Zernike theorem.
 * A_coh = (lambda^2 * R^2) / (pi * a^2)
 * for a uniform incoherent source of radius a at distance R.
 */
double oi_coherence_area(double wavelength, double distance, double source_radius);

#endif /* INTERFEROMETRY_H */
