/**
 * @file polarization.h
 * @brief Polarization optics: Jones calculus, Mueller calculus, Stokes parameters.
 *
 * Covers:
 * L1: Jones vector, Stokes vector, Mueller matrix, polarization ellipse
 * L2: Polarization states (linear, circular, elliptical), birefringence
 * L3: Jones calculus (2x2 complex), Mueller calculus (4x4 real)
 * L4: Malus's law, Fresnel equations for polarization
 * L6: Polarizer, wave plate (QWP/HWP), optical activity/rotator
 *
 * Reference: Hecht "Optics" Ch.8, Goldstein "Polarized Light" (3rd ed)
 * Course: MIT 8.07, Caltech Ph 135
 */

#ifndef POLARIZATION_H
#define POLARIZATION_H

#include <math.h>
#include <complex.h>

/* Math constants from optical_instrument.h (guard against missing system M_PI) */
#ifndef M_PI
#define M_PI    3.14159265358979323846
#endif
#ifndef M_PI_2
#define M_PI_2  1.57079632679489661923
#endif

/* -----------------------------------------------------------------------------
 * L1: Polarization State Types
 * ----------------------------------------------------------------------------- */

/** Polarization state classification */
typedef enum {
    POL_UNPOLARIZED = 0,
    POL_LINEAR_HORIZONTAL,
    POL_LINEAR_VERTICAL,
    POL_LINEAR_45,
    POL_LINEAR_135,
    POL_CIRCULAR_RIGHT,
    POL_CIRCULAR_LEFT,
    POL_ELLIPTICAL_GENERAL
} OIPolarizationType;

/**
 * @brief Jones vector: 2-element complex vector representing
 * fully polarized monochromatic light.
 * E = [E_x * exp(i*phi_x), E_y * exp(i*phi_y)]^T
 */
typedef struct {
    double complex ex;
    double complex ey;
} OIJonesVector;

/**
 * @brief Jones matrix: 2x2 complex matrix.
 * J_out = J_matrix * J_in
 */
typedef struct {
    double complex m11, m12;
    double complex m21, m22;
} OIJonesMatrix;

/**
 * @brief Stokes vector: 4-element real vector [I, Q, U, V]^T.
 */
typedef struct {
    double s0;  /* Total intensity I */
    double s1;  /* Q parameter: I_0 - I_90 */
    double s2;  /* U parameter: I_45 - I_135 */
    double s3;  /* V parameter: I_RCP - I_LCP */
} OIStokesVector;

/**
 * @brief Mueller matrix: 4x4 real matrix for partially polarized light.
 */
typedef struct {
    double m[4][4];
} OIMuellerMatrix;

/**
 * @brief Polarization ellipse parameters.
 */
typedef struct {
    double major_axis;
    double minor_axis;
    double orientation;
    double ellipticity;
    double handedness;
} OIPolarizationEllipse;

/* -----------------------------------------------------------------------------
 * L1: Jones Vector Constructors
 * ----------------------------------------------------------------------------- */

OIJonesVector oi_jones_linear(double theta);
OIJonesVector oi_jones_rcp(void);
OIJonesVector oi_jones_lcp(void);
OIJonesVector oi_jones_elliptical(double chi, double delta);
OIJonesVector oi_jones_normalize(OIJonesVector j);
double oi_jones_intensity(OIJonesVector j);
double oi_jones_phase_difference(OIJonesVector j);

/* -----------------------------------------------------------------------------
 * L3: Jones Matrix Constructors
 * ----------------------------------------------------------------------------- */

OIJonesMatrix oi_jones_identity(void);
OIJonesMatrix oi_jones_polarizer(double theta);
OIJonesMatrix oi_jones_waveplate(double retardance, double fast_axis);
OIJonesMatrix oi_jones_qwp(double fast_axis);
OIJonesMatrix oi_jones_hwp(double fast_axis);
OIJonesMatrix oi_jones_rotator(double angle);
OIJonesMatrix oi_jones_diattenuator(double px, double py);
OIJonesVector oi_jones_apply(OIJonesMatrix m, OIJonesVector v);
OIJonesMatrix oi_jones_compose(OIJonesMatrix m1, OIJonesMatrix m2);
OIJonesMatrix oi_jones_fresnel_reflection(double rs, double rp);

/* -----------------------------------------------------------------------------
 * L4: Malus's Law
 * ----------------------------------------------------------------------------- */

double oi_malus_law(double i0, double angle_rad);
double oi_malus_two_polarizers(double i0, double theta_polarizer, double theta_analyzer);
double oi_malus_three_polarizers(double i0, double t1, double t2, double t3);
double oi_extinction_ratio(double t_parallel, double t_crossed);
double oi_degree_of_polarization(OIStokesVector s);

/* -----------------------------------------------------------------------------
 * L1: Stokes Vector Methods
 * ----------------------------------------------------------------------------- */

OIStokesVector oi_stokes_unpolarized(double intensity);
OIStokesVector oi_stokes_linear(double intensity, double theta);
OIStokesVector oi_stokes_rcp(double intensity);
OIStokesVector oi_stokes_lcp(double intensity);
OIStokesVector oi_stokes_from_jones(OIJonesVector j);
OIStokesVector oi_stokes_normalize(OIStokesVector s);

/* -----------------------------------------------------------------------------
 * L3: Mueller Matrix Methods
 * ----------------------------------------------------------------------------- */

OIMuellerMatrix oi_mueller_identity(void);
OIMuellerMatrix oi_mueller_polarizer(double theta);
OIMuellerMatrix oi_mueller_waveplate(double retardance, double fast_axis);
OIMuellerMatrix oi_mueller_diattenuator(double k1, double k2, double axis_angle);
OIMuellerMatrix oi_mueller_depolarizer(double depolarization_factor);
OIStokesVector oi_mueller_apply(OIMuellerMatrix m, OIStokesVector s);
OIMuellerMatrix oi_mueller_compose(OIMuellerMatrix m1, OIMuellerMatrix m2);
OIMuellerMatrix oi_mueller_from_jones(OIJonesMatrix jm);

/* -----------------------------------------------------------------------------
 * L1: Polarization Ellipse Analysis
 * ----------------------------------------------------------------------------- */

OIPolarizationEllipse oi_polarization_ellipse(OIJonesVector j);
double oi_polarization_azimuth(OIStokesVector s);
double oi_polarization_ellipticity_angle(OIStokesVector s);

/* -----------------------------------------------------------------------------
 * L6: Wave Plate Physics
 * ----------------------------------------------------------------------------- */

double oi_waveplate_retardance(double delta_n, double thickness, double wavelength);
double oi_qwp_thickness(double wavelength, double delta_n);
double oi_hwp_thickness(double wavelength, double delta_n);
int oi_waveplate_order(double delta_n, double thickness, double wavelength);
double oi_waveplate_thermal_sensitivity(double delta_n, double d_delta_n_dT,
                                         double thickness, double alpha_thermal,
                                         double wavelength);

/* -----------------------------------------------------------------------------
 * L3: Poincare Sphere
 * ----------------------------------------------------------------------------- */

typedef struct {
    double longitude;
    double latitude;
    double radius;
} OIPoincarePoint;

OIPoincarePoint oi_poincare_from_stokes(OIStokesVector s);
OIPoincarePoint oi_poincare_orthogonal(OIPoincarePoint p);

#endif /* POLARIZATION_H */
