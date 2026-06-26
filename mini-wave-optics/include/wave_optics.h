/**
 * wave_optics.h - Core type definitions and constants for wave optics
 *
 * Reference:
 *   Hecht, "Optics", 5th ed., Ch.2-13
 *   Born & Wolf, "Principles of Optics", 7th ed., Ch.1-10
 *   Goodman, "Introduction to Fourier Optics", 4th ed., Ch.3-6
 *   Saleh & Teich, "Fundamentals of Photonics", 3rd ed., Ch.2-5
 *   MIT 8.07 - Electromagnetism II
 *
 * L1 Definitions: Plane/spherical/Gaussian wave, wave vector k, angular
 *   frequency omega, wavelength lambda, complex amplitude, irradiance,
 *   Jones vector, Stokes parameters, coherence function, fringe visibility,
 *   grating equation, Fresnel number, Rayleigh range, Gouy phase
 * L2 Core Concepts: Superposition, interference, diffraction, polarization,
 *   coherence, Fourier optics, thin-film interference, multiple-beam
 *   interference, Huygens-Fresnel principle
 * L3 Mathematical Structures: Complex phasors, Jones 2x1 vectors, Stokes
 *   4-vectors, Mueller 4x4 matrices, ABCD 2x2 matrices, Fourier transforms,
 *   convolution, Fresnel integrals, Bessel functions
 */

#ifndef WAVE_OPTICS_H
#define WAVE_OPTICS_H

#include <stddef.h>
#include <stdint.h>
#include <math.h>
#include <complex.h>

/* Physical constants (CODATA 2018) */
#define WO_C        2.99792458e8       /* Speed of light in vacuum [m/s] */
#define WO_EPS0     8.8541878128e-12   /* Vacuum permittivity [F/m] */
#define WO_MU0      1.25663706212e-6   /* Vacuum permeability [N/A^2] */
#define WO_H        6.62607015e-34     /* Planck constant [J.s] */
#define WO_HBAR     1.054571817e-34    /* Reduced Planck constant [J.s] */
#define WO_KB       1.380649e-23       /* Boltzmann constant [J/K] */
#define WO_EC       1.602176634e-19    /* Electron charge [C] */
#define WO_ME       9.1093837015e-31   /* Electron mass [kg] */
#define WO_A0       5.29177210903e-11  /* Bohr radius [m] */

/* Wavefront geometry classification */
typedef enum {
    WO_WAVE_PLANE      = 0,
    WO_WAVE_SPHERICAL  = 1,
    WO_WAVE_CYLINDRICAL= 2,
    WO_WAVE_GAUSSIAN   = 3,
    WO_WAVE_EVANESCENT = 4,
    WO_WAVE_STANDING   = 5,
    WO_WAVE_VORTEX     = 6
} WO_WaveType;

/* Polarization state classification */
typedef enum {
    WO_POL_UNPOLARIZED     = 0,
    WO_POL_LINEAR_H        = 1,
    WO_POL_LINEAR_V        = 2,
    WO_POL_LINEAR_45       = 3,
    WO_POL_LINEAR_135      = 4,
    WO_POL_CIRCULAR_R      = 5,
    WO_POL_CIRCULAR_L      = 6,
    WO_POL_ELLIPTICAL      = 7,
    WO_POL_RADIAL          = 8,
    WO_POL_AZIMUTHAL       = 9
} WO_Polarization;

/* Diffraction regime */
typedef enum {
    WO_DIFFR_FRAUNHOFER = 0,
    WO_DIFFR_FRESNEL    = 1,
    WO_DIFFR_TRANSITION = 2
} WO_DiffractionRegion;

/* Wave parameters struct: psi(r,t) = A exp[i(k.r - omega t + phi0)] */
typedef struct {
    double complex amplitude;
    double kx, ky, kz;
    double omega;
    double phi0;
    double wavelength;
    double frequency;
    double period;
    WO_WaveType type;
} WO_WaveParams;

/* Jones vector for fully polarized light */
typedef struct {
    double complex Ex;
    double complex Ey;
} WO_JonesVector;

/* Stokes parameters: S = [I_total, Q, U, V]^T */
typedef struct {
    double I_total;
    double Q;
    double U;
    double V;
} WO_StokesVector;

/* Mueller matrix: 4x4 real */
typedef struct {
    double m[4][4];
} WO_MuellerMatrix;

/* Gaussian beam parameters (TEM00) */
typedef struct {
    double w0;
    double wavelength;
    double z_R;
    double divergence;
    double z_position;
    double w_z;
    double R_z;
    double gouy_phase;
    double M2;
} WO_GaussianBeam;

/* Coherence parameters */
typedef struct {
    double tau_c;
    double l_c;
    double l_spatial;
    double delta_nu;
    double coherence_area;
    double degree_coherence;
    double fringe_visibility;
} WO_CoherenceState;

/* Interference pattern parameters */
typedef struct {
    double I_max;
    double I_min;
    double visibility;
    double fringe_spacing;
    int    n_fringes;
    double phase_shift;
} WO_InterferencePattern;

/* Diffraction grating specification */
typedef struct {
    int    N_lines;
    double d;
    double blaze_angle;
    double groove_depth;
    int    is_blazed;
    int    is_reflection;
    int    max_order;
    double wavelength;
} WO_Grating;

/* Thin film layer */
typedef struct {
    double n;
    double kappa;
    double d;
    double theta;
} WO_ThinFilm;

/* Multi-layer thin film stack */
typedef struct {
    WO_ThinFilm *layers;
    int          N;
    double       n_inc;
    double       n_sub;
    double       lambda0;
    double       theta0;
} WO_LayerStack;

/* ABCD matrix for paraxial optics */
typedef struct {
    double A, B, C, D;
} WO_ABCDMatrix;

/* Spatial frequency coordinates */
typedef struct {
    double fx, fy;
    double u, v;
} WO_SpatialFrequency;

/* Transfer functions */
typedef struct {
    double complex coherent_ATF;
    double         MTF;
    double complex PTF;
    double         cutoff_frequency;
} WO_TransferFunction;

/* ========== API declarations ========== */

/* wave_propagation.c */
double complex wave_value_1d(const WO_WaveParams *params, double x, double t);
double complex wave_value_3d(const WO_WaveParams *params, double x, double y, double z, double t);
double wave_irradiance(double complex amplitude, double n);
double wave_intensity(double complex amplitude);
double wave_phase(double complex amplitude);
double complex spherical_wave_3d(double r, double t, const WO_WaveParams *params);
double complex cylindrical_wave_2d(double rho, double t, const WO_WaveParams *params);
double complex standing_wave_1d(const WO_WaveParams *params, double x, double t);
double complex evanescent_wave_1d(double x, double t, double k, double kappa, double omega, double phi0);
double wave_vector_magnitude(double kx, double ky, double kz);
double wavelength_from_k(double k);
double k_from_wavelength(double lambda);
double frequency_from_omega(double omega);
double omega_from_wavelength(double lambda);
double wave_velocity_phase(double omega, double k);
double wave_velocity_group(double domega_dk);
double fresnel_number(double a, double lambda, double z);
WO_DiffractionRegion wo_classify_diffraction(double N_F);
double critical_distance(double a, double lambda);
void wo_wave_params_init(WO_WaveParams *p, double complex A, double kx, double ky, double kz, double omega, double phi0);

/* interference.c */
double two_wave_interference(double I1, double I2, double delta_phi);
double young_fringe_intensity(double d, double lambda, double theta, double I0);
double young_fringe_position(int m, double lambda, double L, double d);
double fringe_visibility(double I_max, double I_min);
double thin_film_reflectance(double n_film, double n_sub, double n_inc, double d, double lambda, double theta_i);
int thin_film_max_reflectance(double n_film, double d, double lambda, double theta_t, int order);
double newton_rings_radius(int m, double lambda, double R_curv);
double michelson_path_difference(double d1, double d2);
double michelson_fringe_count(double delta_L, double lambda);
void fabry_perot_response(double R, double d, double n, double lambda, double theta_i, double *T, double *Fcoeff, double *finesse);
double fabry_perot_free_spectral_range(double d, double n, double theta_t);
double fabry_perot_finesse(double R);
double fabry_perot_resolving_power(double R, double d, double n, double lambda);
void mach_zehnder_output(double phi_s, double *I_out1, double *I_out2);

/* diffraction.c */
double single_slit_intensity(double a, double lambda, double theta, double I0);
double single_slit_minima_angle(int n, double a, double lambda);
double n_slit_intensity(int N, double a, double d, double lambda, double theta, double I0);
double circular_aperture_intensity(double D, double lambda, double theta, double I0);
double airy_disk_radius(double lambda, double D);
double rayleigh_resolution_angle(double lambda, double D);
double rectangular_aperture_intensity(double a, double b, double lambda, double theta_x, double theta_y, double I0);
double grating_principal_maxima(int m, double d, double lambda, double theta_i);
double grating_resolving_power(int m, int N);
double grating_free_spectral_range(double lambda, int m);
double grating_angular_dispersion(int m, double d, double theta);
void fresnel_integrals(double v, double *cv, double *sv);
double fresnel_straight_edge_intensity(double v0, double I0);

/* polarization.c */
WO_JonesVector jones_vector_create(double complex Ex, double complex Ey);
double jones_intensity(const WO_JonesVector *J);
WO_JonesVector jones_normalize(const WO_JonesVector *J);
void jones_linear_polarizer(double phi, double m[2][2]);
void jones_waveplate(double phi, double delta, double m[2][2]);
void jones_rotator(double theta, double m[2][2]);
WO_JonesVector jones_apply_matrix(const double m[2][2], const WO_JonesVector *J);
WO_StokesVector jones_to_stokes(const WO_JonesVector *J);
WO_JonesVector stokes_to_jones(const WO_StokesVector *S);
double stokes_degree_of_polarization(const WO_StokesVector *S);
double stokes_angle_of_polarization(const WO_StokesVector *S);
double stokes_ellipticity_angle(const WO_StokesVector *S);
void mueller_identity(WO_MuellerMatrix *M);
void mueller_linear_polarizer(double theta, WO_MuellerMatrix *M);
void mueller_waveplate(double phi, double delta, WO_MuellerMatrix *M);
WO_StokesVector mueller_apply(const WO_MuellerMatrix *M, const WO_StokesVector *Sin);
void mueller_mul(const WO_MuellerMatrix *M1, const WO_MuellerMatrix *M2, WO_MuellerMatrix *Mout);
double malus_law(double I0, double theta);
double brewster_angle(double n1, double n2);

/* coherence.c */
double temporal_coherence_length(double c, double delta_nu);
double coherence_length_from_bandwidth(double lambda, double delta_lambda);
double spatial_coherence_width(double lambda, double R, double D);
double fringe_visibility_from_coherence(double gamma, double I1, double I2);
double coherence_time_from_linewidth(double delta_nu);
double self_coherence_lorentzian(double tau, double tau_c, double I0);
double self_coherence_gaussian(double tau, double tau_c, double I0);
void van_cittert_zernike_uniform(const double *source, int Ns, double lambda, double z, double *gamma_out, int Ng);

/* fresnel.c */
double complex fresnel_rs(double n1, double n2, double theta_i);
double complex fresnel_rp(double n1, double n2, double theta_i);
double complex fresnel_ts(double n1, double n2, double theta_i);
double complex fresnel_tp(double n1, double n2, double theta_i);
double fresnel_reflectance(double n1, double n2, double theta_i, int is_p_pol);
double fresnel_transmittance(double n1, double n2, double theta_i, int is_p_pol);
double snell_law(double n1, double n2, double theta_i);
double critical_angle(double n1, double n2);
void fresnel_TIR_phase_shifts(double n1, double n2, double theta_i, double *delta_s, double *delta_p);
void characteristic_matrix_1layer(const WO_ThinFilm *film, double lambda, double complex m[2][2]);
void characteristic_matrix_multilayer(const WO_LayerStack *stack, double complex m[2][2]);
void multilayer_reflectance_transmittance(const WO_LayerStack *stack, double *R, double *T);

/* fourier_optics.c */
void fourier_transform_1d(const double complex *f, double complex *F, size_t N);
void convolution_1d(const double *f, size_t Nf, const double *g, size_t Ng, double *result);
void angular_spectrum_propagate(const double complex *field_in, double complex *field_out, size_t N, double dx, double lambda, double z);
double coherent_transfer_function(double fx, double fy, double D, double lambda, double z);
double mtf_diffraction_limited(double nu);
double cutoff_frequency_circular(double D, double lambda, double z);
double otf_strehl_ratio(const double *wavefront_errors, int N);

/* gaussian_beam.c */
void gaussian_beam_init(WO_GaussianBeam *beam, double w0, double lambda, double M2);
void gaussian_beam_propagate(WO_GaussianBeam *beam, double dz);
void gaussian_beam_set_position(WO_GaussianBeam *beam, double z);
double gaussian_beam_intensity_axial(const WO_GaussianBeam *beam, double z);
double gaussian_beam_intensity_radial(const WO_GaussianBeam *beam, double r, double z);
void gaussian_beam_focus(const WO_GaussianBeam *beam_in, double f, WO_GaussianBeam *beam_out);
void gaussian_beam_abcd_transform(WO_GaussianBeam *beam, const WO_ABCDMatrix *abcd);
double gaussian_beam_m2(double w0, double theta_div, double lambda);

/* optical_elements.c */
void abcd_free_space(double d, WO_ABCDMatrix *m);
void abcd_thin_lens(double f, WO_ABCDMatrix *m);
void abcd_dielectric_interface(double n1, double n2, WO_ABCDMatrix *m);
void abcd_mul(const WO_ABCDMatrix *A, const WO_ABCDMatrix *B, WO_ABCDMatrix *C);
double abcd_magnification(const WO_ABCDMatrix *m);

#endif /* WAVE_OPTICS_H */
