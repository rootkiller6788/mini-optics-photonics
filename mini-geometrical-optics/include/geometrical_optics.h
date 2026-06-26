/**
 * mini-geometrical-optics -- Geometrical Optics C Library
 *
 * References: MIT 8.07 EM II | Hecht "Optics" Ch.4-6
 *             Born & Wolf "Principles of Optics" Ch.1-5
 *             Goodman "Introduction to Fourier Optics" Ch.1-4
 *             Siegman "Lasers" Ch.15 (ABCD matrices)
 *             Welford "Aberrations of Optical Systems"
 *
 * Knowledge Coverage: L1 Definitions through L8 Advanced Topics
 *
 * Conventions:
 *   - All angles in radians (rad)
 *   - All lengths in consistent units (typically mm)
 *   - Sign: light propagates left->right, R>0 = center of curvature right
 *   - Refractive index n >= 1.0 (vacuum n=1.0)
 */

#ifndef GEOMETRICAL_OPTICS_H
#define GEOMETRICAL_OPTICS_H

#define _USE_MATH_DEFINES
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifndef M_PI_2
#define M_PI_2 1.57079632679489661923
#endif

#include <stdlib.h>
#include <string.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================
 * L1: Core Definitions
 * ================================================================ */

#define GO_C_LIGHT        299792458.0
#define GO_EPS0           8.8541878128e-12
#define GO_MU0            1.25663706212e-6

typedef struct {
    double y;    /**< ray height (mm) */
    double nu;   /**< optical direction cosine n*u */
} OpticalRay;

typedef struct {
    double n_d;       /**< d-line index (587.56nm) */
    double n_F;       /**< F-line index (486.13nm) */
    double n_C;       /**< C-line index (656.27nm) */
    double v_d;       /**< Abbe number */
    char   name[64];
} OpticalMaterial;

typedef enum {
    SURFACE_FLAT       = 0,
    SURFACE_SPHERICAL  = 1,
    SURFACE_ASPHERIC   = 2,
    SURFACE_PARABOLIC  = 3
} SurfaceType;

typedef struct {
    SurfaceType type;
    double R;
    double n_prev;
    double n_next;
    double thickness;
    double aperture;
    double conic;
    int    is_stop;
} OpticalSurface;

typedef struct {
    OpticalSurface *surfaces;
    int             num_surfaces;
    double          object_distance;
    double          effective_focal;
    double          back_focal;
    double          f_number;
    double          field_angle;
} OpticalSystem;

typedef enum {
    LENS_BICONVEX      = 0,
    LENS_PLANO_CONVEX  = 1,
    LENS_POS_MENISCUS  = 2,
    LENS_BICONCAVE     = 3,
    LENS_PLANO_CONCAVE = 4,
    LENS_NEG_MENISCUS  = 5
} LensType;

typedef struct {
    LensType type;
    double   R1, R2;
    double   thickness;
    double   n;
    double   diameter;
} Lens;

typedef enum {
    POLARIZATION_S = 0,
    POLARIZATION_P = 1
} Polarization;

typedef struct {
    double r, t;
    double R, T;
} FresnelCoeff;

typedef struct {
    double spherical;
    double coma;
    double astigmatism;
    double field_curv;
    double distortion;
} SeidelAberrations;

typedef struct {
    double h;
    double omega;
} FieldPosition;

typedef struct {
    double x, y;
    double dx, dy;
    double opl;
} RayTraceResult;

/* L5: ABCD Matrix */
typedef struct {
    double A, B, C, D;
} ABCDMatrix;


/* ================================================================
 * L4: Snell / Fresnel / TIR (core.c)
 * ================================================================ */
double go_snell_refraction(double n1, double theta1, double n2);
int    go_snell_vector(const double v_in[3], const double n_hat[3],
                       double n1, double n2, double v_out[3]);
double go_critical_angle(double n1, double n2);
double go_brewster_angle(double n1, double n2);
double go_fresnel_r_s(double n1, double n2, double theta1);
double go_fresnel_t_s(double n1, double n2, double theta1);
double go_fresnel_r_p(double n1, double n2, double theta1);
double go_fresnel_t_p(double n1, double n2, double theta1);
FresnelCoeff go_fresnel_full(double n1, double n2, double theta1,
                             Polarization pol);
double go_power_reflectance(double n1, double n2, double theta1,
                            Polarization pol);
double go_power_transmittance(double n1, double n2, double theta1,
                              Polarization pol);
double go_normal_reflectance(double n1, double n2);
double go_evanescent_penetration(double lambda, double n1, double n2,
                                 double theta1);

/* L4: Lens Imaging / Mirrors (lens.c) */
double go_lens_maker_thin(double n, double R1, double R2);
double go_lens_maker_thick(double n_lens, double n_med,
                           double R1, double R2, double d);
double go_thin_lens_image_distance(double s_o, double f);
double go_newtonian_image_distance(double x_o, double f);
double go_lateral_magnification(double s_i, double s_o);
double go_angular_magnification(double s_i, double s_o);
double go_longitudinal_magnification(double s_i, double s_o);
double go_spherical_mirror_focal(double R);
double go_mirror_image_distance(double s_o, double f);
double go_mirror_magnification(double s_i, double s_o);
void   go_thick_lens_cardinal_points(double n_lens, double n_med,
              double R1, double R2, double d,
              double *P, double *P_prime, double *f_eff);
double go_two_lens_equivalent_focal(double f1, double f2, double d);

/* L5: ABCD Matrices (ray_matrix.c) */
ABCDMatrix go_abcd_identity(void);
ABCDMatrix go_abcd_translation(double t, double n);
ABCDMatrix go_abcd_refraction_spherical(double R, double n_prev,
                                        double n_next);
ABCDMatrix go_abcd_refraction_flat(double n_prev, double n_next);
ABCDMatrix go_abcd_thin_lens(double f);
ABCDMatrix go_abcd_mirror(double R);
ABCDMatrix go_abcd_compose(ABCDMatrix M1, ABCDMatrix M2);
double     go_abcd_determinant(ABCDMatrix M);
OpticalRay go_abcd_apply(ABCDMatrix M, OpticalRay ray);
double     go_abcd_effective_focal(ABCDMatrix M);
void       go_abcd_principal_planes(ABCDMatrix M, double n_in, double n_out,
                                    double *h1, double *h2);
int        go_abcd_is_focusing(ABCDMatrix M);

/* L5: Paraxial Ray Tracing (ray_trace.c) */
int go_paraxial_trace(OpticalRay ray_init,
    const OpticalSurface surfaces[], int n_surf, double heights[]);
int go_marginal_ray_trace(const OpticalSurface surfaces[], int n_surf,
                          double heights[], double pupil_radius);
int go_chief_ray_trace(const OpticalSurface surfaces[], int n_surf,
                       double heights[], double field_angle);

/* L6: Canonical Systems (lens_system.c) */
double go_telescope_keplerian_magnification(double f_obj, double f_eye);
double go_telescope_galilean_magnification(double f_obj, double f_eye);
double go_telescope_length(double f_obj, double f_eye);
double go_telescope_exit_pupil(double D_entrance, double magnification);
double go_microscope_total_magnification(double f_obj, double f_eye,
                                         double tube_length);
double go_microscope_objective_magnification(double f_obj,
                                             double tube_length);
double go_microscope_resolution(double lambda, double NA);
double go_camera_object_distance(double s_i, double f);
double go_camera_fov(double sensor_diag, double f);
double go_schematic_eye_image_height(double f_eye, double n_vitreous,
                                     double omega);
double go_eye_near_point(double accommodation_D, double far_point_m);
double go_eye_far_point(double refractive_error_D);
double go_n_lens_equivalent_focal(const double focal_lengths[],
    const double separations[], int n_lenses);
double go_optimal_lens_bending(double n, double s_o, double s_i);

/* L8: Aberrations (aberrations.c) */
double go_spherical_aberration_longitudinal(double a, double h, double f);
double go_spherical_aberration_transverse(double a, double h,
                                          double s_i, double f);
double go_coma_tangential(double C, double omega, double h);
double go_coma_sagittal(double C, double omega, double h);
void   go_astigmatism(double A, double omega,
                      double *delta_s, double *delta_t);
double go_field_curvature_radius(double P, double f, double omega);
double go_distortion_relative(double D, double omega);
double go_chromatic_longitudinal(double f, double v_d);
double go_chromatic_lateral(double h, double v_d);
void   go_achromatic_doublet(double phi_total, double v1, double v2,
                             double *phi1, double *phi2);
SeidelAberrations go_seidel_coefficients(
    const OpticalSurface surfaces[], int n_surf,
    double object_distance, double field_angle);
double go_zernike(int j, double rho, double theta);
double go_rms_wavefront_error(const double zernike_coeffs[9]);

/* L2/L5: Aperture (aperture.c) */
double go_f_number(double f, double D);
double go_numerical_aperture(double n, double theta);
double go_na_from_fnumber(double f_number);
double go_fnumber_from_na(double NA);
double go_acceptance_angle(double NA, double n_medium);
double go_depth_of_field_near(double s, double f, double N, double c);
double go_depth_of_field_far(double s, double f, double N, double c);
double go_depth_of_focus(double N, double c, double M);
double go_hyperfocal_distance(double f, double N, double c);
double go_rayleigh_criterion_angle(double lambda, double D);
double go_rayleigh_criterion_line(double lambda, double f_number);
double go_airy_disk_radius(double lambda, double f_number);
double go_mtf_diffraction_limited(double nu, double lambda,
                                  double f_number);
double go_strehl_ratio(double rms_wavefront_error);
double go_spot_rms_radius(double spherical_coeff, double h_max,
                          double f_number);

/* L2: OPL / Fermat */
double go_optical_path_length(const double distances[],
    const double indices[], int len);
double go_fermat_minimum_opl(double n1, double n2,
    double h1, double h2, double d1, double d2);


/* Additional aperture/lens functions */
double go_entrance_pupil_diameter(double f, double f_number);
double go_working_fnumber(double f_number_inf, double magnification);
double go_effective_fnumber(double f, double D, double s_i);
double go_optical_invariant(double n, double h, double omega);
double go_diffraction_fwhm(double lambda, double f_number);
double go_mtf_defocused(double nu, double lambda, double f_number,
                        double defocus_mm);
double go_nyquist_pixel_size(double lambda, double f_number);
double go_image_irradiance_relative(double f_number, double magnification);
double go_cos4_falloff(double omega);
double go_total_track(double s_o, double s_i);
double go_minimum_total_track(double f, double M);

/* Additional ray trace functions */
int go_finite_conjugate_trace(OpticalRay ray_init,
    const OpticalSurface surfaces[], int n_surf,
    double heights[], double *image_distance);
int go_reverse_ray_trace(OpticalRay ray_image,
    const OpticalSurface surfaces[], int n_surf,
    double heights[]);

/* Additional lens system functions */
double go_microscope_depth_of_field(double lambda, double NA, double n_med);
double go_telescope_resolving_power(double D_mm);
double go_camera_exposure_time(double EV100, double f_number, double ISO);
double go_eye_retinal_illuminance(double luminance, double pupil_diameter);
double go_snell_window_angle(double n_water);


/* Additional utility functions */
double go_eikonal_gradient_sq(const double S[], int nx, int ny,
                              double dx, double dy, int idx);
double go_ray_deflection_grin(double n0, double dn_dy, double dz);
double go_surface_sag_spherical(double r, double R);
double go_surface_sag_asphere(double r, double R, double k,
                              const double A[], int n_asphere);
double go_linear_interpolate(const double x[], const double y[],
                             int n, double x_target);

/* Additional lens functions */
double go_thick_lens_f_from_cardinal(double P, double P_prime, double d_pp);
void   go_thick_lens_nodal_points(double P, double P_prime, double f,
                                  double n_obj, double n_img,
                                  double *N, double *N_prime);
double go_lens_power_diopters(double f_mm);
double go_lens_f_from_diopters(double phi_D);
double go_magnification_from_focal(double f, double s_o);
double go_thick_lens_hh_prime(double n_lens, double n_med,
                              double R1, double R2, double d);

/* Additional core functions */
double go_unpolarized_reflectance(double n1, double n2, double theta1);
double go_reflected_polarization_degree(double n1, double n2,
                                        double theta1);

/* Additional ray trace functions */
int go_skew_ray_trace(double x0, double y0, double dx0, double dy0,
    const OpticalSurface surfaces[], int n_surf,
    double x_heights[], double y_heights[]);
int go_finite_conjugate_trace(OpticalRay ray_init,
    const OpticalSurface surfaces[], int n_surf,
    double heights[], double *image_distance);
int go_reverse_ray_trace(OpticalRay ray_image,
    const OpticalSurface surfaces[], int n_surf,
    double heights[]);

/* Additional lens system functions */
double go_microscope_depth_of_field(double lambda, double NA, double n_med);
double go_telescope_resolving_power(double D_mm);
double go_camera_exposure_time(double EV100, double f_number, double ISO);
double go_eye_retinal_illuminance(double luminance, double pupil_diameter);
double go_snell_window_angle(double n_water);
double go_entrance_pupil_position(double stop_position, double f_front);
double go_exit_pupil_position(double stop_position_from_last, double f_rear);
double go_telecentricity_angle(double exit_pupil_distance,
                               double image_height);

/* Optical materials functions */
double go_sellmeier_index(const double B[], const double C[],
                          int n_terms, double lambda_um);
double go_cauchy_index(double A, double B, double C, double lambda_um);
double go_abbe_number(double n_d, double n_F, double n_C);
double go_partial_dispersion(double n_x, double n_y,
                             double n_F, double n_C);
double go_refractive_index_air(double lambda_um, double T_C,
                               double P_Pa);
int    go_glass_map_classification(double n_d, double v_d);
double go_thermal_dn_dt(double n, double v_d, double T_C);
double go_stress_birefringence(double stress_pa, double K_brewsters);
double go_glass_bk7_index(double lambda_um);
double go_glass_f2_index(double lambda_um);
double go_glass_sf11_index(double lambda_um);
double go_glass_fused_silica_index(double lambda_um);
double go_glass_caf2_index(double lambda_um);
double go_glass_sapphire_index(double lambda_um);
double go_glass_znse_index(double lambda_um);
double go_glass_germanium_index(double lambda_um);

/* Utility */
double go_deg2rad(double deg);
double go_rad2deg(double rad);
double go_safe_asin(double x);
double go_golden_section_min(double (*f)(double, void*), void *params,
    double a, double b, double tol);

#ifdef __cplusplus
}
#endif

#endif /* GEOMETRICAL_OPTICS_H */
