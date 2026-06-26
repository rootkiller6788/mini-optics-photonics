/**
 * nanophotonics.h ¡ª Master header for mini-nanophotonics
 *
 * Domain: Light-matter interaction at subwavelength scales (1¨C1000 nm)
 *
 * Reference texts:
 *   - L. Novotny & B. Hecht, "Principles of Nano-Optics" (2nd ed., 2012)
 *   - S. A. Maier, "Plasmonics: Fundamentals and Applications" (2007)
 *   - J. D. Joannopoulos et al., "Photonic Crystals" (2nd ed., 2008)
 *   - C. F. Bohren & D. R. Huffman, "Absorption and Scattering of Light
 *     by Small Particles" (1983)
 *   - W. Cai & V. Shalaev, "Optical Metamaterials" (2010)
 *
 * Course alignment: MIT 8.07, Stanford EE236A, Berkeley EE290F,
 *   Caltech APH150, Princeton ELE559, Cambridge Part III,
 *   Oxford CMT, ETH 402-0891, UTokyo Nanophotonics
 *
 * ISO C99 compliant. Double precision throughout.
 */

#ifndef NANOPHOTONICS_H
#define NANOPHOTONICS_H

#include <stddef.h>
#include <complex.h>
#include <math.h>

/* --- Physical Constants (CODATA 2018) --- */
#define NP_C0       2.99792458e8
#define NP_EPS0     8.8541878128e-12
#define NP_MU0      1.25663706212e-6
#define NP_HBAR     1.054571817e-34
#define NP_EC       1.602176634e-19
#define NP_ME       9.1093837015e-31
#define NP_PI       3.14159265358979323846
#define NP_TWOPI    6.28318530717958647692
#define NP_Z0       376.730313668

/* --- Complex number convenience --- */
/* C99 double complex: creal, cimag, cabs, carg, conj, cexp, cpow, csqrt */
typedef double complex npx;

/* --- 3-Vector (physical) --- */
typedef struct { double x, y, z; } np_vec3;

/* --- Complex 3-Vector (frequency-domain fields) --- */
typedef struct { npx x, y, z; } np_cvec3;

/* --- Dyadic Green function 3x3 tensor --- */
typedef struct {
    npx xx, xy, xz;
    npx yx, yy, yz;
    npx zx, zy, zz;
} np_dyadic;

/* --- Dielectric function model --- */
typedef struct {
    double omega_p;
    double gamma;
    double eps_inf;
    int    n_oscillators;
    double *omega_0;
    double *gamma_L;
    double *delta_eps;
} np_dielectric;

/* --- Optical material record --- */
typedef struct {
    double omega;
    npx    eps;
    npx    n_tilde;
    double n;
    double kappa;
    double alpha;
} np_material;

/* --- Frequency grid --- */
typedef struct {
    int     n_points;
    double  omega_min;
    double  omega_max;
    double *omega;
    int     scale;
} np_freq_grid;

/* --- Lorentz-Drude model (Rakic et al., Appl. Opt. 37, 1998) --- */
typedef struct {
    double omega_p;
    double f0;
    double Gamma0;
    int    n_L;
    double *f_k;
    double *omega_k;
    double *Gamma_k;
} np_lorentz_drude;

/* --- SPP record --- */
typedef struct {
    double omega;
    double k_spp;
    double L_prop;
    double lambda_spp;
} np_spp;

/* --- Mie scattering result --- */
typedef struct {
    double x;
    npx    m;
    int    n_terms;
    double Q_ext;
    double Q_sca;
    double Q_abs;
    double Q_back;
    double *a_n;
    double *b_n;
} np_mie_result;

/* --- Photonic crystal unit cell --- */
typedef struct {
    int    dim;
    double a;
    double *eps_r;
    int    nx, ny, nz;
} np_phc_cell;

/* --- Band structure --- */
typedef struct {
    int     n_bands;
    int     n_kpoints;
    double *k_path;
    double **omega_bands;
} np_bandstructure;

/* --- Cavity mode record --- */
typedef struct {
    double omega_c;
    double Q;
    double V_mode;
    double gamma_c;
    double n_eff;
} np_cavity_mode;

/* --- Metamaterial effective parameters --- */
typedef struct {
    npx    eps_eff;
    npx    mu_eff;
    npx    n_eff;
    double z_eff;
} np_meta_params;

/* --- Transfer matrix layer --- */
typedef struct { double n; double d; } np_tmm_layer;

/* --- Transfer matrix stack --- */
typedef struct {
    int           n_layers;
    np_tmm_layer *layers;
    double        n_inc;
    double        n_sub;
} np_tmm_stack;

/* --- FDTD grid --- */
typedef struct {
    int    nx, ny, nz;
    double dx, dy, dz;
    double dt;
    double courant;
    int    n_steps;
} np_fdtd_grid;

/* --- FDTD 2D TMz field buffer --- */
typedef struct {
    np_fdtd_grid grid;
    double *Ez, *Hx, *Hy;
    double *eps_r, *mu_r;
    double *source_mask;
    double *omega_source;
    double *amp_source;
} np_fdtd_2d;


/* ================================================================
 * API - Material Models (nanophotonics.c)
 * ================================================================ */
npx np_drude_eps(double omega, double omega_p, double gamma);
npx np_drude_eps_full(double omega, double eps_inf, double omega_p, double gamma);
npx np_lorentz_eps(double omega, double omega_0, double gamma, double delta_eps);
npx np_multi_lorentz_eps(double omega, const np_dielectric *model);
npx np_lorentz_drude_eps(double omega, const np_lorentz_drude *model);
void np_refractive_index(npx eps, double *n, double *kappa);
double np_absorption_coeff(double kappa, double lambda);
double np_skin_depth(double kappa, double lambda);
double np_penetration_depth(double n_eff, double n_clad);
npx np_drude_conductivity(double omega, double omega_p, double gamma);
double np_plasma_frequency(double N, double m_eff);
int np_kramers_kronig_eps2(const double *omega, const double *eps1, int n, double gamma0, double *eps2_out);
double np_f_sum_rule(const np_lorentz_drude *model);
np_freq_grid *np_freq_grid_alloc(int n, double wmin, double wmax, int log_scale);
void np_freq_grid_free(np_freq_grid *g);
double np_omega_to_lambda(double omega);
double np_lambda_to_omega(double lambda);
double np_omega_to_k0(double omega);
double np_omega_to_eV(double omega);
double np_eV_to_omega(double eV);
double np_lambda_to_eV(double lambda);

/* Vector math */
np_vec3 np_vec3_add(np_vec3 a, np_vec3 b);
np_vec3 np_vec3_sub(np_vec3 a, np_vec3 b);
np_vec3 np_vec3_scale(double s, np_vec3 v);
double np_vec3_dot(np_vec3 a, np_vec3 b);
np_vec3 np_vec3_cross(np_vec3 a, np_vec3 b);
double np_vec3_norm(np_vec3 v);
np_vec3 np_vec3_normalize(np_vec3 v);
np_cvec3 np_cvec3_add(np_cvec3 a, np_cvec3 b);
np_cvec3 np_cvec3_sub(np_cvec3 a, np_cvec3 b);
np_cvec3 np_cvec3_scale(npx s, np_cvec3 v);
npx np_cvec3_dot(np_cvec3 a, np_cvec3 b);
np_cvec3 np_cvec3_cross(np_cvec3 a, np_cvec3 b);
double np_cvec3_norm(np_cvec3 v);
np_cvec3 np_cvec3_conj(np_cvec3 v);
np_dyadic np_dyadic_eye(void);
np_dyadic np_dyadic_scale(npx s, np_dyadic G);
np_dyadic np_dyadic_add(np_dyadic A, np_dyadic B);
np_dyadic np_dyadic_mul(np_dyadic A, np_dyadic B);
np_cvec3 np_dyadic_dot_vec(np_dyadic G, np_cvec3 v);
np_dyadic np_dyadic_from_uu(np_cvec3 u);
double np_dyadic_trace(np_dyadic G);
np_dyadic np_dyadic_transpose(np_dyadic G);
np_dyadic np_dyadic_conj(np_dyadic G);

/* ================================================================
 * API - Surface Plasmon Polaritons (plasmonics.c)
 * ================================================================ */
np_spp np_spp_dispersion(double omega, npx eps_metal, double eps_diel);
double np_spp_propagation_length(np_spp spp);
double np_spp_wavelength(np_spp spp);
double np_spp_penetration_metal(np_spp spp, double omega, npx eps_metal);
double np_spp_penetration_diel(np_spp spp, double omega, double eps_diel);
double np_lspr_condition_sphere(double eps_diel);
double np_lspr_condition_ellipsoid(double eps_diel, double L_d);
npx np_clausius_mossotti(double omega, npx eps_metal, double eps_diel, double radius);
double np_depol_factor_prolate(double a, double b);
double np_depol_factor_oblate(double a, double b);
double np_mim_spp_symmetric(double omega, double eps_diel, npx eps_metal, double gap);
double np_imim_spp_antisymmetric(double omega, double eps_diel, npx eps_metal, double gap);
double np_nanorod_resonance(double L, double D, npx eps_metal, double eps_diel, double omega);
double np_fano_asymmetry(double omega, double omega_res, double Gamma, double q);
double np_plasmon_ruler_shift(double d, double D, double n);

/* ================================================================
 * API - Mie Scattering (mie_scattering.c)
 * ================================================================ */
np_mie_result *np_mie_full(double lambda, double radius, npx m_sphere, npx m_medium, int n_max);
void np_mie_result_free(np_mie_result *r);
double np_mie_size_param(double radius, double lambda, double n_medium);
int np_mie_coefficients(double x, npx m, int n, npx *a_n, npx *b_n);
double np_rayleigh_Q_sca(double x, npx m);
double np_rayleigh_Q_abs(double x, npx m);
int np_riccati_bessel_psi(int n, double x, double *psi_n);
int np_riccati_bessel_chi(int n, double x, double *chi_n);
int np_riccati_bessel_xi(int n, double x, npx *xi_n);
void np_mie_S12(double theta, double x, int n_max, const npx *a_n, const npx *b_n, npx *S1, npx *S2);
double np_mie_phase_function(double theta, npx S1, npx S2, double x, double Q_sca);
double np_mie_asymmetry(double x, int n_max, const npx *a_n, const npx *b_n);
double np_mie_Q_back(double x, int n_max, const npx *a_n, const npx *b_n);
double np_mie_extinction_cross_section(double x, int n_max, const npx *a_n, const npx *b_n);
int np_core_shell_mie_coeff(double x, double y, npx m1, npx m2, int n, npx *a_n, npx *b_n);

/* ================================================================
 * API - Photonic Crystals (photonic_crystal.c)
 * ================================================================ */
double np_bragg_wavelength(double n1, double n2, double d1, double d2, int order, double theta);
double np_bragg_center_freq(double n1, double n2, double d1, double d2);
int np_phc_1d_band(double n1, double n2, double d1, double d2, double k, double *omega_lower, double *omega_upper);
int np_phc_1d_dispersion(double n1, double n2, double d1, double d2, double k, double *omega_bands, int n_bands);
double np_phc_1d_gap_width(double n1, double n2, double d1, double d2);
double np_phc_1d_gap_midgap_ratio(double n1, double n2, double d1, double d2);
void np_phc_2d_lattice_vectors(double a, np_vec3 *a1, np_vec3 *a2);
void np_phc_2d_reciprocal(double a, np_vec3 *b1, np_vec3 *b2);
int np_pwe_tm_band_square(double a, double eps_a, double eps_b, double radius, int n_G, int n_bands, double kx, double ky, double *eigenvalues);
int np_pwe_te_band_square(double a, double eps_a, double eps_b, double radius, int n_G, int n_bands, double kx, double ky, double *eigenvalues);
void np_pwe_eps_fourier_cylinder(double a, double eps_a, double eps_b, double radius, int n_G, const double *G_mag, double *eps_G);
double np_optical_dos_vacuum(double omega);
double np_ldos_band_edge(double omega, double omega_edge, double omega_gap, double omega_c);
double np_zak_phase_1d(double n1, double n2, double d1, double d2);

/* ================================================================
 * API - Cavity QED (cavity_qed.c)
 * ================================================================ */
double np_purcell_factor(double lambda, double n, double Q, double V_mode);
double np_modified_emission_rate(double Gamma_0, double F_p);
double np_quality_factor(double omega_c, double delta_omega);
double np_quality_factor_lifetime(double omega_c, double tau_photon);
double np_fabry_perot_Q(double R1, double R2, double L, double n);
double np_mode_volume_gaussian(double w0, double L_eff);
double np_mode_volume_phc_cavity(double V_over_cubic_wavelength);
int np_strong_coupling_check(double g, double kappa, double gamma);
double np_vacuum_rabi_splitting(double g);
double np_dipole_cavity_coupling(double mu_dipole, double omega_c, double V_mode, double n);
void np_fabry_perot_modes(double L, double n, int n_modes, double *omega_modes);
double np_wgm_resonance(double R, double n_sphere, double n_medium, int l, int m);
double np_free_spectral_range(double n, double L);
double np_finesse(double FSR, double delta_omega);
void np_jaynes_cummings_energies(double omega_c, double omega_a, double g, int n_exc, double *E_plus, double *E_minus);

/* ================================================================
 * API - Metamaterials (metamaterials.c)
 * ================================================================ */
npx np_metamaterial_n(npx eps_eff, npx mu_eff);
npx np_metamaterial_impedance(npx eps_eff, npx mu_eff);
npx np_maxwell_garnett(npx eps_host, npx eps_inclusion, double f_volume);
double np_bruggeman_eps(double eps_a, double eps_b, double f_a, int max_iter, double tol);
npx np_maxwell_garnett_ellipsoid(npx eps_host, npx eps_inclusion, double f_volume, double L_depol);
int np_nrw_retrieval(npx S11, npx S21, double d, double k0, npx *eps_eff, npx *mu_eff, npx *n_eff);
int np_retrieval_fresnel(npx r, npx t, double d, double k0, npx *eps_eff, npx *mu_eff, npx *n_eff);
int np_retrieval_kk(npx S11, npx S21, double d, double k0, npx *eps_eff, npx *mu_eff);
double np_wire_medium_omega_p(double a, double r);
double np_srr_resonance_freq(double r_outer, double w, double d, double g, int N_turns);
double np_fishnet_fom(double n_real, double n_imag);
int np_negative_index_check(npx eps, npx mu);
void np_cylindrical_cloak_eps(double r, double R1, double R2, double *eps_r, double *eps_phi);
int np_hyperbolic_dispersion(double kx, double ky, double eps_par, double eps_perp, double k0, double *kz_real, double *kz_imag);

/* ================================================================
 * API - Fresnel & Transfer Matrix (fresnel_transfer.c)
 * ================================================================ */
npx np_fresnel_rs(double n1, double n2, double theta1);
npx np_fresnel_rp(double n1, double n2, double theta1);
npx np_fresnel_ts(double n1, double n2, double theta1);
npx np_fresnel_tp(double n1, double n2, double theta1);
double np_fresnel_Rs(double n1, double n2, double theta1);
double np_fresnel_Rp(double n1, double n2, double theta1);
double np_fresnel_Ts(double n1, double n2, double theta1);
double np_fresnel_Tp(double n1, double n2, double theta1);
double np_brewster_angle(double n1, double n2);
double np_critical_angle(double n1, double n2);
double np_snell_theta2(double n1, double n2, double theta1);
void np_tmm_layer_matrix(double n, double d, double omega, double theta, npx M[2][2]);
void np_tmm_stack_matrix(const np_tmm_stack *stack, double omega, double theta, int pol, npx M[2][2]);
npx np_tmm_reflection(const np_tmm_stack *stack, double omega, double theta, int pol);
npx np_tmm_transmission(const np_tmm_stack *stack, double omega, double theta, int pol);
double np_tmm_R(const np_tmm_stack *stack, double omega, double theta, int pol);
double np_tmm_T(const np_tmm_stack *stack, double omega, double theta, int pol);
double np_tmm_A(const np_tmm_stack *stack, double omega, double theta, int pol);
void np_ar_coating_single(double n_sub, double n_inc, double lambda0, double *n_coat, double *d_coat);
int np_bragg_mirror_design(double n_H, double n_L, double lambda0, int N_pairs, double *R_max);
double np_quarter_wave_R(double n_sub, double n_inc, double n_H, double n_L, int N_pairs);
void np_chirped_mirror_dispersion(int N_layers, const double *d_i, const double *n_i, double omega0, double *GD, double *GDD);

/* ================================================================
 * API - FDTD (fdtd.c)
 * ================================================================ */
np_fdtd_2d *np_fdtd_2d_alloc(int nx, int ny, double dx, double dy, double courant, double eps_bg);
void np_fdtd_2d_free(np_fdtd_2d *f);
void np_fdtd_2d_set_eps_block(np_fdtd_2d *f, int x0, int y0, int wx, int wy, double eps_r);
void np_fdtd_2d_set_cylinder(np_fdtd_2d *f, int cx, int cy, int radius, double eps_r);
void np_fdtd_2d_add_source(np_fdtd_2d *f, int xs, int ys, double omega, double amplitude);
void np_fdtd_2d_step(np_fdtd_2d *f, int step, double *Ez_max);
int np_fdtd_2d_run_probe(np_fdtd_2d *f, int xp, int yp, int n_steps, double *E_t);
int np_fdtd_transmission_spectrum(const double *E_inc, const double *E_trans, int n, double dt, double *freq, double *T, int n_freq);
void np_fdtd_1d_pml_apply(double *E, int nx, int pml_width, double sigma_max);
double np_fdtd_courant_2d(double dx, double dy);
double np_fdtd_numerical_dispersion(double dx, double dy, double dt, double kx, double ky);

/* ================================================================
 * API - Near-Field Optics (near_field.c)
 * ================================================================ */
void np_dipole_radiation_far(double r, double theta, double phi, double k, npx px, npx py, npx pz, npx *E_theta, npx *E_phi);
double np_dipole_radiated_power(double p_mag, double omega);
np_dyadic np_greens_homogeneous(double k, np_vec3 r);
double np_dipole_interface_decay(npx eps1, npx eps2, double z0, double omega, int orientation);
double np_fret_rate(double tau_D, double R0, double R);
double np_forster_radius(double kappa2, double Q_D, double n, double J_overlap);
np_cvec3 np_dipole_image_field(np_cvec3 p, double z0, npx eps, double omega);
double np_evanescent_decay_length(double n1, double n2, double theta_inc, double lambda);
void np_angular_spectrum_propagation(const npx *E_nf, int nx, int ny, double dx, double dy, double z_dist, double k0, npx *E_ff);
double np_nearfield_enhancement(npx eps_metal, double eps_diel, double a, double r);
double np_casimir_force_plate(double d);
np_vec3 np_optical_force_rayleigh(double a, npx m_particle, double eps_medium, np_cvec3 E, double k);

#endif /* NANOPHOTONICS_H */
