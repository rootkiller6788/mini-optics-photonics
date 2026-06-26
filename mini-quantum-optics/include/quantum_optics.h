#ifndef QUANTUM_OPTICS_H
#define QUANTUM_OPTICS_H
#include <complex.h>
#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define QO_HBAR     1.054571817e-34
#define QO_C        299792458.0
#define QO_EPS0     8.8541878128e-12
#define QO_MU0      1.25663706212e-6
#define QO_H        6.62607015e-34
#define QO_KB       1.380649e-23
#define QO_E        1.602176634e-19
#define QO_M_E      9.1093837015e-31
#define QO_ALPHA    7.2973525693e-3
#define QO_A0       5.29177210903e-11
#define QO_RYDBERG  2.1798741e-18
#define QO_SIGMA_SB 5.670374419e-8

#define QO_FOCK_CUTOFF_DEFAULT 128
#define QO_WIGNER_GRID_POINTS  128
#define QO_INTEGRATION_STEPS   10000
#define QO_MAX_MODES           8

typedef struct { double re; double im; } ComplexScalar;

typedef struct {
    double complex *coeffs;
    int cutoff;
    double norm;
} QOState;

typedef struct {
    double complex *data;
    int cutoff;
    double trace;
} QODensityMatrix;

typedef struct {
    double complex *data;
    int dim;
    int is_hermitian;
} QOOperator;

typedef struct {
    double X1, X2;
    double var_X1, var_X2;
} QOQuadrature;

typedef struct {
    double mean_n, mean_n2, var_n;
    double g2_zero, mandel_Q;
} QOPhotonStatistics;

typedef struct {
    double omega_c, kappa;
    double g_coupling, n_thermal;
} QOCavityMode;

typedef struct {
    double omega_a, gamma, gamma_phi;
} QOAtom;

typedef struct {
    QOCavityMode cavity;
    QOAtom atom;
    double detuning;
    int n_exc_max;
} QOJCSystem;

typedef struct {
    double r, theta, mean_n;
} QOSqueezedState;

typedef struct {
    double t, r, T, R;
} QOBeamSplitter;

typedef struct {
    double g1, g2, tau, visibility;
} QOCorrelation;

typedef struct {
    double *W;
    int ngrid;
    double q_min, q_max, p_min, p_max;
    double dq, dp;
} QOWignerGrid;

typedef struct {
    double theta, I_theta, var_I;
    int n_samples;
    double *samples;
} QOHomodyneResult;

typedef struct {
    double complex alpha, beta;
    double S0, S1, S2, S3;
} QOPolarization;

typedef struct {
    double complex HH, HV, VH, VV;
    double concurrence, chsh_S;
} QOEPRState;

typedef struct {
    double gamma_decay, kappa_cavity;
    double gamma_dephasing, n_th_bath;
    double temperature;
} QOMasterEqParams;

typedef struct {
    double omega_m, gamma_m, g_om;
    double omega_cav, kappa_cav, laser_power;
} QOOptomechanics;

typedef enum {
    QO_STATE_VACUUM, QO_STATE_FOCK, QO_STATE_COHERENT,
    QO_STATE_SQUEEZED, QO_STATE_SQ_COHERENT, QO_STATE_THERMAL,
    QO_STATE_CAT, QO_STATE_CAT_ODD, QO_STATE_NUMBER, QO_STATE_CUSTOM
} QOStateType;

typedef enum {
    QO_CLASSICAL, QO_SUB_POISSONIAN, QO_ANTIBUNCHED,
    QO_SQUEEZED, QO_NEGATIVE_WIGNER, QO_ENTANGLED
} QONonclassicality;

typedef enum {
    QO_DETECT_DIRECT, QO_DETECT_HOMODYNE, QO_DETECT_HETERODYNE,
    QO_DETECT_HBT, QO_DETECT_TOMOGRAPHY, QO_DETECT_CLICK_NO_CLICK
} QODetectionType;

/* Memory management */
QOState*         qo_state_alloc(int cutoff);
QODensityMatrix* qo_dm_alloc(int cutoff);
QOOperator*      qo_op_alloc(int dim);
QOWignerGrid*    qo_wigner_alloc(int ngrid, double q_range, double p_range);
void             qo_state_free(QOState *s);
void             qo_dm_free(QODensityMatrix *dm);
void             qo_op_free(QOOperator *op);
void             qo_wigner_free(QOWignerGrid *wg);

/* State construction (L1) */
QOState* qo_vacuum(int cutoff);
QOState* qo_fock(int n, int cutoff);
QOState* qo_coherent(double complex alpha, int cutoff);
QOState* qo_squeezed_vacuum(double r, double theta, int cutoff);
QOState* qo_thermal(double n_bar, int cutoff);
QOState* qo_cat_state(double complex alpha, int even, int cutoff);

/* Operator construction (L1) */
QOOperator* qo_op_annihilation(int dim);
QOOperator* qo_op_creation(int dim);
QOOperator* qo_op_number(int dim);
QOOperator* qo_op_quadrature_X1(int dim);
QOOperator* qo_op_quadrature_X2(int dim);
QOOperator* qo_op_identity(int dim);
QOOperator* qo_op_displacement(double complex alpha, int dim);
QOOperator* qo_op_squeezing(double r, double theta, int dim);

/* Operator algebra (L3) */
QOOperator*   qo_op_add(const QOOperator *A, const QOOperator *B);
QOOperator*   qo_op_sub(const QOOperator *A, const QOOperator *B);
QOOperator*   qo_op_mul(const QOOperator *A, const QOOperator *B);
QOOperator*   qo_op_scale(const QOOperator *A, double complex s);
double complex qo_op_trace(const QOOperator *A);
double complex qo_op_expectation(const QOOperator *A, const QOState *psi);
QOOperator*   qo_op_commutator(const QOOperator *A, const QOOperator *B);
QOOperator*   qo_op_adjoint(const QOOperator *A);
int           qo_op_is_hermitian(const QOOperator *A);
double        qo_op_frobenius_norm(const QOOperator *A);

/* Density matrix (L2) */
void   qo_dm_set_pure(QODensityMatrix *dm, const QOState *psi);
void   qo_dm_normalize(QODensityMatrix *dm);
double qo_dm_purity(const QODensityMatrix *dm);
double qo_dm_von_neumann_entropy(const QODensityMatrix *dm);
void   qo_dm_partial_trace_A(const QODensityMatrix *dm_AB, int dimA, int dimB, QODensityMatrix *dm_B);
double qo_dm_fidelity(const QODensityMatrix *rho, const QOState *psi);

/* Photon statistics (L2) */
QOPhotonStatistics qo_photon_statistics(const QOState *psi);
QOPhotonStatistics qo_dm_photon_statistics(const QODensityMatrix *dm);
double qo_g2_zero(const QOState *psi);
double qo_g2_tau(const QODensityMatrix *dm, double tau, double omega);
double qo_mandel_Q(double mean_n, double var_n);

/* Quadrature analysis (L2) */
QOQuadrature qo_quadrature_analysis(const QOState *psi);
double       qo_squeezing_degree(const QOState *psi);
double       qo_squeezing_dB(double var_X);

/* Non-classicality (L2) */
int              qo_is_nonclassical(const QOState *psi);
QONonclassicality qo_classify_state(const QOState *psi);

/* Beam splitter (L2) */
QOBeamSplitter qo_beamsplitter_create(double T);
void qo_beamsplitter_apply(const QOBeamSplitter *bs, const QOState *in1, const QOState *in2, QODensityMatrix *out_two_mode);

/* Wigner function (L3) */
void   qo_wigner_compute(const QODensityMatrix *dm, QOWignerGrid *wg);
void   qo_wigner_compute_pure(const QOState *psi, QOWignerGrid *wg);
int    qo_wigner_has_negativity(const QOWignerGrid *wg);
double qo_wigner_min(const QOWignerGrid *wg);

/* Time evolution (L4) */
void qo_evolve_se(const QODensityMatrix *dm, const QOOperator *H, double t, QODensityMatrix *out);
void qo_evolve_master_eq(const QODensityMatrix *dm, const QOOperator *H, const QOMasterEqParams *params, double t, int steps, QODensityMatrix *out);

/* Numerical methods (L5) */
void qo_integrate_rk4_master(const QODensityMatrix *rho0, const QOOperator *H, const QOMasterEqParams *par, double dt, int nsteps, QODensityMatrix **trajectory);
void qo_quantum_trajectory(const QOState *psi0, const QOOperator *H, const QOMasterEqParams *par, double dt, int nsteps, QOState **trajectory, int *n_jumps);
void qo_diag_density_matrix(QODensityMatrix *dm, double *eigenvalues, QOState **eigenvectors);

/* JC model (L6) */
QOJCSystem qo_jc_create(double omega_a, double omega_c, double g, double gamma, double kappa);
void       qo_jc_eigenstates(const QOJCSystem *jc, int n_max, double *energies);
double     qo_jc_vacuum_rabi_freq(const QOJCSystem *jc);
void       qo_jc_population(const QOJCSystem *jc, double t, int init_excited, QOState *field, double *pe);

/* Spontaneous emission (L6) */
double qo_weisskopf_wigner_rate(double dipole_moment, double omega_a);
double qo_einstein_A_coeff(double dipole_moment, double omega_a);
double qo_purcell_factor(const QOCavityMode *cav, double dipole_moment);
double qo_vacuum_rabi_splitting(const QOCavityMode *cav);

/* SPDC (L6) */
QOState* qo_spdc_two_mode(double g_spdc, double pump_amp, int cutoff);

/* Entanglement (L7) */
QOEPRState qo_epr_bell_state(int bell_index);
double     qo_concurrence(const QODensityMatrix *dm);
double     qo_entanglement_entropy(const QODensityMatrix *dm);
double     qo_chsh_correlation(const QOEPRState *epr, double a, double b);
double     qo_chsh_S(const QOEPRState *epr, double a, double ap, double b, double bp);

/* Polarization (L7) */
QOPolarization qo_polarization_create(double complex alpha, double complex beta);
void           qo_polarization_stokes(QOPolarization *pol);
QOPolarization qo_polarization_rotate(const QOPolarization *pol, double theta);

/* Homodyne (L7) */
QOHomodyneResult qo_homodyne_measure(const QODensityMatrix *dm, double theta, int n_samples);

/* Optomechanics (L8) */
double qo_optomech_cooling_rate(const QOOptomechanics *om);
double qo_optomech_red_sideband_limit(const QOOptomechanics *om);
double qo_optomech_quantum_cooperativity(const QOOptomechanics *om);

/* QKD (L8) */
double qo_bb84_error_rate(double qber);
double qo_bb84_key_rate(double qber, double loss_dB, double dark_count_rate);
double qo_ekert91_bell_violation(const QOEPRState *epr);

/* Higher-order effects (L8) */
double qo_bloch_siegert_shift(double omega_a, double omega_L, double g);

/* Utility functions */
double complex qo_inner_product(const QOState *a, const QOState *b);
double         qo_norm(const QOState *psi);
void           qo_normalize(QOState *psi);
void           qo_state_print(const QOState *psi);
void           qo_dm_print(const QODensityMatrix *dm);
void           qo_op_print(const QOOperator *op);
double         qo_factorial_ln(int n);
double complex qo_complex_exp(double complex z);
double         qo_bose_einstein(double omega, double T);

/* Additional functions (L5-L9 complete coverage) */
void qo_op_matrix_exp(const QOOperator *A, double complex t, QOOperator *out);
void qo_dm_thermal(QODensityMatrix *dm, double n_bar);
void qo_dm_reduced(const double complex *psi_AB, int dimA, int dimB, QODensityMatrix *rho_A);
int qo_schmidt_decomposition(const double complex *psi_AB, int dimA, int dimB, double *schmidt_coeffs);
double qo_dm_linear_entropy(const QODensityMatrix *dm);
double qo_wigner_yanase_skew_info(const QODensityMatrix *dm, const QOOperator *K);
double qo_dm_uhlfidelity(const QODensityMatrix *rho, const QODensityMatrix *sigma);
double qo_entanglement_of_formation(double concurrence);
double qo_tangle(const QODensityMatrix *dm);
int qo_bell_violates(const QOEPRState *epr);
double qo_quantum_discord(const QODensityMatrix *dm);
QODensityMatrix* qo_werner_state(double p, int dim);
double qo_isotropic_concurrence(double p, int d);
void qo_poincare_coords(const QOPolarization *pol, double *x, double *y, double *z);
double qo_polarization_visibility(double I_max, double I_min);
double qo_malus_law(double I0, double theta);
QOPolarization qo_polarizer_H(const QOPolarization *pol);
QOPolarization qo_polarizer_V(const QOPolarization *pol);
QOPolarization qo_polarizer_D(const QOPolarization *pol);
QOPolarization qo_polarizer_A(const QOPolarization *pol);
QOPolarization qo_polarizer_R(const QOPolarization *pol);
QOPolarization qo_polarizer_L(const QOPolarization *pol);
double qo_b92_key_rate(double qber, double transmittance);
double qo_sarg04_key_rate(double mu, double transmittance, double qber);
double qo_holevo_bound(double qber, double excess_noise);
double qo_diqkd_key_rate(double chsh_S, double qber);
double qo_tf_qkd_key_rate(double distance_km, double attenuation_dB_per_km);
double qo_wigner_at_point(const QOState *psi, double q, double p);
double qo_husimi_Q(const QOState *psi, double complex alpha);
int qo_P_representation_positive(const QOState *psi);
void qo_jc_collapse_revival(const QOJCSystem *jc, double n_bar, double t_max, int n_steps, double *times, double *pe);
double qo_jc_dressed_freq(const QOJCSystem *jc, int n);
QOEPRState qo_epr_create(double complex HH, double complex HV, double complex VH, double complex VV);
double qo_chsh_S_max(const QOEPRState *epr);
double qo_negativity(const QODensityMatrix *dm);
double qo_quadrature_variance_theta(const QOState *psi, double theta);
void qo_photon_counting_dist(const QOState *psi, double *Pn, int max_n);
double qo_einstein_B_coeff(double dipole_moment, double omega_a);
void qo_parametric_amplifier(double g, double t, const QOState *in, QOState *out);
double qo_hom_dip_visibility(double T);
void qo_homodyne_tomography(const QODensityMatrix *dm, int n_angles, int n_samples, QOWignerGrid *reconstructed);
double qo_ac_stark_shift(double omega_a, double omega_L, double g);
double qo_dynamical_lamb_shift(const QOJCSystem *jc);
double qo_repeater_rate_loss(double distance_km, double attenuation_dB_per_km, double swap_success_prob, double purification_prob);
double qo_boson_sampling_complexity(int n_photons, int m_modes);
double qo_gkp_code_threshold(double squeezing_dB);
double qo_optomech_radiation_pressure_force(double power, double reflectivity);
double qo_optomech_shot_noise_limit(const QOOptomechanics *om);
double qo_wigner_max(const QOWignerGrid *wg);
double qo_laguerre_poly(int n, double x);
double qo_hermite_poly(int n, double x);
double qo_harmonic_oscillator_wf(int n, double q);
double qo_simpson_integrate(double (*f)(double, void*), void *params, double a, double b, int n);
double qo_gauss_hermite_integrate(double (*f)(double, void*), void *params, int n_points);
double qo_bessel_J0(double x);
double qo_sinc(double x);
double qo_voigt_profile(double x, double sigma, double gamma);
double qo_planck_spectral_radiance(double frequency, double T);
double qo_planck_spectral_radiance_wl(double wavelength, double T);
double qo_stefan_boltzmann_radiance(double T);
double qo_wien_displacement(double T);
double qo_rayleigh_jeans_radiance(double nu, double T);
void qo_gaussian_beam(double w0, double lambda, double z, double *w_z, double *R_z, double *z_R);
double qo_gouy_phase(double z, double w0, double lambda);
double qo_fabry_perot_transmission(double R, double n, double d, double lambda, double theta);
double qo_fabry_perot_fsr(double n, double d);
double qo_airy_disk_radius(double lambda, double f, double D);
double qo_numerical_aperture(double n, double theta_max);
double qo_coherence_length(double lambda, double dl);
double qo_coherence_time(double dnu);
double qo_shg_efficiency(double Pin, double L, double deff, double n1, double n2, double lambda);
double qo_kerr_phase_shift(double n2, double intensity, double L, double lambda);

#endif /* QUANTUM_OPTICS_H */
