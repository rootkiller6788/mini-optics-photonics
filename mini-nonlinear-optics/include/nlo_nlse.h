#ifndef NLO_NLSE_H
#define NLO_NLSE_H

#include "nlo_defs.h"

/*
 * nlo_nlse.h - Nonlinear Schrodinger Equation and soliton dynamics
 * Course: MIT 8.07, Agrawal "Nonlinear Fiber Optics" Ch.2-5
 *
 * The pulse propagation in nonlinear dispersive media is governed by
 * the generalized NLSE:
 *   dA/dz + alpha/2 * A + i*beta_2/2 * d^2A/dT^2 - beta_3/6 * d^3A/dT^3
 *     = i*gamma*(|A|^2*A + i/w0 * d/dt(|A|^2*A) - T_R*A*d|A|^2/dT)
 *
 * Simplified NLSE (lossless, no Raman, no self-steepening):
 *   i * dA/dz = beta_2/2 * d^2A/dT^2 - gamma * |A|^2 * A
 *
 * Normalized form:
 *   i * du/dxi + 1/2 * d^2u/dtau^2 + |u|^2*u = 0  (anomalous GVD)
 *   i * du/dxi - 1/2 * d^2u/dtau^2 + |u|^2*u = 0  (normal GVD)
 */

/*
 * L2: NLSE parameter structure
 * All parameters in SI units
 */
typedef struct {
    double beta2;      /* GVD parameter [s^2/m], beta_2 = d^2(beta)/dw^2 */
    double beta3;      /* Third-order dispersion [s^3/m] */
    double gamma;      /* Nonlinear coefficient [1/(W*m)] */
    double alpha;      /* Loss coefficient [1/m] */
    double T_R;        /* Raman response time [fs] (typ. 3fs for silica) */
    double L_D;        /* Dispersion length L_D = T0^2/|beta2| [m] */
    double L_NL;       /* Nonlinear length L_NL = 1/(gamma*P0) [m] */
    double T0;         /* Pulse width parameter [s] */
    double P0;         /* Peak power [W] */
    double w0;         /* Carrier frequency [rad/s] */
} NLSEParams;

/* Initialize NLSE parameters from physical values */
void nlo_nlse_init(NLSEParams *p, double beta2, double beta3, double gamma,
                    double alpha, double T0_fs, double P0_W, double lambda_nm);

/* Nonlinear length: L_NL = 1 / (gamma * P0) */
double nlo_L_NL(double gamma, double P0_W);

/* Dispersion length: L_D = T0^2 / |beta2| */
double nlo_L_D(double T0_fs, double beta2);

/*
 * L4: Soliton order N
 * N^2 = L_D / L_NL = gamma*P0*T0^2 / |beta2|
 * Fundamental soliton: N = 1
 */
double nlo_soliton_order(double gamma, double P0_W, double T0_fs, double beta2);

/*
 * L6: Fundamental soliton solution
 * A(z,T) = sqrt(P0) * sech(T/T0) * exp(i*z/(2*L_D))
 * Condition: N = 1 exactly
 */
double nlo_fundamental_soliton_envelope(double T, double T0, double P0, double z, double L_D);

/* Soliton period: z0 = pi*L_D/2 */
double nlo_soliton_period(double L_D);

/*
 * L6: Higher-order soliton solution (N=2,3,...)
 * Evolves periodically with period z0
 * N=2 soliton at z=0: A(0,T) = 2*sqrt(P0)*sech(T/T0)
 */
double nlo_nsoliton_envelope(double T, double T0, double P0, int N);

/* Soliton energy: E = 2*P0*T0 (for fundamental soliton) */
double nlo_soliton_energy(double P0_W, double T0_fs);

/*
 * L4: Modulation Instability (MI) gain
 * In anomalous GVD regime, CW background is unstable
 * Gain spectrum: g(w) = |beta2*w| * sqrt(w_c^2 - w^2)
 *   where w_c^2 = 4*gamma*P0 / |beta2|
 * Maximum gain: g_max = 2*gamma*P0  at w_max = w_c / sqrt(2)
 */
double nlo_mi_gain(double w, double gamma, double P0, double beta2);

/* MI cutoff frequency: w_c = 2 * sqrt(gamma*P0 / |beta2|) */
double nlo_mi_cutoff_frequency(double gamma, double P0, double beta2);

/* MI maximum gain */
double nlo_mi_max_gain(double gamma, double P0);

/* MI peak gain frequency */
double nlo_mi_peak_frequency(double gamma, double P0, double beta2);

/*
 * L5: Split-Step Fourier Method (SSFM)
 * Solves NLSE numerically by alternating dispersive and nonlinear steps
 *
 * Symmetrized SSFM (second-order accuracy):
 *   A(z+h,T) = exp(h*D/2) * exp(h*N) * exp(h*D/2) * A(z,T) + O(h^3)
 *   where D = -i*beta_2/2 * d^2/dT^2
 *         N = i*gamma*|A|^2
 */

/* Maximum number of grid points for SSFM */
#define NLO_SSFM_MAX_N 16384

typedef struct {
    int    N;                    /* Number of grid points (power of 2) */
    double Tmax;                 /* Time window half-width [s] */
    double dT;                   /* Time step [s] */
    double dOmega;               /* Frequency step [rad/s] */
    double dz;                   /* Propagation step size [m] */
    double z;                    /* Current position [m] */
    double A_re[NLO_SSFM_MAX_N]; /* Real part of envelope at grid points */
    double A_im[NLO_SSFM_MAX_N]; /* Imag part of envelope at grid points */
    NLSEParams params;           /* Physical parameters */
} NLSEState;

/* Initialize SSFM state */
void nlo_ssfm_init(NLSEState *state, int N, double Tmax_fs,
                    const NLSEParams *params);

/* Set initial field: A(T) = sqrt(P0) * sech(T/T0) */
void nlo_ssfm_set_sech(NLSEState *state, double T0_fs, double P0_W);

/* Set initial field: Gaussian A(T) = sqrt(P0) * exp(-T^2/(2*T0^2)) */
void nlo_ssfm_set_gaussian(NLSEState *state, double T0_fs, double P0_W,
                            double chirp);

/* Set initial field: CW with small perturbation */
void nlo_ssfm_set_cw_perturbed(NLSEState *state, double P0_W,
                                double mod_amp, double mod_freq_rad_s);

/* Advance one SSFM step (symmetrized) */
void nlo_ssfm_step(NLSEState *state);

/* Propagate over distance L */
void nlo_ssfm_propagate(NLSEState *state, double L_m);

/* Get intensity temporal profile: I(T) = |A(z,T)|^2 */
void nlo_ssfm_get_intensity(const NLSEState *state, double *I_out, int *n);

/* Get spectral intensity: S(w) = |FFT{A}(w)|^2 */
void nlo_ssfm_get_spectrum(const NLSEState *state, double *S_out, int *n);

#endif /* NLO_NLSE_H */
