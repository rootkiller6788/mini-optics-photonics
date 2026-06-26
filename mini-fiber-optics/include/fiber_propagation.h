/**
 * @file fiber_propagation.h
 * @brief Pulse propagation in optical fibers: dispersion length, temporal
 *        broadening, split-step Fourier method (SSFM), NLSE integration.
 *
 * Reference: G. P. Agrawal, "Nonlinear Fiber Optics", 6th ed. (2019), Ch.2
 *            J. A. C. Weideman & B. M. Herbst, "Split-step methods for the
 *            solution of the nonlinear Schrodinger equation", SIAM J. Numer.
 *            Anal. 23, 485-507 (1986)
 *
 * Level Coverage:
 *   L1: Dispersion length, walk-off length, pulse parameters
 *   L2: Linear vs nonlinear propagation regimes
 *   L3: Nonlinear Schr?dinger Equation (NLSE) formulation
 *   L4: Governing equation of fiber optics (generalized NLSE)
 *   L5: Split-step Fourier method (symmetric SSFM)
 *   L6: Soliton propagation, pulse compression, supercontinuum
 */

#ifndef FIBER_PROPAGATION_H
#define FIBER_PROPAGATION_H

#include "fiber_core.h"
#include <complex.h>

/* Pulse parameters (Gaussian or sech^2 input) */
typedef enum { PULSE_GAUSSIAN = 0, PULSE_SECH, PULSE_SUPER_GAUSSIAN } PulseShape;

typedef struct {
    double T_0;         /* pulse width parameter (s) */
    double T_FWHM;      /* full width at half maximum (s) */
    double P_0;         /* peak power (W) */
    double E_pulse;     /* pulse energy (J) */
    double C;           /* initial chirp parameter */
    double m;           /* super-Gaussian order (set 1 for Gaussian) */
    PulseShape shape;
} PulseParams;

/* Propagation parameters */
typedef struct {
    double alpha;       /* loss coefficient (1/m) */
    double beta2;       /* GVD (s^2/m), negative = anomalous */
    double beta3;       /* TOD (s^3/m) */
    double gamma;       /* nonlinear coefficient (1/(W?m)) */
    double T_R;         /* Raman response time (~3 fs for silica) */
    double f_R;         /* fractional Raman contribution (~0.18) */
    double L;            /* fiber length (m) */
} PropagationParams;

/* Pulse state along propagation (complex envelope samples) */
typedef struct {
    int N;              /* number of time-domain samples */
    double T_max;       /* half-width of time window (s) */
    double dt;          /* time step (s) */
    double *A;          /* complex envelope (length N, [0]=real, [1]=imag interleaved, or use double complex*) */
    double z;           /* current propagation distance (m) */
} PulseState;

/* L1: Dispersion length L_D = T_0^2 / |?2| */
double dispersion_length(double T_0, double beta2);

/* L1: Nonlinear length L_NL = 1/(? * P_0) */
double nonlinear_length_prop(double gamma, double P_0);

/* L1: Walk-off length (for two pulses with different group velocities) */
double walkoff_length(double T_0, double delta_vg_inv);

/* L1: Pulse FWHM from T_0 for Gaussian and sech^2 */
double T0_to_FWHM(double T_0, PulseShape shape);
double FWHM_to_T0(double T_FWHM, PulseShape shape);

/* L1: Pulse energy from peak power and width */
double pulse_energy(double P_0, double T_0, PulseShape shape);

/* L2: Linear pulse broadening due to GVD only */
double pulse_broadening_GVD(double T_0, double beta2, double L);

/* L2: Estimate broadened pulse width including initial chirp */
double pulse_broadening_chirped(double T_0, double C, double beta2, double L);

/* L2: Optimum compression length (for chirped pulse) */
double optimum_compression_length(double T_0, double C, double beta2);

/* L3, L4: Evaluate the NLSE right-hand side at a single z step */
void NLSE_rhs(const double complex *A, double complex *dA_dz,
              int N, double dt, const PropagationParams *params);

/* L5: Symmetric split-step Fourier method - single step */
void SSFM_step(double complex *A, int N, double dt, double dz,
               const PropagationParams *params);

/* L5: Full SSFM propagation over length L */
void SSFM_propagate(double complex *A, int N, double dt,
                    double L_total, double dz,
                    const PropagationParams *params,
                    void (*callback)(double z, const double complex *A,
                                     int N, void *userdata),
                    void *userdata);

/* L5: Adaptive step-size SSFM (step controlled by nonlinear phase rotation) */
void SSFM_propagate_adaptive(double complex *A, int N, double dt,
                              double L_total,
                              const PropagationParams *params,
                              double max_phase_rotation,
                              void (*callback)(double z,
                                   const double complex *A, int N,
                                   void *userdata),
                              void *userdata);

/* L6: Soliton propagation - input as fundamental soliton */
void soliton_input_envelope(double complex *A, int N, double dt,
                             double T_0, double P_0);

/* L6: Calculate spectral intensity from time-domain envelope */
void compute_spectrum(const double complex *A, int N, double dt,
                      double *freq, double *spectrum);

/* L5: Calculate temporal intensity */
void compute_temporal_intensity(const double complex *A, int N,
                                 double *intensity);

/* L5: Calculate instantaneous frequency (chirp) */
void compute_instantaneous_chirp(const double complex *A, int N,
                                  double dt, double *chirp);

#endif /* FIBER_PROPAGATION_H */
