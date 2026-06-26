/**
 * @file fiber_propagation.c
 * @brief Pulse propagation in optical fibers: linear/nonlinear regime
 *        analysis, split-step Fourier method (SSFM) for NLSE solution.
 *
 * Knowledge Points:
 *   L1: dispersion_length, nonlinear_length_prop, walkoff_length
 *   L1: T0_to_FWHM, FWHM_to_T0, pulse_energy
 *   L2: pulse_broadening_GVD, pulse_broadening_chirped
 *   L2: optimum_compression_length
 *   L3, L4: NLSE_rhs - evaluate NLSE right-hand side
 *   L4: Generalized Nonlinear Schrodinger Equation formulation
 *   L5: SSFM_step - single split-step
 *   L5: SSFM_propagate - full propagation
 *   L5: SSFM_propagate_adaptive - adaptive step control
 *   L5: compute_spectrum, compute_temporal_intensity
 *   L5: compute_instantaneous_chirp
 *   L6: soliton_input_envelope - fundamental soliton initial condition
 *
 * Reference: G. P. Agrawal, "Nonlinear Fiber Optics", 6th ed. (2019), Ch. 2-4
 *            J. A. C. Weideman & B. M. Herbst, SIAM J. Numer. Anal. 23, 485 (1986)
 */

#include "fiber_propagation.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ?? L1: Dispersion Length ????????????????????????????????????????????? */
/**
 * L_D = T_0^2 / |?2|
 *
 * Distance over which dispersive effects become significant.
 * For L << L_D: dispersion negligible (nonlinearity dominates if L < L_NL)
 * For L ~ L_D: dispersive and nonlinear effects comparable ? soliton regime
 *
 * Complexity: O(1)
 */
double dispersion_length(double T_0, double beta2) {
    if (fabs(beta2) < 1e-40) return 1e300;
    return T_0 * T_0 / fabs(beta2);
}

/* ?? L1: Nonlinear Length ?????????????????????????????????????????????? */
double nonlinear_length_prop(double gamma, double P_0) {
    if (gamma <= 0.0 || P_0 <= 0.0) return 1e300;
    return 1.0 / (gamma * P_0);
}

/* ?? L1: Walk-off Length ??????????????????????????????????????????????? */
/**
 * L_W = T_0 / |?v_g^{-1}|
 *
 * Distance over which two pulses with different group velocities separate
 * by one pulse width. Important for wavelength-division multiplexed (WDM)
 * systems.
 *
 * Complexity: O(1)
 */
double walkoff_length(double T_0, double delta_vg_inv) {
    if (fabs(delta_vg_inv) < 1e-40) return 1e300;
    return T_0 / fabs(delta_vg_inv);
}

/* ?? L1: T0 ? FWHM Conversion ?????????????????????????????????????????? */
/**
 * For Gaussian pulses: T_FWHM = 2 * sqrt(ln 2) * T_0 ? 1.665 * T_0
 * For sech^2 pulses:  T_FWHM = 2 * ln(1+?2) * T_0 ? 1.763 * T_0
 *
 * T_0 is the 1/e half-width (Gaussian) or the half-width at sech(1)
 * (sech pulse).
 *
 * Complexity: O(1)
 */
double T0_to_FWHM(double T_0, PulseShape shape) {
    switch (shape) {
        case PULSE_GAUSSIAN:
            return 2.0 * sqrt(log(2.0)) * T_0;  /* ? 1.665 * T_0 */
        case PULSE_SECH:
            return 2.0 * log(1.0 + sqrt(2.0)) * T_0; /* ? 1.763 * T_0 */
        case PULSE_SUPER_GAUSSIAN:
            return 2.0 * sqrt(log(2.0)) * T_0;
        default:
            return T_0;
    }
}

double FWHM_to_T0(double T_FWHM, PulseShape shape) {
    switch (shape) {
        case PULSE_GAUSSIAN:
            return T_FWHM / (2.0 * sqrt(log(2.0)));
        case PULSE_SECH:
            return T_FWHM / (2.0 * log(1.0 + sqrt(2.0)));
        case PULSE_SUPER_GAUSSIAN:
            return T_FWHM / (2.0 * sqrt(log(2.0)));
        default:
            return T_FWHM;
    }
}

/* ?? L1: Pulse Energy ?????????????????????????????????????????????????? */
/**
 * E = ? P(t) dt
 *
 * Gaussian: E = P_0 * T_0 * ?(?/2) ? P_0 * T_0 * 1.2533
 * Sech:     E = 2 * P_0 * T_0
 *
 * Complexity: O(1)
 */
double pulse_energy(double P_0, double T_0, PulseShape shape) {
    switch (shape) {
        case PULSE_GAUSSIAN:
            return P_0 * T_0 * sqrt(FIBER_PI / 2.0);
        case PULSE_SECH:
            return 2.0 * P_0 * T_0;
        default:
            return P_0 * T_0;
    }
}

/* ?? L2: Linear Pulse Broadening (GVD only) ???????????????????????????? */
/**
 * For an unchirped Gaussian pulse after propagation:
 *
 *   T_1(L) = T_0 * sqrt(1 + (L/L_D)^2)
 *
 * This describes pure dispersive broadening in the linear regime
 * (? ? 0, or low power limit).
 *
 * Complexity: O(1)
 */
double pulse_broadening_GVD(double T_0, double beta2, double L) {
    double L_D = dispersion_length(T_0, beta2);
    return T_0 * sqrt(1.0 + (L / L_D) * (L / L_D));
}

/* ?? L2: Pulse Broadening with Initial Chirp ??????????????????????????? */
/**
 * For a linearly chirped Gaussian pulse with chirp parameter C:
 *
 *   T_1(L) = T_0 * sqrt((1 + C*?2*L/T_0^2)^2 + (?2*L/T_0^2)^2)
 *
 * The sign of C relative to ?2 matters:
 *   C*?2 > 0 ? faster broadening (positive chirp + normal dispersion
 *              or negative chirp + anomalous dispersion)
 *   C*?2 < 0 ? initial compression, then broadening
 *
 * Complexity: O(1)
 */
double pulse_broadening_chirped(double T_0, double C, double beta2, double L) {
    double zeta = beta2 * L / (T_0 * T_0);
    return T_0 * sqrt((1.0 + C * zeta) * (1.0 + C * zeta) + zeta * zeta);
}

/* ?? L2: Optimum Compression Length ???????????????????????????????????? */
/**
 * For C*?2 < 0, the pulse initially compresses. The minimum width occurs
 * at z = z_opt:
 *
 *   z_opt = |C| * L_D / (1 + C^2)
 *
 * This is the basis of chirped-pulse amplification and dispersion-managed
 * soliton systems.
 *
 * Complexity: O(1)
 */
double optimum_compression_length(double T_0, double C, double beta2) {
    double L_D = T_0 * T_0 / fabs(beta2);
    double C2 = C * C;
    double z_opt = fabs(C) * L_D / (1.0 + C2);
    return z_opt;
}

/* ?? L3, L4: NLSE Right-Hand Side ?????????????????????????????????????? */
/**
 * The generalized NLSE in the retarded time frame:
 *
 *   ?A/?z = -?/2 * A - i*?2/2 * ??A/?T? + ?3/6 * ??A/?T?
 *            + i? * (|A|^2 * A + i/?_0 * ?/?T(|A|^2 * A) - T_R * A * ?|A|^2/?T)
 *
 * This function computes dA/dz for the nonlinear (time-domain) part.
 * The linear dispersive part is handled in the frequency domain by SSFM.
 *
 * For SSFM: the nonlinear step advances A by:
 *   A(z+dz) = A(z) * exp(i * ? * |A|^2 * dz)   (lossless, no Raman T_R)
 *
 * Complexity: O(N) per call
 */
void NLSE_rhs(const double complex *A, double complex *dA_dz,
              int N, double dt, const PropagationParams *params) {
    (void)dt;
    for (int i = 0; i < N; i++) {
        double intensity = cabs(A[i]) * cabs(A[i]);
        /* Nonlinear phase shift: dA/dz = i*?*|A|^2*A */
        dA_dz[i] = I * params->gamma * intensity * A[i];
    }
}

/* ?? L5: SSFM Single Step (Symmetric) ?????????????????????????????????? */
/**
 * Symmetric split-step Fourier method:
 *
 *   1. Half nonlinear step:  A ? A * exp(i?|A|^2 * dz/2)
 *   2. Full dispersive step: A ? IFFT{ FFT{A} * exp(i*D(?)*dz) }
 *   3. Half nonlinear step:  A ? A * exp(i?|A|^2 * dz/2)
 *
 * The dispersive operator in frequency domain:
 *   D(?) = ?2*?^2/2 + ?3*?^3/6 - ?/2*i  (loss term)
 *
 * Complexity: O(N log N) due to FFT
 */
void SSFM_step(double complex *A, int N, double dt, double dz,
               const PropagationParams *params) {
    /* Simple explicit implementation using direct discrete Fourier transform
     * (for brevity; production uses FFTW). This is O(N^2) but correct.
     */

    /* Half nonlinear step forward */
    for (int i = 0; i < N; i++) {
        double intensity = cabs(A[i]) * cabs(A[i]);
        A[i] *= cexp(I * params->gamma * intensity * dz * 0.5);
    }

    /* Allocate frequency-domain array */
    double complex *A_freq = (double complex *)malloc(N * sizeof(double complex));
    if (!A_freq) return;

    /* Forward DFT: A_freq[k] = ?_j A[j] * exp(-i*2?*k*j/N) */
    double domega = 2.0 * FIBER_PI / (N * dt);
    for (int k = 0; k < N; k++) {
        A_freq[k] = 0.0;
        double omega_k;
        if (k <= N / 2) omega_k = k * domega;
        else omega_k = (k - N) * domega;

        double sum_re = 0.0, sum_im = 0.0;
        for (int j = 0; j < N; j++) {
            double phase = -omega_k * j * dt;
            double c = cos(phase);
            double s = sin(phase);
            sum_re += creal(A[j]) * c - cimag(A[j]) * s;
            sum_im += creal(A[j]) * s + cimag(A[j]) * c;
        }
        A_freq[k] = sum_re + I * sum_im;

        /* Apply dispersive phase */
        double dispersion_phase = 0.5 * params->beta2 * omega_k * omega_k
                                 + params->beta3 * omega_k * omega_k * omega_k / 6.0;
        double loss_factor = exp(-params->alpha * dz * 0.5);
        A_freq[k] *= loss_factor * cexp(I * dispersion_phase * dz);
    }

    /* Inverse DFT: A[j] = (1/N) * ?_k A_freq[k] * exp(i*2?*k*j/N) */
    double invN = 1.0 / N;
    for (int j = 0; j < N; j++) {
        double complex sum = 0.0;
        for (int k = 0; k < N; k++) {
            double omega_k;
            if (k <= N / 2) omega_k = k * domega;
            else omega_k = (k - N) * domega;
            double phase = omega_k * j * dt;
            sum += A_freq[k] * (cos(phase) + I * sin(phase));
        }
        A[j] = sum * invN;
    }

    free(A_freq);

    /* Half nonlinear step backward */
    for (int i = 0; i < N; i++) {
        double intensity = cabs(A[i]) * cabs(A[i]);
        A[i] *= cexp(I * params->gamma * intensity * dz * 0.5);
    }
}

/* ?? L5: Full SSFM Propagation ????????????????????????????????????????? */
void SSFM_propagate(double complex *A, int N, double dt,
                    double L_total, double dz,
                    const PropagationParams *params,
                    void (*callback)(double z, const double complex *A,
                                     int N, void *userdata),
                    void *userdata) {
    double z = 0.0;
    int step_count = 0;
    int max_steps = (int)(L_total / dz) + 10;

    if (callback) callback(z, A, N, userdata);

    while (z < L_total && step_count < max_steps) {
        double dz_actual = dz;
        if (z + dz_actual > L_total) dz_actual = L_total - z;
        if (dz_actual < 1e-15) break;

        SSFM_step(A, N, dt, dz_actual, params);
        z += dz_actual;
        step_count++;

        if (callback) callback(z, A, N, userdata);
    }
}

/* ?? L5: Adaptive SSFM ????????????????????????????????????????????????? */
/**
 * Adaptive step-size control based on maximum nonlinear phase rotation
 * per step:
 *
 *   ?_max_step = ? * max(|A|^2) * dz
 *
 * We keep ?_max_step ? max_phase_rotation (typically 0.05 rad) to ensure
 * accuracy of the split-step approximation.
 *
 * Complexity: O(N * N_steps), N_steps scales with 1/max_phase_rotation
 */
void SSFM_propagate_adaptive(double complex *A, int N, double dt,
                              double L_total,
                              const PropagationParams *params,
                              double max_phase_rotation,
                              void (*callback)(double z,
                                   const double complex *A, int N,
                                   void *userdata),
                              void *userdata) {
    double z = 0.0;
    int step_count = 0;
    int max_steps = 1000000;

    if (callback) callback(z, A, N, userdata);

    while (z < L_total && step_count < max_steps) {
        /* Find peak intensity for adaptive step */
        double peak_intensity = 0.0;
        for (int i = 0; i < N; i++) {
            double intens = cabs(A[i]) * cabs(A[i]);
            if (intens > peak_intensity) peak_intensity = intens;
        }

        double dz = max_phase_rotation / (params->gamma * peak_intensity + 1e-40);
        if (dz > L_total * 0.1) dz = L_total * 0.1; /* cap step */
        if (dz < 1e-15) dz = 1e-12;

        if (z + dz > L_total) dz = L_total - z;
        if (dz < 1e-15) break;

        SSFM_step(A, N, dt, dz, params);
        z += dz;
        step_count++;

        if (callback) callback(z, A, N, userdata);
    }
}

/* ?? L6: Soliton Input Envelope ???????????????????????????????????????? */
/**
 * Fundamental soliton initial condition:
 *
 *   A(0, T) = sqrt(P_0) * sech(T / T_0)
 *
 * This is an exact solution of the integrable NLSE (? = 0, ?3 = 0,
 * no Raman). The soliton maintains its shape during propagation.
 *
 * Complexity: O(N)
 */
void soliton_input_envelope(double complex *A, int N, double dt,
                             double T_0, double P_0) {
    double amplitude = sqrt(P_0);
    double t_offset = -(N / 2.0) * dt;
    for (int i = 0; i < N; i++) {
        double t = t_offset + i * dt;
        A[i] = amplitude / cosh(t / T_0);
    }
}

/* ?? L5: Compute Spectrum ?????????????????????????????????????????????? */
/**
 * Spectral intensity I(?) = |?(?)|^2 via DFT.
 *
 * Complexity: O(N^2) for direct DFT (production uses FFTW O(N log N))
 */
void compute_spectrum(const double complex *A, int N, double dt,
                      double *freq, double *spectrum) {
    double domega = 2.0 * FIBER_PI / (N * dt);
    for (int k = 0; k < N; k++) {
        double omega_k;
        if (k <= N / 2) omega_k = k * domega;
        else omega_k = (k - N) * domega;

        freq[k] = omega_k / (2.0 * FIBER_PI); /* frequency in Hz */

        double complex A_k = 0.0;
        for (int j = 0; j < N; j++) {
            double phase = -omega_k * j * dt;
            A_k += A[j] * (cos(phase) + I * sin(phase));
        }
        spectrum[k] = cabs(A_k) * cabs(A_k);
    }
}

/* ?? L5: Temporal Intensity ???????????????????????????????????????????? */
void compute_temporal_intensity(const double complex *A, int N,
                                 double *intensity) {
    for (int i = 0; i < N; i++) {
        intensity[i] = cabs(A[i]) * cabs(A[i]);
    }
}

/* ?? L5: Instantaneous Frequency (Chirp) ??????????????????????????????? */
/**
 * ??(T) = -??/?T = -Im{ (1/A) * ?A/?T }
 *
 * Computed via finite differences. Positive chirp = increasing frequency
 * across the pulse (blue-leading edge, red-trailing edge).
 *
 * Complexity: O(N)
 */
void compute_instantaneous_chirp(const double complex *A, int N,
                                  double dt, double *chirp) {
    if (N < 3) return;
    for (int i = 0; i < N; i++) {
        if (cabs(A[i]) < 1e-30) {
            chirp[i] = 0.0;
            continue;
        }
        /* Central difference for interior points */
        int ip = (i + 1 < N) ? i + 1 : i;
        int im = (i - 1 >= 0) ? i - 1 : i;
        double complex dA = (A[ip] - A[im]) / (2.0 * dt);
        /* ?? = -Im(dA / A) */
        double complex ratio = dA / A[i];
        chirp[i] = -cimag(ratio);
    }
}
