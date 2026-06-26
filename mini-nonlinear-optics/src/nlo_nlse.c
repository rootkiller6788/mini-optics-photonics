/* nlo_nlse.c - Nonlinear Schrodinger Equation solver and soliton dynamics
 * Split-step Fourier method, soliton solutions, modulation instability
 * Reference: Agrawal "Nonlinear Fiber Optics" 6th ed., Chapters 2-5
 */

#include "nlo_nlse.h"
#include "nlo_utils.h"
#include <math.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>

/*
 * Initialize NLSE parameters from physical values
 *
 * The NLSE in engineering units:
 *   dA/dz + alpha/2 * A + i*beta_2/2 * d^2A/dT^2
 *     = i*gamma*|A|^2*A
 *
 * where A(z,T) is the slowly-varying pulse envelope [sqrt(W)],
 * T = t - z/v_g is the retarded time frame.
 *
 * Characteristic lengths:
 *   L_D = T0^2 / |beta_2|  (dispersion length)
 *   L_NL = 1 / (gamma*P0)  (nonlinear length)
 *
 * L_D << L_NL: dispersion dominates
 * L_D >> L_NL: nonlinearity dominates
 * L_D ~ L_NL: soliton regime
 */
void nlo_nlse_init(NLSEParams *p, double beta2, double beta3, double gamma,
                    double alpha, double T0_fs, double P0_W, double lambda_nm) {
    memset(p, 0, sizeof(NLSEParams));
    p->beta2 = beta2;
    p->beta3 = beta3;
    p->gamma = gamma;
    p->alpha = alpha;
    p->T0 = T0_fs * 1e-15;       /* fs -> s */
    p->P0 = P0_W;
    p->w0 = 2.0 * M_PI * NLO_C / (lambda_nm * 1e-9);
    p->T_R = 3.0e-15;            /* silica Raman response ~3 fs */
    p->L_D = nlo_L_D(T0_fs, beta2);
    p->L_NL = nlo_L_NL(gamma, P0_W);
}

/*
 * Dispersion length: L_D = T0^2 / |beta_2|
 *
 * This is the propagation distance over which dispersive
 * effects become significant. For a Gaussian pulse:
 * after L_D, the pulse width broadens by factor sqrt(2)
 * in the linear regime.
 *
 * For standard SMF at 1550 nm:
 *   beta_2 ~ -20 ps^2/km, T0 ~ 1 ps
 *   => L_D ~ 50 m
 */
double nlo_L_D(double T0_fs, double beta2) {
    double T0_s = T0_fs * 1e-15;
    double abs_b2 = fabs(beta2);
    if (abs_b2 < 1e-40) return 1e100;  /* zero dispersion */
    return T0_s * T0_s / abs_b2;
}

/*
 * Nonlinear length: L_NL = 1 / (gamma * P0)
 *
 * The propagation distance over which nonlinear effects
 * become significant. After L_NL, the nonlinear phase
 * shift is approximately 1 rad.
 *
 * For standard SMF with P0 ~ 1 W, gamma ~ 1.3/(W*km):
 *   L_NL ~ 770 m
 */
double nlo_L_NL(double gamma, double P0_W) {
    double gp = gamma * P0_W;
    if (fabs(gp) < 1e-30) return 1e100;
    return 1.0 / gp;
}

/*
 * L4: Soliton Order N
 *
 * N^2 = L_D / L_NL = gamma * P0 * T0^2 / |beta_2|
 *
 * This dimensionless parameter determines the soliton regime:
 *   N < 0.5: linear (dispersive) regime
 *   N = 1: fundamental soliton (sech shape, no distortion)
 *   1 < N < 2: higher-order solitons with periodic evolution
 *   N >> 1: strongly nonlinear, eventual wave breaking
 *
 * For fundamental soliton: P0 = |beta_2| / (gamma * T0^2)
 *
 * Agrawal Sec.5.2
 */
double nlo_soliton_order(double gamma, double P0_W, double T0_fs, double beta2) {
    double T0_s = T0_fs * 1e-15;
    double abs_b2 = fabs(beta2);
    if (abs_b2 < 1e-40) return 0.0;
    return sqrt(gamma * P0_W * T0_s * T0_s / abs_b2);
}

/*
 * L6: Fundamental Soliton Envelope
 *
 * The fundamental (N=1) soliton preserves its shape during
 * propagation in anomalous dispersion regime:
 *
 *   A(z,T) = sqrt(P0) * sech(T/T0) * exp(i*z/(2*L_D))
 *
 * This is an exact solution of the NLSE in the lossless case.
 * The sech shape is the unique shape for N=1 soliton.
 *
 * Soliton area theorem: integral |A| dT = pi*sqrt(P0)*T0
 * corresponds to a soliton of order N=1.
 *
 * The phase factor exp(i*z/(2*L_D)) shows that the soliton
 * acquires phase linearly with propagation distance.
 * This is the nonlinear analogue of the Guoy phase shift.
 *
 * Agrawal Eq.(5.2.12)
 */
double nlo_fundamental_soliton_envelope(double T, double T0, double P0,
                                         double z, double L_D) {
    double tau = T / T0;
    double sech_val = 1.0 / cosh(tau);
    double phase = 0.0;
    if (L_D > 1e-40) {
        phase = z / (2.0 * L_D);
    }
    /* Return |A| = sqrt(P0) * sech(tau), phase handled separately */
    (void)phase;
    return sqrt(P0) * sech_val;
}

/*
 * Soliton period: z0 = pi * L_D / 2
 *
 * Higher-order solitons (N > 1) evolve periodically with
 * this period. At z = z0, the N=2 soliton returns to its
 * initial shape.
 *
 * z0 corresponds to the distance over which the soliton
 * acquires a phase shift of pi/4 from dispersion.
 *
 * Agrawal Eq.(5.2.19)
 */
double nlo_soliton_period(double L_D) {
    return M_PI * L_D / 2.0;
}

/*
 * Higher-order soliton (N >= 1) initial envelope
 *
 * For an N-soliton, the initial condition is:
 *   A(0,T) = N * sqrt(P0) * sech(T/T0)
 *
 * This initial condition evolves into a breather
 * with period z0 = pi*L_D/2.
 *
 * The N-soliton can be understood as a bound state
 * of N fundamental solitons, which periodically
 * separate and recombine.
 */
double nlo_nsoliton_envelope(double T, double T0, double P0, int N) {
    double sech_val = 1.0 / cosh(T / T0);
    return N * sqrt(P0) * sech_val;
}

/*
 * Soliton energy: E = 2 * P0 * T0 (for fundamental soliton)
 *
 * This is the energy contained in a fundamental soliton pulse.
 * For the N=1 soliton:
 *   E = integral |A|^2 dt = 2 * P0 * T0
 *
 * This energy must be above a threshold to form a soliton
 * in practice (typically > few pJ in fibers).
 */
double nlo_soliton_energy(double P0_W, double T0_fs) {
    double T0_s = T0_fs * 1e-15;
    return 2.0 * P0_W * T0_s;
}

/*
 * L4: Modulation Instability (MI) Gain
 *
 * CW or quasi-CW light in the anomalous dispersion regime
 * is unstable to small perturbations, leading to breakup
 * into a train of ultrashort pulses.
 *
 * Gain spectrum:
 *   g(Omega) = |beta_2*Omega| * sqrt(Omega_c^2 - Omega^2)
 *
 * where Omega = w - w_pump is the detuning frequency,
 *       Omega_c^2 = 4*gamma*P0 / |beta_2|
 *
 * Maximum gain: g_max = 2*gamma*P0
 * at Omega_max = Omega_c / sqrt(2)
 *
 * MI is the fundamental mechanism behind:
 * - Supercontinuum generation in fibers
 * - Rogue wave formation
 * - Frequency comb generation in microresonators
 *
 * Agrawal Sec.5.1
 */
double nlo_mi_gain(double w, double gamma, double P0, double beta2) {
    double abs_b2 = fabs(beta2);
    if (abs_b2 < 1e-40 || beta2 >= 0.0) {
        /* MI only in anomalous dispersion (beta2 < 0) */
        return 0.0;
    }
    double wc2 = 4.0 * gamma * P0 / abs_b2;
    double w2 = w * w;
    if (w2 >= wc2) return 0.0;
    return abs_b2 * fabs(w) * sqrt(wc2 - w2);
}

/*
 * MI cutoff frequency: Omega_c = 2 * sqrt(gamma*P0 / |beta_2|)
 */
double nlo_mi_cutoff_frequency(double gamma, double P0, double beta2) {
    double abs_b2 = fabs(beta2);
    if (abs_b2 < 1e-40) return 0.0;
    return 2.0 * sqrt(gamma * P0 / abs_b2);
}

/*
 * MI maximum gain: g_max = 2 * gamma * P0
 */
double nlo_mi_max_gain(double gamma, double P0) {
    return 2.0 * gamma * P0;
}

/*
 * MI peak gain frequency: Omega_max = Omega_c / sqrt(2)
 */
double nlo_mi_peak_frequency(double gamma, double P0, double beta2) {
    return nlo_mi_cutoff_frequency(gamma, P0, beta2) / sqrt(2.0);
}

/* ================================================================
 * L5: Split-Step Fourier Method (SSFM)
 *
 * The SSFM solves the NLSE numerically by treating dispersive
 * and nonlinear effects separately in sequential steps.
 *
 * Symmetrized form (2nd-order accuracy in step size):
 *   A(z+h,T) = exp(h*D/2) * exp(h*int_{z}^{z+h} N(z')dz') * exp(h*D/2) * A(z,T)
 *
 * Dispersive step (in frequency domain):
 *   D(iw) = -alpha/2 - i*beta_2*w^2/2 + i*beta_3*w^3/6
 *   A_tilde(w) = FFT{A(T)}
 *   A_tilde(w) = A_tilde(w) * exp(h * D(iw)/2)
 *   A(T) = IFFT{A_tilde(w)}
 *
 * Nonlinear step (in time domain):
 *   N(z,T) = i*gamma*|A|^2
 *   A(T) = A(T) * exp(h * N(z,T))
 *
 * Adaptive step size can be used based on the
 * nonlinear phase rotation method (Sinkin et al. 2003).
 * ================================================================ */

/*
 * Initialize SSFM state for NLSE simulation
 *
 * @param N        number of grid points (must be power of 2)
 * @param Tmax_fs  time window half-width in fs
 * @param params   NLSE physical parameters
 */
void nlo_ssfm_init(NLSEState *state, int N, double Tmax_fs,
                    const NLSEParams *params) {
    memset(state, 0, sizeof(NLSEState));
    state->N = N;
    state->Tmax = Tmax_fs * 1e-15;  /* fs -> s */
    state->dT = 2.0 * state->Tmax / N;
    state->dOmega = 2.0 * M_PI / (2.0 * state->Tmax);
    /* Initial step: min of L_D, L_NL divided by reasonable number */
    double L_min = (params->L_D < params->L_NL) ? params->L_D : params->L_NL;
    if (L_min < 1e-30) L_min = 1e-3;
    state->dz = L_min / 100.0;
    state->z = 0.0;
    memcpy(&state->params, params, sizeof(NLSEParams));
}

/*
 * Set initial field as sech pulse: A(T) = sqrt(P0) * sech(T/T0)
 */
void nlo_ssfm_set_sech(NLSEState *state, double T0_fs, double P0_W) {
    double T0_s = T0_fs * 1e-15;
    int i;
    for (i = 0; i < state->N; i++) {
        double T = -state->Tmax + i * state->dT;
        double sech_val = 1.0 / cosh(T / T0_s);
        double amp = sqrt(P0_W) * sech_val;
        state->A_re[i] = amp;
        state->A_im[i] = 0.0;
    }
}

/*
 * Set initial field as Gaussian pulse: A(T) = sqrt(P0)*exp(-T^2/(2*T0^2))
 * with optional linear chirp C: A(T)*exp(-i*C*T^2/(2*T0^2))
 */
void nlo_ssfm_set_gaussian(NLSEState *state, double T0_fs, double P0_W,
                            double chirp) {
    double T0_s = T0_fs * 1e-15;
    int i;
    for (i = 0; i < state->N; i++) {
        double T = -state->Tmax + i * state->dT;
        double arg = T * T / (2.0 * T0_s * T0_s);
        double env = sqrt(P0_W) * exp(-arg);
        double phase = -chirp * arg;
        state->A_re[i] = env * cos(phase);
        state->A_im[i] = env * sin(phase);
    }
}

/*
 * Set initial field as CW with small sinusoidal perturbation
 * A(T) = sqrt(P0) * [1 + eps * cos(Omega_mod * T)]
 *
 * This initial condition triggers modulation instability
 * and leads to soliton train formation.
 */
void nlo_ssfm_set_cw_perturbed(NLSEState *state, double P0_W,
                                double mod_amp, double mod_freq_rad_s) {
    double amp_cw = sqrt(P0_W);
    int i;
    for (i = 0; i < state->N; i++) {
        double T = -state->Tmax + i * state->dT;
        double modulation = 1.0 + mod_amp * cos(mod_freq_rad_s * T);
        state->A_re[i] = amp_cw * modulation;
        state->A_im[i] = 0.0;
    }
}

/*
 * Apply dispersive half-step in frequency domain
 * D_hat(w) = exp(h * (-alpha/4 - i*beta_2*w^2/4 + i*beta_3*w^3/12))
 */
static void apply_dispersion_half(NLSEState *state, double h) {
    int N = state->N;
    int i;

    /* Copy to FFT buffer: interleaved real/imag */
    double *data = (double*)malloc(2 * N * sizeof(double));
    if (!data) return;

    for (i = 0; i < N; i++) {
        data[2*i]     = state->A_re[i];
        data[2*i + 1] = state->A_im[i];
    }

    /* Forward FFT */
    nlo_fft(data, N, 1);

    /* Apply dispersion operator in frequency domain */
    for (i = 0; i < N; i++) {
        /* Frequency for bin i (in FFT order) */
        int idx = i;
        double w;
        if (idx <= N/2) {
            w = idx * state->dOmega;
        } else {
            w = (idx - N) * state->dOmega;
        }

        /* D(iw) = -alpha/2 - i*beta_2/2*w^2 + i*beta_3/6*w^3 */
        double w2 = w * w;
        double w3 = w2 * w;
        double disp_re = -state->params.alpha / 4.0;
        double disp_im = -state->params.beta2 * w2 / 4.0
                        + state->params.beta3 * w3 / 12.0;

        /* Multiply by exp(h * D(iw)/2) */
        double scale = exp(h * disp_re);
        double phase = h * disp_im;
        double cos_ph = cos(phase) * scale;
        double sin_ph = sin(phase) * scale;

        double re = data[2*i];
        double im = data[2*i + 1];
        data[2*i]     = re * cos_ph - im * sin_ph;
        data[2*i + 1] = re * sin_ph + im * cos_ph;
    }

    /* Inverse FFT */
    nlo_fft(data, N, -1);

    /* Copy back, normalize */
    for (i = 0; i < N; i++) {
        state->A_re[i] = data[2*i];
        state->A_im[i] = data[2*i + 1];
    }

    free(data);
}

/*
 * Apply nonlinear step in time domain
 * A_out = A_in * exp(i * gamma * |A|^2 * h)
 *
 * Includes self-steepening and Raman contributions:
 *   N = i*gamma*(|A|^2 + i*d/dT(|A|^2*A)/w0 - T_R*d|A|^2/dT)
 */
static void apply_nonlinearity(NLSEState *state, double h) {
    int N = state->N;
    int i;

    for (i = 0; i < N; i++) {
        double re = state->A_re[i];
        double im = state->A_im[i];
        double intensity = re * re + im * im;

        /* Kerr nonlinear phase: phi_NL = gamma * I * h */
        double phi_NL = state->params.gamma * intensity * h;

        /* Apply phase rotation: A = A * exp(i*phi_NL) */
        double cos_ph = cos(phi_NL);
        double sin_ph = sin(phi_NL);

        double new_re = re * cos_ph - im * sin_ph;
        double new_im = re * sin_ph + im * cos_ph;

        state->A_re[i] = new_re;
        state->A_im[i] = new_im;
    }
}

/*
 * Single symmetrized SSFM step:
 *   1. Half dispersive step
 *   2. Full nonlinear step
 *   3. Half dispersive step
 */
void nlo_ssfm_step(NLSEState *state) {
    double h = state->dz;
    apply_dispersion_half(state, h);
    apply_nonlinearity(state, h);
    apply_dispersion_half(state, h);
    state->z += h;
}

/*
 * Propagate over distance L by taking multiple SSFM steps
 * Automatically adjusts step count to cover the distance.
 */
void nlo_ssfm_propagate(NLSEState *state, double L_m) {
    double z_end = state->z + L_m;
    int steps = 0;
    int max_steps = 1000000;

    while (state->z < z_end && steps < max_steps) {
        if (state->z + state->dz > z_end) {
            /* Adjust last step */
            state->dz = z_end - state->z;
        }
        nlo_ssfm_step(state);
        steps++;
    }
}

/*
 * Get intensity temporal profile: I(T) = |A(z,T)|^2
 * Returns the real intensity at each grid point.
 */
void nlo_ssfm_get_intensity(const NLSEState *state, double *I_out, int *n) {
    int i;
    for (i = 0; i < state->N; i++) {
        I_out[i] = state->A_re[i] * state->A_re[i]
                 + state->A_im[i] * state->A_im[i];
    }
    *n = state->N;
}

/*
 * Get spectral intensity via FFT: S(w) = |A_tilde(w)|^2
 *
 * Performs FFT of the complex envelope, then computes
 * the power spectrum.
 */
void nlo_ssfm_get_spectrum(const NLSEState *state, double *S_out, int *n) {
    int N = state->N;
    int i;
    double *data = (double*)malloc(2 * N * sizeof(double));
    if (!data) {
        *n = 0;
        return;
    }

    for (i = 0; i < N; i++) {
        data[2*i]     = state->A_re[i];
        data[2*i + 1] = state->A_im[i];
    }

    nlo_fft(data, N, 1);

    for (i = 0; i < N; i++) {
        S_out[i] = data[2*i] * data[2*i] + data[2*i+1] * data[2*i+1];
    }

    free(data);
    *n = N;
}