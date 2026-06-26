/**
 * @file example_soliton.c
 * @brief Example: Optical Soliton Propagation in Fibers
 *
 * Demonstrates soliton dynamics: calculates fundamental soliton parameters,
 * soliton period, and higher-order soliton cycles. Uses the split-step
 * Fourier method (L5) to simulate soliton propagation through the NLSE.
 *
 * L1: dispersion_length, nonlinear_length, soliton_order
 * L2: anomalous dispersion regime, soliton condition
 * L3: Nonlinear Schr?dinger Equation
 * L4: Governing soliton equation
 * L5: Split-step Fourier method (SSFM)
 * L6: Fundamental and higher-order soliton evolution
 *
 * Reference: L. F. Mollenauer et al., "Experimental Observation of
 *            Picosecond Pulse Narrowing and Solitons in Optical Fibers",
 *            Phys. Rev. Lett. 45, 1095 (1980)
 */

#include <stdio.h>
#include <math.h>
#include <complex.h>
#include "fiber_core.h"
#include "fiber_nonlinear.h"
#include "fiber_propagation.h"

#define N_SAMPLES 512

/**
 * Print pulse intensity profile at current z (callback for SSFM).
 */
static void print_pulse_stats(double z, const double complex *A,
                               int N, void *userdata) {
    (void)userdata;
    /* Find peak power and width */
    double peak = 0.0;
    int peak_idx = 0;
    double total_energy = 0.0;
    for (int i = 0; i < N; i++) {
        double I = cabs(A[i]) * cabs(A[i]);
        total_energy += I;
        if (I > peak) { peak = I; peak_idx = i; }
    }

    /* Compute RMS width */
    double t_bar = 0.0, t2_bar = 0.0;
    double dt = 0.1e-12; /* 0.1 ps step */
    double t0 = -(N/2.0) * dt;
    for (int i = 0; i < N; i++) {
        double t = t0 + i * dt;
        double I = cabs(A[i]) * cabs(A[i]);
        t_bar += t * I;
        t2_bar += t * t * I;
    }
    t_bar /= total_energy;
    t2_bar /= total_energy;
    double rms_width = sqrt(t2_bar - t_bar * t_bar);

    printf("z=%.2f km | peak=%.3f W | RMS width=%.3f ps | energy=%.3e J\n",
           z * 1e-3, peak, rms_width * 1e12, total_energy * dt);
}

int main(void) {
    printf("==================================================\n");
    printf("  Optical Soliton Propagation Simulation\n");
    printf("==================================================\n\n");

    /* Physical parameters for SMF-28 at 1550 nm */
    double beta2 = -21.0e-27;   /* s^2/m  (anomalous dispersion) */
    double beta3 = 0.1e-39;     /* s^3/m */
    double gamma = 1.1e-3;      /* W^{-1}?m^{-1} */
    double alpha = 0.046e-3;    /* m^{-1} (0.2 dB/km) */
    double T_0 = 2.0e-12;       /* 2 ps (sech half-width) */
    double P_0;                 /* peak power for N=1 soliton */

    /* L1: Calculate fundamental soliton parameters */
    double L_D = dispersion_length(T_0, beta2);
    printf("Dispersion length: L_D = %.2f m\n", L_D);

    P_0 = fundamental_soliton_power(beta2, gamma, T_0);
    printf("Fundamental soliton peak power: P_0 = %.3f W\n", P_0);

    double L_NL = nonlinear_length(gamma, P_0);
    printf("Nonlinear length: L_NL = %.2f m\n", L_NL);

    double N = soliton_order(L_D, L_NL);
    printf("Soliton order: N = %.2f (should be ~1.0)\n\n", N);

    /* L6: Soliton period */
    double z_0 = soliton_period(T_0, beta2);
    printf("Soliton period: z_0 = %.2f m (?*L_D/2 = %.2f)\n",
           z_0, FIBER_PI * L_D / 2.0);

    /* L5: SSFM simulation of fundamental soliton */
    printf("\n--- Simulating Fundamental Soliton (N=1) over 5 soliton periods ---\n");

    int N_pts = N_SAMPLES;
    double T_max = 40e-12; /* time window ?20 ps */
    double dt = 2.0 * T_max / (N_pts - 1);

    double complex *A = (double complex *)malloc(N_pts * sizeof(double complex));
    if (!A) { printf("Memory allocation failed\n"); return 1; }

    /* Initialize as fundamental soliton */
    soliton_input_envelope(A, N_pts, dt, T_0, P_0);

    PropagationParams prop = {
        .alpha = 0.0,        /* lossless for ideal soliton */
        .beta2 = beta2,
        .beta3 = 0.0,
        .gamma = gamma,
        .T_R = 0.0,
        .f_R = 0.0,
        .L = 5.0 * z_0       /* 5 soliton periods */
    };

    printf("Propagation distance: %.2f m (%.1f soliton periods)\n",
           prop.L, prop.L / z_0);

    /* Print initial state */
    print_pulse_stats(0.0, A, N_pts, NULL);

    /* Propagate with monitoring every soliton period */
    /* For simplicity, just propagate and report at key points */
    SSFM_propagate_adaptive(A, N_pts, dt, prop.L, &prop, 0.05,
                             print_pulse_stats, NULL);

    printf("\n--- Simulating N=3 Higher-Order Soliton ---\n");

    /* Reset for N=3 soliton */
    double P0_N3 = 9.0 * P_0;
    soliton_input_envelope(A, N_pts, dt, T_0, P0_N3);

    PropagationParams prop3 = {
        .alpha = 0.0, .beta2 = beta2, .beta3 = 0.0,
        .gamma = gamma, .T_R = 0.0, .f_R = 0.0,
        .L = 2.0 * z_0
    };

    print_pulse_stats(0.0, A, N_pts, NULL);
    SSFM_propagate_adaptive(A, N_pts, dt, prop3.L, &prop3, 0.05,
                             print_pulse_stats, NULL);

    /* L2: Compare with linear propagation */
    printf("\n--- Linear Propagation Comparison (? = 0) ---\n");
    soliton_input_envelope(A, N_pts, dt, T_0, P_0);
    PropagationParams prop_lin = {
        .alpha = 0.0, .beta2 = beta2, .beta3 = 0.0,
        .gamma = 0.0, .T_R = 0.0, .f_R = 0.0,
        .L = 2.0 * z_0
    };
    print_pulse_stats(0.0, A, N_pts, NULL);
    SSFM_propagate_adaptive(A, N_pts, dt, prop_lin.L, &prop_lin, 0.05,
                             print_pulse_stats, NULL);

    /* Compute final spectrum */
    double *freq = (double *)malloc(N_pts * sizeof(double));
    double *spect = (double *)malloc(N_pts * sizeof(double));
    if (freq && spect) {
        compute_spectrum(A, N_pts, dt, freq, spect);
        printf("\nSpectral width (estimate): ");
        double max_spec = 0.0;
        for (int i = 0; i < N_pts; i++) {
            if (spect[i] > max_spec) max_spec = spect[i];
        }
        printf("peak spectral density = %.3e\n", max_spec);
    }

    free(A);
    free(freq);
    free(spect);

    printf("\n==================================================\n");
    printf("  Soliton simulation complete.\n");
    printf("==================================================\n");
    return 0;
}
