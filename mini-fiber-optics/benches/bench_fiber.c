/**
 * @file bench_fiber.c
 * @brief Performance benchmarks for fiber optics computations.
 *
 * Measures throughput of key algorithms: SSFM propagation, transfer
 * matrix method, root-finding for characteristic equation,
 * and Sellmeier evaluation.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <time.h>
#include "fiber_core.h"
#include "fiber_modes.h"
#include "fiber_dispersion.h"
#include "fiber_propagation.h"
#include "fiber_bragg.h"

#define N_ITER 1000

static double get_time_ms(void) {
    return (double)clock() / CLOCKS_PER_SEC * 1000.0;
}

int main(void) {
    printf("=== Fiber Optics Benchmarks ===\n\n");
    double t_start, t_elapsed;

    /* Benchmark 1: Sellmeier evaluation */
    printf("Sellmeier index evaluation (%d iterations)... ", N_ITER * 100);
    t_start = get_time_ms();
    volatile double sum_n = 0.0;
    for (int i = 0; i < N_ITER * 100; i++) {
        sum_n += sellmeier_index(1.55, &SELLMEIER_SIO2);
    }
    t_elapsed = get_time_ms() - t_start;
    printf("%.2f ms (%.1f ns/eval)\n", t_elapsed, t_elapsed * 1e6 / (N_ITER * 100));

    /* Benchmark 2: Characteristic equation root-finding */
    printf("b-parameter exact root-finding (%d iters)... ", N_ITER);
    t_start = get_time_ms();
    volatile double sum_b = 0.0;
    for (int i = 0; i < N_ITER; i++) {
        double V = 1.5 + (double)i / N_ITER * 8.0;
        sum_b += b_parameter_exact(V);
    }
    t_elapsed = get_time_ms() - t_start;
    printf("%.2f ms (%.1f ?s/root)\n", t_elapsed, t_elapsed * 1e3 / N_ITER);

    /* Benchmark 3: SSFM step */
    int N_pts = 256;
    double dt = 0.2e-12;
    int N_ssfm = 100;
    printf("SSFM step on %d points (%d repetitions)... ", N_pts, N_ssfm);

    double complex *A = (double complex *)malloc(N_pts * sizeof(double complex));
    PropagationParams params = {.alpha=0, .beta2=-20e-27, .beta3=0,
                                 .gamma=1.1e-3, .T_R=0, .f_R=0, .L=1000};
    /* Initialize */
    for (int i = 0; i < N_pts; i++) A[i] = exp(-(i-N_pts/2)*(i-N_pts/2)*dt*dt/(2e-24));

    t_start = get_time_ms();
    for (int i = 0; i < N_ssfm; i++) {
        SSFM_step(A, N_pts, dt, 1.0, &params);
    }
    t_elapsed = get_time_ms() - t_start;
    printf("%.2f ms (%.1f ?s/step)\n", t_elapsed, t_elapsed * 1e3 / N_ssfm);

    /* Benchmark 4: Transfer matrix FBG spectrum */
    int N_lambda = 100;
    printf("FBG transfer matrix spectrum (%d ? points)... ", N_lambda);
    FBGParams fbg_params = {
        .n_eff = 1.447, .delta_n = 1e-4, .period = 0.535e-6,
        .length = 0.01, .chirp = 0.0, .N_periods = 100,
        .apodization_type = 0
    };
    FBGResponse *resp = (FBGResponse *)malloc(N_lambda * sizeof(FBGResponse));

    t_start = get_time_ms();
    for (int iter = 0; iter < 50; iter++) {
        FBG_transfer_matrix_spectrum(&fbg_params, 1549e-9, 1551e-9,
                                      N_lambda, resp);
    }
    t_elapsed = get_time_ms() - t_start;
    printf("%.2f ms (%.1f ?s/eval)\n", t_elapsed, t_elapsed * 1e3 / 50);

    /* Benchmark 5: Dispersion data computation */
    printf("Full dispersion computation (%d iters)... ", N_ITER * 10);
    t_start = get_time_ms();
    volatile double sum_D = 0.0;
    for (int i = 0; i < N_ITER * 10; i++) {
        DispersionData dd = compute_dispersion(1.55, &SELLMEIER_SIO2);
        sum_D += dd.D;
    }
    t_elapsed = get_time_ms() - t_start;
    printf("%.2f ms (%.1f ?s/eval)\n", t_elapsed, t_elapsed * 1e3 / (N_ITER * 10));

    free(A);
    free(resp);
    printf("\n=== Benchmarks complete. ===\n");
    (void)sum_n; (void)sum_b; (void)sum_D;
    return 0;
}
