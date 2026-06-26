/* example_soliton.c - Optical soliton propagation in fiber
 * Demonstrates fundamental and higher-order soliton evolution
 * using the split-step Fourier method.
 *
 * Canonical problem: "What pulse parameters form a fundamental
 * soliton in standard single-mode fiber at 1550 nm?"
 *
 * Course: MIT 8.07, Agrawal Ch.5
 */

#include <stdio.h>
#include <math.h>
#include "nlo_nlse.h"
#include "nlo_chi3.h"
#include "nlo_utils.h"

int main(void) {
    printf("=====================================================\n");
    printf(" Example: Optical Soliton in SMF-28 Fiber\n");
    printf("=====================================================\n\n");

    /* Fiber parameters (SMF-28 at 1550 nm) */
    double lambda_nm = 1550.0;
    double beta2 = -21.4e-27;     /* s^2/m  (~ -21.4 ps^2/km) */
    double beta3 = 0.1e-39;       /* s^3/m  (small TOD) */
    double alpha = 0.2 / 4.343e3; /* 0.2 dB/km -> 1/m */
    double gamma = 1.3e-3;        /* 1/(W*m) */
    double n2 = 2.6e-20;          /* m^2/W (silica) */
    double A_eff = 80.0;          /* um^2 */

    /* 1. Calculate soliton parameters */
    printf("Fiber parameters:\n");
    printf("  beta_2 = %.2e s^2/m  (%.1f ps^2/km)\n",
           beta2, beta2 * 1e27);
    printf("  gamma  = %.3e 1/(W*m)  (%.2f /(W*km))\n",
           gamma, gamma * 1e3);
    printf("  alpha  = %.4f 1/m  (%.2f dB/km)\n",
           alpha, alpha * 4.343e3);

    /* Desired pulse width */
    double T0_fs = 1000.0;  /* 1 ps FWHM -> T0 = TFWHM / 1.763 ~ 0.567 ps */
    double TFWHM_fs = 1000.0;
    double T0_s = TFWHM_fs * 1e-15 / 1.763;
    double T0_fs_actual = T0_s * 1e15;

    printf("\nPulse parameters:\n");
    printf("  TFWHM = %.0f fs\n", TFWHM_fs);
    printf("  T0 = %.2f fs\n", T0_fs_actual);

    /* 2. Fundamental soliton condition: N=1 */
    /* P0 = |beta2| / (gamma * T0^2) */
    double P0_N1 = fabs(beta2) / (gamma * T0_s * T0_s);
    printf("\nFor N=1 fundamental soliton:\n");
    printf("  Required peak power P0 = %.4f W\n", P0_N1);

    double L_D = nlo_L_D(T0_fs_actual, beta2);
    double L_NL = nlo_L_NL(gamma, P0_N1);
    printf("  L_D  = %.3f m  (dispersion length)\n", L_D);
    printf("  L_NL = %.3f m  (nonlinear length)\n", L_NL);

    /* 3. Check soliton order */
    double N = nlo_soliton_order(gamma, P0_N1, T0_fs_actual, beta2);
    printf("  Soliton order N = %.3f\n\n", N);

    /* 4. Soliton properties */
    double z0 = nlo_soliton_period(L_D);
    double E_sol = nlo_soliton_energy(P0_N1, T0_fs_actual);
    printf("Soliton properties:\n");
    printf("  Soliton period z0 = %.3f m\n", z0);
    printf("  Soliton energy E = %.3f pJ\n", E_sol * 1e12);

    /* 5. N=2 soliton */
    double P0_N2 = 4.0 * P0_N1;  /* N=2 requires 4x power */
    printf("\nFor N=2 soliton:\n");
    printf("  Required peak power = %.4f W\n", P0_N2);
    printf("  Periodically returns to initial shape at z = z0, 2*z0, ...\n");

    /* 6. Critical power for self-focusing in fiber */
    double P_cr = nlo_critical_power_self_focusing(lambda_nm, 1.45, n2 * 1e4);
    printf("\nSelf-focusing:\n");
    printf("  Critical power P_cr = %.2f MW\n", P_cr / 1e6);
    printf("  (Not relevant for single-mode fiber — spatial soliton)\n");

    /* 7. Modulation instability for CW pump */
    double P0_cw = 1.0;  /* 1 W CW */
    double wc = nlo_mi_cutoff_frequency(gamma, P0_cw, beta2);
    double w_peak = nlo_mi_peak_frequency(gamma, P0_cw, beta2);
    double g_max = nlo_mi_max_gain(gamma, P0_cw);

    printf("\nModulation instability (1 W CW pump):\n");
    printf("  Cutoff frequency wc = %.2e rad/s\n", wc);
    printf("  Peak gain at w = %.2e rad/s\n", w_peak);
    printf("  Maximum gain g_max = %.2e 1/m\n", g_max);
    printf("  Gain bandwidth: %.2f THz\n",
           wc / (2.0 * M_PI * 1e12));

    /* 8. Effective length for Raman scattering */
    double L_fiber = 10000.0;  /* 10 km */
    double L_eff = nlo_effective_length(L_fiber, alpha);
    printf("\nEffective length for 10 km fiber:\n");
    printf("  L_eff = %.1f m  (vs %.0f m physical)\n", L_eff, L_fiber);

    printf("\nDone.\n");
    return 0;
}