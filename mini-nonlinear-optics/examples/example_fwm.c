/* example_fwm.c - Four-Wave Mixing in optical fiber
 * Demonstrates degenerate FWM: 2*w_pump -> w_signal + w_idler
 *
 * Canonical problem: "What signal gain can I achieve via FWM
 * in a highly nonlinear fiber with 100 mW pump?"
 *
 * Course: MIT 8.07, Boyd Ch.4, Agrawal Ch.10
 */

#include <stdio.h>
#include <math.h>
#include "nlo_chi3.h"
#include "nlo_utils.h"

int main(void) {
    printf("=====================================================\n");
    printf(" Example: Four-Wave Mixing in HNLF\n");
    printf("=====================================================\n\n");

    /* Highly Nonlinear Fiber parameters */
    double lambda_pump_nm = 1550.0;
    double lambda_signal_nm = 1555.0;  /* 5 nm detuning */
    double n2 = 2.6e-20;               /* m^2/W */
    double A_eff = 11.5;               /* um^2 (HNLF) */
    double L_fiber = 500.0;            /* 500 m */
    double alpha = 0.7 / 4.343e3;      /* 0.7 dB/km */
    double P_pump_W = 0.1;             /* 100 mW */

    /* 1. Compute nonlinear coefficient */
    double gamma = nlo_nonlinear_coefficient(lambda_pump_nm, n2, A_eff);
    printf("Fiber parameters:\n");
    printf("  A_eff = %.1f um^2\n", A_eff);
    printf("  gamma = %.2f /(W*km)\n", gamma * 1e3);
    printf("  Length = %.0f m\n", L_fiber);

    /* 2. Effective length */
    double L_eff = nlo_effective_length(L_fiber, alpha);
    printf("  L_eff = %.1f m\n", L_eff);

    /* 3. Frequency detuning */
    double c_ms = 2.99792458e8;
    double freq_pump = c_ms / (lambda_pump_nm * 1e-9);
    double freq_signal = c_ms / (lambda_signal_nm * 1e-9);
    double dw = 2.0 * M_PI * (freq_signal - freq_pump);  /* angular freq */
    double df_THz = (freq_signal - freq_pump) / 1e12;

    printf("\nFrequency parameters:\n");
    printf("  Pump wavelength: %.1f nm  (%.3f THz)\n",
           lambda_pump_nm, freq_pump / 1e12);
    printf("  Signal wavelength: %.1f nm  (%.3f THz)\n",
           lambda_signal_nm, freq_signal / 1e12);
    printf("  Detuning: %.3f THz\n", df_THz);

    /* 4. Linear phase mismatch from GVD */
    /* beta_2 for standard SMF ~ -20 ps^2/km = -20e-27 s^2/m */
    /* For HNLF, assume similar dispersion but higher gamma */
    double beta2 = -10e-27;  /* s^2/m */
    double Dk_L = nlo_fwm_linear_dk(beta2, 0.0, dw);
    printf("\nPhase mismatch:\n");
    printf("  Dk_L = %.4e 1/m\n", Dk_L);

    /* 5. Nonlinear phase mismatch */
    double Dk_NL = 2.0 * gamma * P_pump_W;
    printf("  Dk_NL = %.4e 1/m\n", Dk_NL);

    /* 6. Total phase mismatch */
    double Dk_total = Dk_L + Dk_NL;
    printf("  Dk_total = %.4e 1/m\n", Dk_total);

    /* 7. FWM efficiency and signal gain */
    double eta = nlo_fwm_efficiency(gamma, P_pump_W, L_fiber, Dk_total);
    double G_s = nlo_fwm_signal_gain(gamma, P_pump_W, L_fiber, Dk_total);

    printf("\n========================================\n");
    printf(" RESULTS\n");
    printf("========================================\n");
    printf("  FWM conversion efficiency: %.4e  (%.2e dB)\n",
           eta, 10.0 * log10(eta + 1e-30));
    printf("  FWM signal gain: %.4f  (%.2f dB)\n",
           G_s, 10.0 * log10(G_s));

    /* 8. Sweep over detuning to find gain bandwidth */
    printf("\nFWM gain vs detuning:\n");
    printf("  Detuning[THz]  Dk_L[1/m]  Dk_total[1/m]  Gain[dB]\n");
    printf("  -------------------------------------------------\n");

    double df;
    for (df = 0.0; df <= 2.0; df += 0.25) {
        double dw_sweep = 2.0 * M_PI * df * 1e12;
        double Dk_L_sweep = nlo_fwm_linear_dk(beta2, 0.0, dw_sweep);
        double Dk_total_sweep = Dk_L_sweep + Dk_NL;
        double G_sweep = nlo_fwm_signal_gain(gamma, P_pump_W,
                                              L_fiber, Dk_total_sweep);
        double gain_dB = 10.0 * log10(G_sweep);
        printf("  %.2f            %.2e    %.2e      %.2f\n",
               df, Dk_L_sweep, Dk_total_sweep, gain_dB);
    }

    /* 9. Compare with ideal phase-matched case */
    double G_ideal = nlo_fwm_signal_gain(gamma, P_pump_W, L_fiber, 0.0);
    double gain_ideal_dB = 10.0 * log10(G_ideal);
    printf("\n  Ideal gain (Dk=0): %.2f dB\n", gain_ideal_dB);

    printf("\nDone.\n");
    return 0;
}