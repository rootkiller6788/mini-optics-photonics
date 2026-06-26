/**
 * @file example_edfa_link.c
 * @brief Example: EDFA-Amplified Optical Communication Link Budget
 *
 * Demonstrates L1-L7 knowledge: designs a submarine cable link using
 * EDFA amplification, computing OSNR, noise figure, gain saturation,
 * and ASE-limited maximum reach.
 *
 * This models a transatlantic submarine fiber optic link (e.g., MAREA cable:
 * Virginia Beach ? Bilbao, ~6600 km), the highest-capacity undersea cable.
 *
 * L1: EDFA gain, noise figure, saturation power
 * L2: population inversion, spontaneous emission
 * L4: rate equations (Giles model)
 * L5: saturated gain computation
 * L6: telecom repeatered link
 * L7: submarine cable application, link budget engineering
 *
 * Reference: C. R. Giles & E. Desurvire, J. Lightwave Technol. 9, 271 (1991)
 *            ITU-T G.977 ? Characteristics of optically amplified
 *            submarine fibre optic cable systems
 */

#include <stdio.h>
#include <math.h>
#include "fiber_core.h"
#include "fiber_attenuation.h"
#include "fiber_amplifier.h"

int main(void) {
    printf("==================================================\n");
    printf("  Submarine EDFA Link Budget ? Transatlantic Cable\n");
    printf("==================================================\n\n");

    /**
     * Transatlantic link parameters (MAREA-like):
     * - Total length: ~6,600 km
     * - Span length: ~80 km between repeaters
     * - Fiber loss: 0.20 dB/km (ITU-T G.652)
     * - EDFA noise figure: 4.5 dB
     * - Launch power per channel: 0 dBm
     * - Required OSNR at receiver (for QPSK @ 100G): ~12.5 dB in 0.1 nm
     */

    /* System parameters */
    double span_length_km = 80.0;
    double span_loss_dB_per_km = 0.20;
    double span_loss_dB = span_length_km * span_loss_dB_per_km;
    int N_spans_total = 82; /* ~6600 km / 80 km */
    double total_length_km = span_length_km * N_spans_total;

    printf("Link Configuration:\n");
    printf("  Total length:         %.0f km\n", total_length_km);
    printf("  Span length:          %.0f km\n", span_length_km);
    printf("  Number of spans:      %d\n", N_spans_total);
    printf("  Span loss:            %.1f dB\n", span_loss_dB);
    printf("  Total loss (unamplified): %.1f dB\n", span_loss_dB * N_spans_total);

    /* EDFA parameters (per amplifier/repeater) */
    EDFAParams edfa = {
        .alpha_s = 2.0,     /* dB/m absorption at signal */
        .g_star_s = 3.0,    /* dB/m gain fully inverted */
        .alpha_p = 1.5,     /* dB/m pump absorption */
        .g_star_p = 0.0,
        .zeta = 0.05,       /* saturation parameter 1/mW */
        .L = 15.0,          /* EDF length 15 m */
        .P_pump_in = 150.0, /* pump power 150 mW */
        .P_signal_in = 1.0, /* input signal ~0 dBm */
        .lambda_signal = 1550.0,
        .lambda_pump = 980.0,
        .h_planck = 6.62607015e-34,
        .nu_s = 1.934e14,
        .nu_p = 3.059e14,
        .Delta_nu = 12.5e9, /* 0.1 nm bandwidth */
        .n_ASE_spatial = 1
    };

    /* L5: Solve Giles model for the EDFA */
    printf("\n--- EDFA Repeater Characteristics ---\n");
    EDFAResult amp = EDFA_giles_model(&edfa);
    printf("Signal input:           %.2f mW (%.1f dBm)\n",
           edfa.P_signal_in, 10.0 * log10(edfa.P_signal_in));
    printf("Signal output:          %.2f mW (%.1f dBm)\n",
           amp.P_signal_out, 10.0 * log10(amp.P_signal_out));
    printf("EDFA gain:              %.1f dB (compensates span loss: %.1f dB)\n",
           amp.gain_dB, span_loss_dB);
    printf("Noise figure:           %.1f dB\n", amp.noise_figure);
    printf("ASE forward power:      %.4f mW (%.1f dBm)\n",
           amp.P_ASE_forward, 10.0 * log10(amp.P_ASE_forward + 1e-30));
    printf("Residual pump:          %.1f mW\n", amp.P_pump_out);
    printf("Saturation output P:    %.1f mW (%.1f dBm)\n",
           amp.saturation_power_out,
           10.0 * log10(amp.saturation_power_out));

    /* L7: Per-span OSNR calculation */
    printf("\n--- OSNR Link Budget (per span) ---\n");
    double P_launch_dBm = 0.0;
    double osnr_per_span = link_budget_OSNR_dBm(
        P_launch_dBm, amp.noise_figure,
        edfa.h_planck, edfa.nu_s, edfa.Delta_nu);
    printf("Launch power:           %.1f dBm\n", P_launch_dBm);
    printf("Per-span OSNR (0.1 nm): %.1f dB\n", osnr_per_span);

    /* L7: Accumulated OSNR after N spans */
    printf("\n--- Accumulated OSNR vs Number of Spans ---\n");
    printf("Spans  |  OSNR (dB/0.1nm)  |  Q-factor (dB)  |  Status\n");
    printf("-------|-------------------|----------------|----------\n");

    double OSNR_thresholds[] = {8.5, 11.5, 14.0, 16.5};
    const char *mod_formats[] = {"BPSK", "QPSK", "8-QAM", "16-QAM"};

    for (int n = 1; n <= N_spans_total; n += (N_spans_total > 20 ? 10 : 1)) {
        /* OSNR after N identical spans: OSNR_N = OSNR_1 - 10*log10(N) */
        double OSNR_N = osnr_per_span - 10.0 * log10((double)n);

        /* Determine viable modulation format */
        const char *best_format = "None";
        for (int m = 0; m < 4; m++) {
            if (OSNR_N >= OSNR_thresholds[m]) best_format = mod_formats[m];
        }

        printf("%5d  |  %14.1f  |  %11.1f  |  %s\n",
               n, OSNR_N, OSNR_N + 1.76, best_format);
    }

    /* L7: Total link summary */
    double OSNR_total = osnr_per_span - 10.0 * log10((double)N_spans_total);
    printf("\n--- Link Summary (MAREA-like Submarine Cable) ---\n");
    printf("End-to-end OSNR:        %.1f dB (0.1 nm BW)\n", OSNR_total);
    printf("Supported format:       %s\n",
           OSNR_total >= 11.5 ? "QPSK (100G per ?)" :
           OSNR_total >= 8.5 ? "BPSK (50G per ?)" : "Not viable");

    /* ASE-limited reach analysis */
    double max_reach = ASE_limited_reach_km(
        10, span_loss_dB, amp.gain_dB, amp.noise_figure, 12.5);
    printf("ASE-limited reach:      %.0f km (for QPSK @ OSNR > 12.5 dB)\n",
           max_reach);

    /**
     * Real-world reference:
     * - MAREA cable: 6,600 km, 8 fiber pairs, 224 Tbps total capacity
     * - Dunant cable: 6,600 km, 12 fiber pairs, 250 Tbps (Google, 2021)
     * - These use space-division multiplexing (SDM) with EDFA repeaters
     *   spaced ~70-80 km apart, achieving ~20 Tbps per fiber pair.
     */
    printf("\n==================================================\n");
    printf("  Link budget analysis complete.\n");
    printf("  Reference: MAREA (2018), Dunant (2021) submarine cables.\n");
    printf("==================================================\n");
    return 0;
}
