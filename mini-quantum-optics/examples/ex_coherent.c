/* ex_coherent.c - Coherent state photon statistics example */
/* Demonstrates: coherent state construction, photon statistics, Mandel Q */
#include "quantum_optics.h"
#include <stdio.h>

int main(void) {
    printf("=== Coherent State Photon Statistics ===\n\n");
    int cutoff = 64;

    /* Create coherent states with different amplitudes */
    double alphas[] = {0.5, 1.0, 2.0, 3.0, 5.0};
    int n_alphas = sizeof(alphas) / sizeof(alphas[0]);

    printf("%8s %10s %10s %10s %10s %10s\n",
           "|alpha|", "<n>", "Var(n)", "g2(0)", "Q_M", "Type");
    printf("--------------------------------------------------------------\n");

    for (int i = 0; i < n_alphas; i++) {
        double complex alpha = alphas[i] + 0.0*I;
        QOState *coh = qo_coherent(alpha, cutoff);
        if (!coh) continue;

        QOPhotonStatistics s = qo_photon_statistics(coh);
        double abs_alpha = cabs(alpha);

        const char *type;
        if (s.mandel_Q < -0.01) type = "sub-Poisson";
        else if (s.mandel_Q > 0.01) type = "super-Poisson";
        else type = "Poissonian";

        printf("%8.2f %10.4f %10.4f %10.4f %10.4f %10s\n",
               abs_alpha, s.mean_n, s.var_n, s.g2_zero, s.mandel_Q, type);
        qo_state_free(coh);
    }

    /* Show photon number distribution for alpha=2 */
    printf("\n--- Photon Distribution for |alpha|=2.0 ---\n");
    QOState *c2 = qo_coherent(2.0 + 0.0*I, cutoff);
    printf(" n    P(n)          bar\n");
    for (int n = 0; n < 15; n++) {
        double pn = creal(c2->coeffs[n] * conj(c2->coeffs[n]));
        printf("%2d   %10.6f  ", n, pn);
        int bar_len = (int)(pn * 100);
        for (int b = 0; b < bar_len && b < 60; b++) printf("*");
        printf("\n");
    }
    qo_state_free(c2);

    return 0;
}
