/* ex_jc_model.c - Jaynes-Cummings model: vacuum Rabi oscillations */
/* Demonstrates: JC Hamiltonian, dressed states, collapse-revival */
#include "quantum_optics.h"
#include <stdio.h>

int main(void) {
    printf("=== Jaynes-Cummings Model ===\n\n");

    /* Parameters: optical cavity coupled to an atom */
    double omega_a = 2.0 * M_PI * 3.5e14; /* Atomic transition ~850 nm */
    double omega_c = omega_a;              /* Resonant cavity */
    double g = 2.0 * M_PI * 5.0e7;       /* Coupling ~50 MHz */
    double gamma = 2.0 * M_PI * 1.0e6;   /* Spontaneous emission ~1 MHz */
    double kappa = 2.0 * M_PI * 2.0e6;   /* Cavity decay ~2 MHz */

    QOJCSystem jc = qo_jc_create(omega_a, omega_c, g, gamma, kappa);

    /* Vacuum Rabi frequency */
    double Omega0 = qo_jc_vacuum_rabi_freq(&jc);
    printf("Vacuum Rabi frequency: Omega_0 = %.3e rad/s (%.1f MHz)\n",
           Omega0, Omega0 / (2.0 * M_PI * 1e6));
    printf("Strong coupling: g > (kappa,gamma) ? %s\n",
           (g > kappa && g > gamma) ? "YES" : "NO");

    /* Dressed state energies */
    printf("\nDressed state energies (n=0..2):\n");
    double energies[9];
    qo_jc_eigenstates(&jc, 2, energies);
    for (int n = 0; n <= 2; n++) {
        printf("  n=%d: E_-/hbar=%.3e, E_+/hbar=%.3e rad/s\n",
               n, energies[2*n+1]/QO_HBAR, energies[2*n+2]/QO_HBAR);
    }

    /* JC population oscillations */
    printf("\nVacuum Rabi oscillations (excited atom, empty cavity):\n");
    printf("  t (ns)    P_e(t)\n");
    int cutoff = 32;
    QOState *vac = qo_vacuum(cutoff);
    double period = 2.0 * M_PI / Omega0;
    for (int i = 0; i <= 10; i++) {
        double t = (double)i * period / 10.0;
        double pe;
        qo_jc_population(&jc, t, 1, vac, &pe);
        printf("  %.3f   %.4f\n", t * 1e9, pe);
    }
    qo_state_free(vac);

    return 0;
}
