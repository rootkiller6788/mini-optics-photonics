/* ex_entanglement.c - Bell states, CHSH inequality, QKD */
/* Demonstrates: EPR states, concurrence, CHSH violation */
#include "quantum_optics.h"
#include <stdio.h>

int main(void) {
    printf("=== Entanglement and Bell Inequalities ===\n\n");

    /* Create Bell states */
    const char *names[] = {"|Phi+>", "|Phi->", "|Psi+>", "|Psi->"};
    printf("Bell States:\n");
    printf("%-10s %12s %12s %12s\n", "State", "Concurrence", "CHSH S", "Violation?");
    printf("---------------------------------------------------\n");

    for (int i = 0; i < 4; i++) {
        QOEPRState bell = qo_epr_bell_state(i);
        double S = qo_chsh_S_max(&bell);
        int violates = qo_bell_violates(&bell);
        printf("%-10s %12.6f %12.6f %12s\n",
               names[i], bell.concurrence, S, violates ? "YES" : "NO");
    }

    /* Test CHSH for different angles */
    printf("\nCHSH correlation E(a,b) for |Phi+>:\n");
    QOEPRState phi_plus = qo_epr_bell_state(0);
    printf("  a(deg)  b(deg)  E(a,b)\n");
    for (int ia = 0; ia <= 4; ia++) {
        double a = (double)ia * M_PI / 8.0;
        double b = M_PI / 8.0;
        double E = qo_chsh_correlation(&phi_plus, a, b);
        printf("  %6.1f  %6.1f  %+.4f\n", a*180.0/M_PI, b*180.0/M_PI, E);
    }

    /* Entanglement entropy vs concurrence */
    printf("\nEntanglement entropy S vs concurrence C:\n");
    printf("  C        S(C)\n");
    for (int i = 0; i <= 10; i++) {
        double C = (double)i / 10.0;
        double S = qo_entanglement_of_formation(C);
        printf("  %.2f    %.4f\n", C, S);
    }

    return 0;
}
