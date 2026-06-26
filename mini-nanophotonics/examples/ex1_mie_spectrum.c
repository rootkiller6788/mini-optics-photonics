/* ex1_mie_spectrum.c -- Mie Scattering Spectrum for Au nanosphere */
#include "nanophotonics.h"
#include <stdio.h>
#include <math.h>
int main(void) {
    printf("=== Mie Scattering Spectrum: Au nanosphere ===\n");
    double radius = 50e-9, n_medium = 1.33;
    printf("Radius: %.0f nm, Medium n: %.2f\n\n", radius*1e9, n_medium);
    printf("  lambda(nm)   x      Q_ext   Q_sca   Q_abs\n");
    for (int i = 0; i < 21; i++) {
        double lambda = 400e-9 + 400e-9 * i / 20.0;
        double omega = 2.0 * 3.141592653589793 * 2.99792458e8 / lambda;
        npx eps_Au = np_drude_eps(omega, 1.37e16, 1.2e14);
        np_mie_result *mie = np_mie_full(lambda, radius, csqrt(eps_Au), n_medium, 0);
        if (mie) {
            printf("  %6.0f     %5.2f  %6.3f  %6.3f  %6.3f\n",
                   lambda*1e9, mie->x, mie->Q_ext, mie->Q_sca, mie->Q_abs);
            np_mie_result_free(mie);
        }
    }
    printf("\nLSPR expected near 520 nm (green).\n");
    return 0;
}
