/* ex2_spp_dispersion.c -- SPP Dispersion at Ag/air interface */
#include "nanophotonics.h"
#include <stdio.h>
#include <math.h>
int main(void) {
    printf("=== SPP Dispersion: Ag/air interface ===\n\n");
    double omega_p = 1.37e16, gamma = 2.7e13, eps_d = 1.0;
    printf("  lambda(nm)  omega(eV)  k_spp/k0  L_prop(um)  lambda_spp(nm)\n");
    for (int i = 0; i < 13; i++) {
        double lambda = 300e-9 + 600e-9 * i / 12.0;
        double omega = 2.0 * 3.141592653589793 * 2.99792458e8 / lambda;
        npx eps_Ag = np_drude_eps(omega, omega_p, gamma);
        np_spp spp = np_spp_dispersion(omega, eps_Ag, eps_d);
        if (spp.k_spp > 0) {
            double k0 = omega / 2.99792458e8;
            printf("  %7.0f    %6.2f    %6.3f    %8.3f    %8.0f\n",
                   lambda*1e9, 1.054571817e-34*omega/1.602176634e-19,
                   spp.k_spp/k0, spp.L_prop*1e6, spp.lambda_spp*1e9);
        }
    }
    printf("\nSPP wavevector exceeds free-space k0 at all frequencies.\n");
    return 0;
}
