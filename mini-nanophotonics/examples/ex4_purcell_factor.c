/* ex4_purcell_factor.c -- Purcell Effect in Optical Cavities */
#include "nanophotonics.h"
#include <stdio.h>
#include <math.h>
int main(void) {
    printf("=== Purcell Effect and Cavity QED ===\n\n");
    double lambda = 600e-9, n = 2.0;
    double Q_fp = np_fabry_perot_Q(0.99, 0.99, 1e-6, n);
    double V_gauss = np_mode_volume_gaussian(1e-6, 1e-6);
    double Fp = np_purcell_factor(lambda, n, Q_fp, V_gauss);
    printf("Fabry-Perot cavity: Q=%.1e, V=%.2e m^3\n", Q_fp, V_gauss);
    printf("  Purcell factor Fp = %.1f\n\n", Fp);
    double Q_phc = 1e6;
    double V_phc = np_mode_volume_phc_cavity(0.5);
    double Fp_phc = np_purcell_factor(lambda, 3.5, Q_phc, V_phc);
    printf("Photonic crystal cavity: Q=%.1e, V=%.2e m^3\n", Q_phc, V_phc);
    printf("  Purcell factor Fp = %.1f\n\n", Fp_phc);
    double g = 1e11, kappa = 1e10, gamma_d = 1e9;
    int strong = np_strong_coupling_check(g, kappa, gamma_d);
    double Omega_R = np_vacuum_rabi_splitting(g);
    printf("Strong coupling: %s\n", strong ? "YES" : "NO");
    printf("Vacuum Rabi splitting: %.1f GHz\n", Omega_R/(6.283185307179586*1e9));
    return 0;
}
