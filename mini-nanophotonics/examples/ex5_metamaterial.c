/* ex5_metamaterial.c -- Metamaterial Design and Analysis */
#include "nanophotonics.h"
#include <stdio.h>
#include <math.h>
int main(void) {
    printf("=== Metamaterial Design and Analysis ===\n\n");
    double omega = 3e15;
    npx eps_Au = np_drude_eps(omega, 1.37e16, 1.2e14);
    npx eps_SiO2 = 2.25;
    npx eps_MG = np_maxwell_garnett(eps_SiO2, eps_Au, 0.1);
    double n_mg, k_mg;
    np_refractive_index(eps_MG, &n_mg, &k_mg);
    printf("MG EMT (Au in SiO2, f=0.1): eps=%.3f+i%.3f, n=%.3f+i%.3f\n",
           creal(eps_MG), cimag(eps_MG), n_mg, k_mg);
    double eps_B = np_bruggeman_eps(11.7, 1.0, 0.5, 100, 1e-6);
    printf("Bruggeman (Si/air, f=0.5): eps_eff=%.3f\n", eps_B);
    double wp_wire = np_wire_medium_omega_p(1e-5, 1e-6);
    npx eps_wire = 1.0 - (wp_wire*wp_wire)/(omega*omega + I*1e10*omega);
    npx mu_srr = 0.5 - 0.1*I;
    int neg_idx = np_negative_index_check(eps_wire, mu_srr);
    printf("Negative index check: %s\n", neg_idx ? "YES" : "NO");
    double f_SRR = np_srr_resonance_freq(1e-6, 2e-7, 1e-7, 1e-7, 1);
    printf("SRR resonance: %.1f THz (lambda=%.1f um)\n",
           f_SRR/(6.283185307179586*1e12),
           2.99792458e8*6.283185307179586/f_SRR*1e6);
    return 0;
}
