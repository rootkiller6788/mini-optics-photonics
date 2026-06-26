/* ex3_phc_bandgap.c -- 1D Photonic Crystal GaAs/AlAs Bragg Stack */
#include "nanophotonics.h"
#include <stdio.h>
#include <math.h>
int main(void) {
    printf("=== 1D Photonic Crystal: GaAs/AlAs Bragg Stack ===\n\n");
    double n_GaAs = 3.5, n_AlAs = 3.0, lambda0 = 980e-9;
    double d_GaAs = lambda0/(4.0*n_GaAs), d_AlAs = lambda0/(4.0*n_AlAs);
    printf("Design wavelength: %.0f nm\n", lambda0*1e9);
    printf("GaAs: n=%.1f, d=%.1f nm\n", n_GaAs, d_GaAs*1e9);
    printf("AlAs: n=%.1f, d=%.1f nm\n", n_AlAs, d_AlAs*1e9);
    double lambda_B = np_bragg_wavelength(n_GaAs,n_AlAs,d_GaAs,d_AlAs,1,0.0);
    printf("\nBragg wavelength (1st order): %.0f nm\n", lambda_B*1e9);
    double gap_width = np_phc_1d_gap_width(n_GaAs,n_AlAs,d_GaAs,d_AlAs);
    double ratio = np_phc_1d_gap_midgap_ratio(n_GaAs,n_AlAs,d_GaAs,d_AlAs);
    printf("Gap-midgap ratio: %.3f (%.1f%%)\n", ratio, ratio*100.0);
    int N_pairs[] = {2,5,10,20};
    printf("\n  N_pairs  Reflectance\n");
    for (int i=0; i<4; i++) {
        double R = np_quarter_wave_R(1.0,1.0,n_GaAs,n_AlAs,N_pairs[i]);
        printf("  %4d     %.6f\n", N_pairs[i], R);
    }
    printf("\nReflectance approaches 1 as N increases.\n");
    return 0;
}
