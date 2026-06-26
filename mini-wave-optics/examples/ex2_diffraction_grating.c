/**
 * ex2_diffraction_grating.c - Diffraction patterns (L6)
 * Fraunhofer: single slit, N-slit grating, circular aperture.
 * Reference: Hecht sec10.2, Born & Wolf sec8.5-8.6
 */
#include "wave_optics.h"
#include <stdio.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
    double a=0.1e-3, d=0.5e-3, lambda=500e-9;
    printf("Fraunhofer Diffraction Patterns\n");
    printf("a=%.0f um, d=%.0f um, lambda=%.0f nm\n\n", a*1e6, d*1e6, lambda*1e9);
    printf("--- Single Slit (a=%.0f um) ---\n", a*1e6);
    printf("  theta [mrad]    I/I0\n");
    for (int i=-15; i<=15; i++) {
        double th=i*1e-3, I_val=single_slit_intensity(a,lambda,th,1.0);
        printf("  %8.1f       %.4f\n", th*1e3, I_val);
    }
    printf("\n--- N-Slit Grating ---\n");
    int Nvals[]={2,5,10};
    for (int ni=0; ni<3; ni++) {
        int N=Nvals[ni];
        printf("  N=%d:\n", N);
        for (int i=-20; i<=20; i++) {
            double th=i*0.25e-3, I_val=n_slit_intensity(N,a,d,lambda,th,1.0);
            if (I_val>0.005) printf("    %6.2f mrad: %.4f\n", th*1e3, I_val);
        }
    }
    printf("\n--- Circular Aperture (D=2.0 mm) ---\n");
    double D=2e-3;
    printf("  Airy disk radius = %.3f mrad\n", airy_disk_radius(lambda,D)*1e3);
    printf("  Rayleigh resolution = %.3f mrad\n", rayleigh_resolution_angle(lambda,D)*1e3);
    for (int i=0; i<=10; i++) {
        double th=i*0.1e-3, I_val=circular_aperture_intensity(D,lambda,th,1.0);
        printf("  theta=%.2f mrad: I=%.4f\n", th*1e3, I_val);
    }
    return 0;
}
