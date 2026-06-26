/**
 * @file example_fabry_perot.c
 * @brief End-to-end example: Fabry-Perot etalon analysis and spectrum.
 *
 * Computes transmission spectrum of a Fabry-Perot etalon,
 * demonstrating finesse, FSR, resolving power, and linewidth.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "optical_instrument.h"
#include "interferometry.h"

int main(void)
{
    printf("=== Fabry-Perot Etalon Spectrum Analysis ===\n");
    printf("Reference: Born & Wolf, Hecht Ch.9\n\n");

    /* Configure FP etalon: 1 cm cavity, air, R=0.95 mirrors */
    OIFabryPerot fp;
    fp.mirror_separation = 0.01;
    fp.refractive_index = 1.0;
    fp.mirror_reflectance = 0.95;
    fp.mirror_transmittance = 0.045;
    fp.mirror_absorption = 0.005;

    double F = oi_fp_coefficient_of_finesse(0.95);
    double F_R = oi_fp_reflection_finesse(0.95);
    double fsr_hz = oi_fp_fsr_hz(&fp);
    double center_lambda = 500e-9;

    printf("Etalon Parameters:\n");
    printf("  Cavity length: %.3f mm\n", fp.mirror_separation * 1000);
    printf("  Mirror reflectance: %.0f%%\n", fp.mirror_reflectance * 100);
    printf("  Coefficient of finesse: %.1f\n", F);
    printf("  Reflection finesse: %.1f\n", F_R);
    printf("  Free spectral range: %.3f GHz\n", fsr_hz / 1e9);
    printf("  FSR in wavelength: %.3f nm\n",
           oi_fp_fsr_wavelength(&fp, center_lambda) * 1e9);

    double R_p = oi_fp_resolving_power(&fp, center_lambda);
    double linewidth = oi_fp_linewidth(&fp, center_lambda);
    printf("  Resolving power: %.0f\n", R_p);
    printf("  Instrumental linewidth: %.3e nm\n", linewidth * 1e9);

    /* Compute transmission peaks */
    printf("\nTransmission Peaks (m=39995 to m=40005):\n");
    double peaks[20];
    int n_peaks = oi_fp_peak_wavelengths(&fp, 39995, 40005, peaks, 20);
    printf("  Order  Wavelength (nm)    Transmission\n");
    printf("  -----  ----------------   ------------\n");
    for (int i = 0; i < n_peaks; i++) {
        double T = oi_fp_transmission(&fp, peaks[i], 0.0);
        printf("  %5d  %.6f          %.6f\n",
               39995 + i, peaks[i] * 1e9, T);
    }

    /* Scan across one FSR */
    double fsr_wl = oi_fp_fsr_wavelength(&fp, center_lambda);
    printf("\nTransmission scan across one FSR (%.3f nm range):\n", fsr_wl * 1e9);
    printf("  Wavelength(nm)   T(lambda)\n");
    printf("  --------------   ---------\n");
    for (int i = 0; i <= 40; i++) {
        double lam = center_lambda - 0.5*fsr_wl + i*fsr_wl/40.0;
        double T = oi_fp_transmission(&fp, lam, 0.0);
        printf("  %.6f      %.6f\n", lam * 1e9, T);
    }

    printf("\n=== Fabry-Perot Analysis Complete ===\n");
    return 0;
}
