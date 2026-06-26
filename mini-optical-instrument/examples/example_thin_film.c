/**
 * @file example_thin_film.c
 * @brief End-to-end example: Anti-reflection coating design and analysis.
 *
 * Designs and evaluates single-layer AR coating for glass,
 * Bragg mirror for laser cavity, and computes reflectance spectra.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "optical_instrument.h"
#include "thin_film.h"

int main(void)
{
    printf("=== Thin Film Optics Demo ===\n");
    printf("Reference: Macleod, Hecht Ch.9\n\n");

    /* 1. Fresnel reflection at air-glass interface */
    printf("1. Fresnel Reflection at Air-Glass Interface (n=1.0 -> 1.52):\n");
    double R_normal = oi_fresnel_normal_reflectance(1.0, 1.52);
    printf("  Normal reflectance: %.2f%%\n", R_normal * 100);
    double thetaB = oi_brewster_angle(1.0, 1.52);
    printf("  Brewster angle: %.2f deg\n", thetaB * 180.0 / M_PI);

    OIFresnelCoefficients fc = oi_fresnel_coefficients(1.0, 1.52, thetaB);
    printf("  At Brewster angle:\n");
    printf("    r_s = %.4f, r_p = %.6f (expect r_p ~ 0)\n",
           creal(fc.r_s), creal(fc.r_p));
    printf("    R_s = %.4f, R_p = %.6f\n", fc.r_s_power, fc.r_p_power);

    /* 2. Single-layer AR coating design */
    printf("\n2. Single-Layer AR Coating on Glass (lambda0 = 550 nm):\n");
    double n_film, d_film;
    oi_ar_single_layer_design(1.0, 1.52, 550e-9, &n_film, &d_film);
    printf("  Optimal film index: %.4f (MgF2 has n ~ 1.38)\n", n_film);
    printf("  Quarter-wave thickness: %.1f nm\n", d_film * 1e9);
    printf("  Using actual MgF2 (n=1.38):\n");

    double n_mgf2 = 1.38;
    double d_mgf2 = 550e-9 / (4.0 * n_mgf2);
    printf("  Thickness: %.1f nm\n", d_mgf2 * 1e9);

    /* R vs wavelength for MgF2 AR coating */
    printf("\n  Reflectance vs Wavelength (MgF2 on glass):\n");
    printf("  Wavelength(nm)  Reflectance\n");
    printf("  --------------  ----------\n");
    for (int i = 0; i <= 30; i++) {
        double lam = (400 + i * 10) * 1e-9;
        double R = oi_ar_single_layer_reflectance(1.0, n_mgf2, 1.52,
                                                   d_mgf2, lam, 0.0);
        printf("  %6.0f          %.6f\n", lam * 1e9, R);
    }

    /* 3. Bragg mirror design */
    printf("\n3. Bragg Mirror Design (lambda0 = 633 nm, He-Ne laser):\n");
    OIBraggMirror bm;
    bm.n_high = 2.3;    /* TiO2 */
    bm.n_low = 1.46;    /* SiO2 */
    bm.lambda0 = 633e-9;
    bm.n_pairs = 10;
    bm.n_substrate = 1.52;
    bm.n_incident = 1.0;

    double d_high, d_low;
    oi_bragg_mirror_layer_thickness(bm.lambda0, bm.n_high, bm.n_low,
                                      &d_high, &d_low);
    printf("  High index layer (TiO2, n=%.2f): thickness = %.1f nm\n",
           bm.n_high, d_high * 1e9);
    printf("  Low index layer (SiO2, n=%.2f): thickness = %.1f nm\n",
           bm.n_low, d_low * 1e9);

    double R_peak = oi_bragg_mirror_peak_reflectance(&bm);
    printf("  Peak reflectance (%d pairs): %.6f%%\n",
           bm.n_pairs, R_peak * 100);

    double stopband = oi_bragg_mirror_stopband_width(&bm);
    printf("  Stopband width: %.6f%% of design wavelength\n",
           stopband * 100);

    int N_for_999 = oi_bragg_mirror_required_pairs(
        bm.n_high, bm.n_low, bm.n_substrate, bm.n_incident, 0.999);
    printf("  Pairs needed for R=99.9%%: %d\n", N_for_999);

    printf("\n=== Thin Film Demo Complete ===\n");
    return 0;
}
