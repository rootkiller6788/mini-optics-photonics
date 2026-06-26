/**
 * @file example_smf28.c
 * @brief Example: Single-Mode Fiber (SMF-28) Characterization
 *
 * Demonstrates L1-L5 knowledge: computes all standard SMF-28 parameters
 * at telecom wavelengths, including mode properties, dispersion, and
 * nonlinear characteristics.
 *
 * This is an end-to-end physical characterization of Corning SMF-28 fiber,
 * one of the most widely deployed telecom fibers worldwide.
 *
 * L1: NA, V-parameter, effective index
 * L2: single-mode condition verification
 * L3: b-parameter, transverse wavenumbers
 * L4: Sellmeier equation (Kramers-Kronig causality)
 * L5: full dispersion computation, nonlinear coefficient
 * L6: standard telecom fiber system characterization
 */

#include <stdio.h>
#include <math.h>
#include "fiber_core.h"
#include "fiber_modes.h"
#include "fiber_dispersion.h"
#include "fiber_nonlinear.h"
#include "fiber_attenuation.h"

int main(void) {
    printf("==================================================\n");
    printf("  SMF-28 Fiber Characterization (Corning ITU-T G.652)\n");
    printf("==================================================\n\n");

    /* SMF-28 nominal parameters:
     * Core index: 1.4481, Cladding index: 1.4442
     * Core radius: 4.1 ?m, MFD @1310nm: ~9.2 ?m, MFD @1550nm: ~10.4 ?m
     */
    double n_core = 1.4481, n_clad = 1.4442;
    double core_radius = 4.1e-6; /* m */

    /* L1: NA and ? */
    double NA = NA_fiber(n_core, n_clad);
    double delta = relative_index_delta(n_core, n_clad);
    printf("Numerical Aperture:          NA = %.6f\n", NA);
    printf("Relative Index Difference:    ? = %.6f (%.2f%%)\n",
           delta, delta * 100.0);

    /* Critical angle */
    double theta_c = critical_angle(n_core, n_clad);
    printf("Critical Angle:             ?_c = %.4f rad = %.2f?\n",
           theta_c, theta_c * 180.0 / FIBER_PI);

    /* L1-L2: V-parameter at telecom wavelengths */
    double wavelengths[] = {850e-9, 1310e-9, 1550e-9, 1625e-9};
    const char *bands[] = {"850 nm (1st window)",
                           "1310 nm (O-band, zero-dispersion)",
                           "1550 nm (C-band, minimum loss)",
                           "1625 nm (L-band)"};

    printf("\n--- Wavelength-Dependent Properties ---\n");
    printf("%-35s %8s %8s %8s %8s\n",
           "Wavelength", "V", "n_eff", "MFD(?m)", "D(ps/nm/km)");

    for (int i = 0; i < 4; i++) {
        double lam = wavelengths[i];
        double V = V_parameter(core_radius, lam, NA);
        double n_eff = effective_index_approx(n_core, n_clad, V);
        double mfd = mode_field_diameter_marcuse(V, core_radius);
        double D_m = material_dispersion_D(lam * 1e6, &SELLMEIER_SIO2);

        printf("%-35s %8.3f %8.5f %8.2f %8.1f\n",
               bands[i], V, n_eff, mfd * 1e6, D_m);
    }

    /* L3: Exact b-parameter */
    double V1550 = V_parameter(core_radius, 1550e-9, NA);
    double b_exact = b_parameter_exact(V1550);
    printf("\nExact b-parameter at 1550 nm: b = %.6f\n", b_exact);

    /* L5: Full dispersion data */
    printf("\n--- Chromatic Dispersion (Sellmeier, fused silica) ---\n");
    DispersionData dd = compute_dispersion(1.55, &SELLMEIER_SIO2);
    printf("Refractive index:             n = %.6f\n", dd.n);
    printf("Dispersion parameter:         D = %.2f ps/(nm?km)\n", dd.D);
    printf("Dispersion slope:             S = %.4f ps/(nm^2?km)\n", dd.D_slope);
    printf("GVD:                         ?2 = %.3e s^2/m\n", dd.beta2);
    printf("TOD:                         ?3 = %.3e s^3/m\n", dd.beta3);
    printf("Zero-dispersion wavelength: ?_ZD = %.3f ?m\n",
           dd.zero_disp_wavelength);

    /* L5: Nonlinear properties */
    double w0 = spot_size_fundamental(V1550, core_radius);
    double A_eff = effective_area_gaussian(w0);
    double gamma_val = nonlinear_coefficient(FIBER_N2_SILICA, 1550e-9, A_eff);
    double n2_val = FIBER_N2_SILICA;

    printf("\n--- Nonlinear Properties at 1550 nm ---\n");
    printf("Spot size:                   w_0 = %.2f ?m\n", w0 * 1e6);
    printf("Effective area:             A_eff = %.1f ?m^2\n", A_eff * 1e12);
    printf("Nonlinear index:              n_2 = %.1e m^2/W\n", n2_val);
    printf("Nonlinear coefficient:          ? = %.4f W^{-1}?km^{-1}\n",
           gamma_val * 1e-3);

    /* Attenuation */
    printf("\n--- Attenuation Characteristics ---\n");
    for (int i = 0; i < 4; i++) {
        double lam_um = wavelengths[i] * 1e6;
        double att = itu_g652_attenuation(lam_um);
        printf("  ? = %.0f nm: ? = %.3f dB/km (ITU-T G.652)\n",
               lam_um * 1000.0, att);
    }

    printf("\n==================================================\n");
    printf("  SMF-28 characterization complete.\n");
    printf("==================================================\n");
    return 0;
}
