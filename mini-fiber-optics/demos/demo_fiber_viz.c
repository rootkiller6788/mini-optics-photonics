/**
 * @file demo_fiber_viz.c
 * @brief Demonstration: Fiber Parameter Visualization
 *
 * Generates CSV data for visualizing key fiber optics relationships:
 * V-parameter vs modes, dispersion vs wavelength, bend loss vs radius,
 * soliton order vs power. Output can be plotted with gnuplot etc.
 */

#include <stdio.h>
#include <math.h>
#include "fiber_core.h"
#include "fiber_modes.h"
#include "fiber_dispersion.h"
#include "fiber_nonlinear.h"
#include "fiber_attenuation.h"

static void plot_modes_vs_V(void) {
    printf("=== LP Mode Count vs V-Parameter ===\n");
    printf("V,step_index_modes,graded_index_modes\n");
    for (double V = 0.5; V <= 12.0; V += 0.1) {
        double Ms = num_modes_step_index(V);
        double Mg = num_modes_graded_index(V, 2.0);
        printf("%.3f,%.3f,%.3f\n", V, Ms, Mg);
    }
    printf("\n\n");
}

static void plot_dispersion_vs_wavelength(void) {
    printf("=== Chromatic Dispersion vs Wavelength (Fused Silica) ===\n");
    printf("wavelength_um,D_material,D_waveguide,D_total,b2\n");
    for (double lam = 0.8; lam <= 1.8; lam += 0.005) {
        double D_m = material_dispersion_D(lam, &SELLMEIER_SIO2);
        double V = V_parameter(4.1e-6, lam * 1e-6, NA_fiber(1.448, 1.444));
        double delta = relative_index_delta(1.448, 1.444);
        double D_w = waveguide_dispersion_D(V, 4.1e-6, delta, lam);
        double D_t = total_dispersion_D(D_m, D_w);
        double b2 = GVD_from_D(D_t, lam);
        printf("%.4f,%.4f,%.4f,%.4f,%.6e\n", lam, D_m, D_w, D_t, b2);
    }
    printf("\n\n");
}

static void plot_bend_loss(void) {
    printf("=== Macrobend Loss vs Bend Radius (SMF-28, ?=1550nm) ===\n");
    printf("bend_radius_mm,loss_dB_per_turn\n");
    double NA = NA_fiber(1.448, 1.444);
    double V = V_parameter(4.1e-6, 1550e-9, NA);
    double delta = relative_index_delta(1.448, 1.444);
    for (double R = 0.005; R <= 0.05; R += 0.0005) {
        double loss = macrobend_loss_marcuse(V, 4.1e-6, R, 1550e-9, delta, 1.448);
        /* Convert to dB per loop (2?R per turn) */
        double loss_per_turn = loss * 2.0 * FIBER_PI * R;
        printf("%.4f,%.6e\n", R * 1000.0, loss_per_turn);
    }
    printf("\n\n");
}

static void plot_soliton_power(void) {
    printf("=== Fundamental Soliton Peak Power vs Pulse Width ===\n");
    printf("T0_ps,P0_W,N_soliton(L=50km)\n");
    double beta2 = -20e-27;
    double gamma = 1.1e-3;
    for (double T0 = 0.5e-12; T0 <= 10e-12; T0 += 0.1e-12) {
        double P0 = fundamental_soliton_power(beta2, gamma, T0);
        double LD = dispersion_length(T0, beta2);
        double LNL = nonlinear_length(gamma, P0);
        double N_sol = soliton_order(LD, LNL);
        printf("%.3f,%.6f,%.4f\n", T0*1e12, P0, N_sol);
    }
    printf("\n\n");
}

static void plot_attenuation_spectrum(void) {
    printf("=== Fiber Attenuation Spectrum (ITU-T G.652, 0.8?1.8 ?m) ===\n");
    printf("wavelength_um,rayleigh,ir_absorption,oh_absorption,total\n");
    for (double lam = 0.8; lam <= 1.8; lam += 0.002) {
        AttenuationModel model = compute_attenuation(lam, 0.86, 5.0e11);
        printf("%.4f,%.5f,%.5f,%.5f,%.5f\n",
               lam, model.rayleigh, model.infrared_abs,
               model.oh_absorption, model.total);
    }
}

int main(void) {
    printf("=== Fiber Optics Visualization Data Generator ===\n");
    printf("# Each section is a self-contained CSV dataset.\n");
    printf("# Plot with: gnuplot, Python/matplotlib, or Julia/Plots.\n\n");
    plot_modes_vs_V();
    plot_dispersion_vs_wavelength();
    plot_bend_loss();
    plot_soliton_power();
    plot_attenuation_spectrum();
    printf("=== Data generation complete. ===\n");
    return 0;
}
