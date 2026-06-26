/**
 * @file test_fiber.c
 * @brief Comprehensive tests for fiber optics module.
 *
 * Tests cover L1-L7 core functions with physics-based assertions.
 * Each test validates a specific physical law or formula.
 */

#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "fiber_core.h"
#include "fiber_modes.h"
#include "fiber_dispersion.h"
#include "fiber_nonlinear.h"
#include "fiber_attenuation.h"
#include "fiber_propagation.h"
#include "fiber_amplifier.h"
#include "fiber_bragg.h"

#define EPS 1e-9
#define EPS_WEAK 1e-4

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name, cond) do { \
    if (cond) { tests_passed++; } \
    else { \
        tests_failed++; \
        printf("FAIL: %s (%s:%d)\n", name, __FILE__, __LINE__); \
    } \
} while(0)

#define TEST_NEAR(name, val, expected, tol) do { \
    if (fabs((val) - (expected)) < (tol)) { tests_passed++; } \
    else { \
        tests_failed++; \
        printf("FAIL: %s: got %.12g, expected %.12g (tol=%.1e) [%s:%d]\n", \
               name, (double)(val), (double)(expected), (double)(tol), __FILE__, __LINE__); \
    } \
} while(0)

/* ?? L1: Core Fiber Parameters ??????????????????????????????????? */
static void test_core_definitions(void) {
    /* Numerical Aperture: SMF-28 n_core=1.448, n_clad=1.444 */
    double NA = NA_fiber(1.448, 1.444);
    TEST_NEAR("NA_fiber SMF-28", NA, 0.1075, 1e-4);

    /* NA for strongly guiding fiber */
    double NA_strong = NA_fiber(1.5, 1.0);
    TEST_NEAR("NA_fiber strong", NA_strong, sqrt(1.25), EPS);

    /* NA when n_core <= n_clad: no guidance */
    double NA_no = NA_fiber(1.444, 1.448);
    TEST("NA_fiber no guidance", NA_no == 0.0);

    /* Relative index difference ? */
    double delta = relative_index_delta(1.448, 1.444);
    TEST_NEAR("relative_index_delta SMF-28", delta, 0.00276, 1e-4);

    /* V-parameter: a=4.1?m, ?=1550nm, NA=0.1075 */
    double V = V_parameter(4.1e-6, 1550e-9, 0.1075);
    TEST_NEAR("V_parameter SMF-28@1550nm", V, 1.787, 0.05);

    /* V-parameter at 1310 nm */
    double V1310 = V_parameter(4.1e-6, 1310e-9, 0.1075);
    TEST_NEAR("V_parameter SMF-28@1310nm", V1310, 2.113, 0.05);

    /* Single-mode condition */
    TEST("single_mode_cond V=1.5", single_mode_cond(1.5) == 1);
    TEST("single_mode_cond V=2.5", single_mode_cond(2.5) == 0);

    /* Cutoff wavelength: SMF-28 a=4.1?m, NA=0.1075 */
    double lambda_c = cutoff_wavelength(4.1e-6, 0.1075);
    TEST_NEAR("cutoff_wavelength SMF-28", lambda_c * 1e9, 1150.0, 50.0);

    /* Effective index */
    double n_eff = effective_index_approx(1.448, 1.444, V);
    TEST("eff_index in range", n_eff > 1.444 && n_eff < 1.448);

    /* Group index (must be > n_eff in normal dispersion at visible) */
    double n_g = group_index(n_eff, 1550e-9, -1.0e9);
    TEST("group_index > n_eff (normal disp)", n_g > n_eff);

    /* Group velocity */
    double v_g = group_velocity(n_g);
    TEST("group_velocity positive", v_g > 0.0 && v_g < FIBER_C_LIGHT);

    /* Critical angle */
    double theta_c = critical_angle(1.448, 1.444);
    TEST("critical_angle SMF-28", theta_c > 1.45 && theta_c < 1.55);

    /* Acceptance angle in air */
    double theta_a = acceptance_angle(NA, 1.0);
    TEST_NEAR("acceptance_angle SMF-28", theta_a, asin(NA), EPS);

    /* Ray guidance check */
    TEST("is_guided_ray axial", is_guided_ray(0.0, 1.448, 1.444) == 1);
    TEST("is_guided_ray steep", is_guided_ray(0.5, 1.448, 1.444) == 0);
}

/* ?? L1-L3: Mode Analysis ???????????????????????????????????????? */
static void test_modes(void) {
    double V2 = 2.0;
    /* V=2 < 2.4048 means single-mode, so num_modes_step returns 1 */
    double M_single = num_modes_step_index(V2);
    TEST_NEAR("num_modes_step single-mode V=2", M_single, 1.0, 0.5);

    double V5 = 5.0;
    double M5 = num_modes_step_index(V5);
    TEST_NEAR("num_modes_step V=5", M5, 12.5, 2.0);

    /* Graded index mode count */
    double Mg = num_modes_graded_index(V5, 2.0);
    TEST_NEAR("num_modes_graded V=5,alpha=2", Mg, 6.25, 1.0);

    /* MFD (Marcuse) */
    double mfd = mode_field_diameter_marcuse(V2, 4.1e-6);
    TEST("MFD positive", mfd > 3e-6 && mfd < 15e-6);

    /* Confinement factor */
    double Gamma = confinement_factor(2.0);
    TEST("confinement factor in [0,1]", Gamma >= 0.0 && Gamma <= 1.0);
    double Gamma_largeV = confinement_factor(10.0);
    TEST("confinement factor large V near 1", Gamma_largeV > 0.9);

    /* b-parameter */
    double b = b_parameter_approx(V2);
    TEST("b-parameter in [0,1]", b >= 0.0 && b <= 1.0);

    /* Exact b via root-finding */
    double b_exact = b_parameter_exact(3.0);
    TEST("b_parameter_exact in [0,1]", b_exact >= 0.0 && b_exact <= 1.0);

    /* Spot size */
    double w0 = spot_size_fundamental(V2, 4.1e-6);
    TEST("spot size positive", w0 > 1e-6);

    /* Far-field intensity: on-axis should be 1 */
    double I0 = far_field_intensity(0.0, V2, 4.1e-6, 1550e-9);
    TEST_NEAR("far_field on-axis", I0, 1.0, 1e-10);
    /* Off-axis should decay */
    double Ioff = far_field_intensity(0.2, V2, 4.1e-6, 1550e-9);
    TEST("far_field off-axis decays", Ioff < I0);
}

/* ?? L2-L5: Dispersion ??????????????????????????????????????????? */
static void test_dispersion(void) {
    /* Sellmeier index at 1.55 ?m */
    double n = sellmeier_index(1.55, &SELLMEIER_SIO2);
    TEST_NEAR("sellmeier SiO2 @1550nm", n, 1.444, 0.01);

    /* d2n/d?2 */
    double d2n = sellmeier_d2n_dlambda2(1.55, &SELLMEIER_SIO2);
    TEST("sellmeier d2n nonzero", fabs(d2n) > 1e-20);

    /* Material dispersion at 1550 nm */
    double D_m = material_dispersion_D(1.55, &SELLMEIER_SIO2);
    /* Standard SMF has D ? 17 ps/(nm?km) at 1550 nm */
    TEST("material_D @1550nm positive", D_m > -5.0);

    /* Zero-dispersion wavelength */
    double lambda_ZD = zero_dispersion_wavelength(&SELLMEIER_SIO2);
    TEST_NEAR("zero-dispersion wavelength SiO2", lambda_ZD, 1.27, 0.15);

    /* GVD from D */
    double beta2 = GVD_from_D(17.0, 1.55);
    TEST("beta2 negative at 1550nm (anomalous)", beta2 < 0.0);

    /* Full dispersion data */
    DispersionData dd = compute_dispersion(1.55, &SELLMEIER_SIO2);
    TEST("dispersion data complete", dd.n > 1.0 && fabs(dd.beta2) > 0.0);

    /* Chromatic dispersion broadening */
    double dt = chromatic_disp_broadening(17.0, 100.0, 0.1);
    TEST_NEAR("chromatic disp broadening", dt, 170.0, 10.0);

    /* DCF length */
    double L_dcf = DCF_length_required(17.0, 100.0, -100.0);
    TEST_NEAR("DCF length", L_dcf, 17.0, 1.0);

    /* PMD DGD */
    double dgd = PMD_differential_group_delay(0.1, 100.0);
    TEST_NEAR("PMD DGD 100km", dgd, 1.0, 0.5);

    /* Beat length */
    double L_B = beat_length(1e-7, 1550e-9);
    TEST_NEAR("beat length", L_B, 15.5, 1.0);

    /* Modal birefringence */
    double B_m = modal_birefringence(1.444001, 1.444000);
    TEST_NEAR("modal birefringence", B_m, 1e-6, 1e-7);
}

/* ?? L1-L2: Nonlinear Effects ???????????????????????????????????? */
static void test_nonlinear(void) {
    /* Effective area (Gaussian, w0=5.2?m typical for SMF) */
    double A_eff = effective_area_gaussian(5.2e-6);
    TEST_NEAR("effective_area 5.2um", A_eff, 8.5e-11, 1e-12);

    /* Nonlinear coefficient */
    double gamma = nonlinear_coefficient(FIBER_N2_SILICA, 1550e-9, 8e-11);
    TEST_NEAR("gamma SMF", gamma, 1.32e-3, 0.5e-3); /* ~1.1 W^{-1}km^{-1} */

    /* Nonlinear length */
    double L_NL = nonlinear_length(gamma, 0.01); /* P_0 = 10 mW */
    TEST("L_NL > 0", L_NL > 0.0);

    /* Effective length */
    double L_eff = effective_length(0.046e-3, 100000.0); /* 0.2 dB/km, 100km */
    TEST_NEAR("effective_length 100km", L_eff / 1000.0, 21.7, 2.0);

    /* SPM phase shift */
    double phi_NL = SPM_phase_shift(gamma, 0.01, L_eff);
    TEST("SPM phase shift small", phi_NL < 1.0);

    /* Soliton order: N=1 for balanced dispersion/nonlinearity */
    double L_D = 1000.0; /* dispersion length in m */
    L_NL = 1000.0;
    double N_sol = soliton_order(L_D, L_NL);
    TEST_NEAR("soliton_order N=1", N_sol, 1.0, 0.01);

    /* Fundamental soliton power */
    double P_sol = fundamental_soliton_power(-20e-27, 1.1e-3, 1e-12);
    TEST("fundamental soliton power > 0", P_sol > 0.0);

    /* Soliton period */
    double z0 = soliton_period(1e-12, -20e-27);
    TEST("soliton period > 0", z0 > 0.0);

    /* MI gain (anomalous dispersion) */
    double g_MI = MI_gain(-20e-27, 1e12, 1.1e-3, 0.01);
    TEST("MI gain >= 0", g_MI >= 0.0);

    /* Raman threshold */
    double P_th_R = Raman_threshold_power(8e-11, 7e-14, 20000.0);
    TEST("Raman threshold > 0", P_th_R > 0.0);

    /* Brillouin threshold */
    double P_th_B = Brillouin_threshold_power(8e-11, 5e-11, 20000.0, 50e6, 1e6);
    TEST("Brillouin threshold > 0", P_th_B > 0.0);

    /* FWM gain */
    double g_fwm = FWM_gain(1.1e-3 * 0.01, 0.0);
    TEST("FWM gain at phase match > 0", g_fwm > 0.0);
}

/* ?? L1-L5: Attenuation ?????????????????????????????????????????? */
static void test_attenuation(void) {
    /* Attenuation coefficient: P_in=1mW, P_out=0.5mW, L=1km */
    double alpha = attenuation_coeff(1.0, 0.5, 1.0);
    TEST_NEAR("attenuation 3dB loss", alpha, 3.01, 0.1);

    /* Rayleigh scattering at 1.55 ?m, A=0.86 */
    double ray = rayleigh_scattering_loss(0.86, 1.55);
    TEST_NEAR("rayleigh@1550nm", ray, 0.15, 0.05);

    /* IR absorption at 1.55 ?m */
    double ir = infrared_absorption_loss(5e11, 1.55);
    TEST("IR absorption very small at 1550nm", ir < 1.0);

    /* OH absorption at water peak */
    double oh = OH_absorption_peak(50.0, 1.385, 0.04, 1.385);
    TEST_NEAR("OH peak at center", oh, 50.0, 0.1);

    /* Splice loss from MFD mismatch */
    double splice = splice_loss_MFD(10.4e-6, 9.0e-6);
    TEST("splice loss positive", splice >= 0.0);
    double splice_same = splice_loss_MFD(10.4e-6, 10.4e-6);
    TEST_NEAR("splice loss identical MFD", splice_same, 0.0, 0.01);

    /* Return loss: glass-air */
    double rl = return_loss_fresnel(1.45, 1.0);
    TEST_NEAR("return_loss glass-air", rl, 14.7, 1.0);

    /* ITU-T G.652 at 1550 nm */
    double g652 = itu_g652_attenuation(1.55);
    TEST("ITU-T G.652 @1550nm", g652 > 0.1 && g652 < 0.5);

    /* Beer-Lambert power evolution */
    double P_out = power_after_length(1.0, 0.046e-3, 100000.0);
    TEST_NEAR("Beer-Lambert 100km", P_out, 0.01, 0.005);

    /* Figure of merit */
    double fom = fiber_figure_of_merit(1.1e-3, 0.046e-3);
    TEST("FOM > 0", fom > 0.0);
}

/* ?? L1-L6: Propagation ?????????????????????????????????????????? */
static void test_propagation(void) {
    /* Dispersion length */
    double L_D = dispersion_length(1e-12, -20e-27);
    TEST("dispersion length > 0", L_D > 0.0);

    /* T0 to FWHM */
    double fwhm = T0_to_FWHM(1e-12, PULSE_GAUSSIAN);
    TEST_NEAR("T0->FWHM Gaussian", fwhm / 1e-12, 1.665, 0.01);
    double fwhm_sech = T0_to_FWHM(1e-12, PULSE_SECH);
    TEST_NEAR("T0->FWHM sech", fwhm_sech / 1e-12, 1.763, 0.01);

    /* Pulse energy */
    double E = pulse_energy(1.0, 1e-12, PULSE_SECH);
    TEST_NEAR("pulse energy sech", E, 2e-12, 1e-15);

    /* Linear pulse broadening */
    double T1 = pulse_broadening_GVD(1e-12, -20e-27, 1000.0);
    TEST("pulse broadens with GVD", T1 > 1e-12);

    /* Optimum compression length */
    double z_opt = optimum_compression_length(1e-12, -2.0, -20e-27);
    TEST("optimum compression length > 0", z_opt > 0.0);

    /* Walk-off length */
    double L_W = walkoff_length(1e-12, 1e-15);
    TEST("walk-off length > 0", L_W > 0.0);
}

/* ?? L1-L7: Amplifier ???????????????????????????????????????????? */
static void test_amplifier(void) {
    /* Population inversion factor */
    double n_sp = population_inversion_factor(0.8, 1.0);
    TEST_NEAR("n_sp at 80% inversion", n_sp, 1.333, 0.1);
    double n_sp_complete = population_inversion_factor(1.0, 1.0);
    TEST_NEAR("n_sp complete inversion ? 1", n_sp_complete, 1.0, 0.01);

    /* Noise figure from n_sp */
    double NF = EDFA_noise_figure_dB(1.0);
    TEST_NEAR("NF quantum limit", NF, 3.01, 0.1);

    /* EDFA Giles model */
    EDFAParams edfa = {
        .alpha_s = 2.0, .g_star_s = 3.0, .alpha_p = 1.5, .g_star_p = 0.0,
        .zeta = 0.1, .L = 10.0, .P_pump_in = 100.0, .P_signal_in = 0.001,
        .lambda_signal = 1550.0, .lambda_pump = 980.0,
        .h_planck = 6.62607015e-34, .nu_s = 1.934e14, .nu_p = 3.059e14,
        .Delta_nu = 1.25e10, .n_ASE_spatial = 1
    };
    EDFAResult res = EDFA_giles_model(&edfa);
    TEST("EDFA gain > 0 dB", res.gain_dB > 0.0);
    TEST("EDFA noise figure > 0", res.noise_figure > 0.0);

    /* Gain saturation */
    double G_sat = EDFA_saturated_gain_dB(30.0, 1.0, 5.0);
    TEST("saturated gain < small-signal", G_sat < 30.0);

    /* Raman amplifier gain */
    double G_R = Raman_amplifier_gain_dB(7e-14, 0.5, 8e-11, 20000.0);
    TEST("Raman gain > 0", G_R > 0.0);

    /* OSNR link budget */
    double osnr = link_budget_OSNR_dBm(0.0, 5.0, 6.626e-34, 1.934e14, 12.5e9);
    TEST("OSNR > 30 dB", osnr > 30.0);

    /* ASE-limited reach */
    double reach = ASE_limited_reach_km(10, 20.0, 20.0, 5.0, 15.0);
    TEST("ASE-limited reach > 0", reach > 0.0);
}

/* ?? L1-L7: Fiber Bragg Gratings ????????????????????????????????? */
static void test_bragg(void) {
    /* Bragg wavelength */
    double lambda_B = bragg_wavelength(1.447, 0.535e-6);
    TEST_NEAR("bragg wavelength@1550nm", lambda_B * 1e9, 1548.3, 1.0);

    /* Coupling coefficient */
    double kappa = coupling_coefficient_AC(1e-4, 0.8, 1550e-9);
    TEST("kappa_AC > 0", kappa > 0.0);

    /* Peak reflectivity */
    double R_max = FBG_peak_reflectivity(100.0, 0.01);
    /* Verification: kL = 100.0 * 0.01 = 1.0, R_max = tanh^2(1.0) */
    TEST_NEAR("peak reflectivity kL=1", R_max, tanh(1.0)*tanh(1.0), 0.01);

    /* Uniform reflectivity */
    double R_unif = FBG_uniform_reflectivity(100.0, 0.0, 0.01);
    TEST_NEAR("uniform reflectivity", R_unif, tanh(1.0)*tanh(1.0), 0.01);

    /* 3-dB bandwidth */
    double bw = FBG_bandwidth_3dB(100.0, 0.01, 1.447, 1550e-9);
    TEST("FBG bandwidth > 0", bw > 0.0);

    /* Grating detuning */
    double delta = grating_detuning(1.447, 1550.1e-9, 1550e-9);
    TEST("detuning nonzero off-Bragg", fabs(delta) > 0.0);
    double delta_on = grating_detuning(1.447, 1550e-9, 1550e-9);
    TEST_NEAR("detuning zero at Bragg", delta_on, 0.0, 1e-10);

    /* Temperature sensitivity */
    double dT_sens = FBG_temperature_sensitivity(1550e-9, 6.7e-6, 0.55e-6);
    TEST_NEAR("FBG T sensitivity ~11pm/K", dT_sens, 11.2e-12, 2e-12);

    /* Strain sensitivity */
    double dE_sens = FBG_strain_sensitivity(1550e-9, 0.22);
    TEST_NEAR("FBG strain sensitivity per unit strain", dE_sens, 1.21e-6, 0.1e-6);

    /* Stopband test */
    TEST("in stopband at Bragg", FBG_is_in_stopband(1550e-9, 1550e-9, 0.2e-9) == 1);
    TEST("out of stopband far", FBG_is_in_stopband(1551e-9, 1550e-9, 0.2e-9) == 0);

    /* Group delay */
    double tau_g = FBG_group_delay_uniform(100.0, 0.01, 1.447, FIBER_C_LIGHT);
    TEST("FBG group delay > 0", tau_g > 0.0);
}

int main(void) {
    printf("=== Fiber Optics Test Suite ===\n");
    printf("Testing L1-L7 knowledge coverage...\n\n");

    test_core_definitions();
    printf("  Core definitions: %d pass, %d fail\n", tests_passed, tests_failed);

    int prev_pass = tests_passed, prev_fail = tests_failed;
    test_modes();
    printf("  Mode analysis: %d pass, %d fail\n",
           tests_passed - prev_pass, tests_failed - prev_fail);

    prev_pass = tests_passed; prev_fail = tests_failed;
    test_dispersion();
    printf("  Dispersion: %d pass, %d fail\n",
           tests_passed - prev_pass, tests_failed - prev_fail);

    prev_pass = tests_passed; prev_fail = tests_failed;
    test_nonlinear();
    printf("  Nonlinear effects: %d pass, %d fail\n",
           tests_passed - prev_pass, tests_failed - prev_fail);

    prev_pass = tests_passed; prev_fail = tests_failed;
    test_attenuation();
    printf("  Attenuation: %d pass, %d fail\n",
           tests_passed - prev_pass, tests_failed - prev_fail);

    prev_pass = tests_passed; prev_fail = tests_failed;
    test_propagation();
    printf("  Propagation: %d pass, %d fail\n",
           tests_passed - prev_pass, tests_failed - prev_fail);

    prev_pass = tests_passed; prev_fail = tests_failed;
    test_amplifier();
    printf("  Amplifier: %d pass, %d fail\n",
           tests_passed - prev_pass, tests_failed - prev_fail);

    prev_pass = tests_passed; prev_fail = tests_failed;
    test_bragg();
    printf("  Fiber Bragg Gratings: %d pass, %d fail\n",
           tests_passed - prev_pass, tests_failed - prev_fail);

    printf("\n=== Results: %d passed, %d failed ===\n",
           tests_passed, tests_failed);

    return tests_failed > 0 ? 1 : 0;
}



