/**
 * test_laser.c - Comprehensive Tests for mini-laser-physics
 * ==========================================================
 * assert-based tests covering all core API functions.
 * Each test validates one or more knowledge points.
 */

#include "laser_physics.h"
#include "rate_equations.h"
#include "gaussian_beam.h"
#include "optical_cavity.h"
#include "laser_dynamics.h"
#include "beam_propagation.h"
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define TOL 1e-10

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { \
    tests_run++; \
    printf("  TEST %s... ", name); \
} while(0)

#define PASS() do { \
    tests_passed++; \
    printf("PASSED\n"); \
} while(0)

/* ================================================================
 * L2: Einstein Coefficient Tests
 * ================================================================ */
static void test_einstein_coefficients(void)
{
    TEST("einstein_A_to_B");
    double A = 1.0e8;  /* typical dipole transition */
    double freq = 5.0e14;  /* 600 nm */
    double B = einstein_A_to_B(A, freq);
    assert(B > 0.0);
    /* B ~ A*c^3/(8*pi*h*nu^3); in SI, B is large (~1e20) */
    PASS();

    TEST("einstein_B12_from_B21");
    double B21 = 1.0e20;
    double B12 = einstein_B12_from_B21(B21, 2.0, 4.0);
    /* g1*B12 = g2*B21 => B12 = B21*g2/g1 = B21*4/2 = 2*B21 */
    assert(fabs(B12 - 2.0*B21) < TOL);
    PASS();
}

/* ================================================================
 * L2: Population Inversion Tests
 * ================================================================ */
static void test_population_inversion(void)
{
    TEST("population_inversion_check - inverted");
    /* N2/g2 > N1/g1: 100/2 > 100/4 => 50 > 25 => inverted */
    assert(population_inversion_check(100.0, 100.0, 2.0, 4.0) == 1);
    PASS();

    TEST("population_inversion_check - not inverted");
    /* N2/g2 < N1/g1: 100/4 < 100/2 => 25 < 50 => not inverted */
    assert(population_inversion_check(100.0, 100.0, 4.0, 2.0) == 0);
    PASS();

    TEST("population_inversion_check - thermal equilibrium");
    /* Equal populations w/ equal degeneracies: not inverted */
    assert(population_inversion_check(100.0, 100.0, 1.0, 1.0) == 0);
    PASS();

    TEST("population_inversion_density");
    double delta_N = population_inversion_density(100.0, 50.0, 2.0, 1.0);
    /* Delta_N = 100 - 2*50 = 0 */
    assert(fabs(delta_N - 0.0) < TOL);
    PASS();
}

/* ================================================================
 * L4: Gain and Threshold Tests
 * ================================================================ */
static void test_gain_and_threshold(void)
{
    TEST("small_signal_gain_coefficient");
    double g0 = small_signal_gain_coefficient(1.0e22, 3.0e-23);
    assert(fabs(g0 - 0.3) < TOL);  /* m^-1 */
    PASS();

    TEST("gain_cross_section_lorentzian - Nd:YAG like");
    double sigma = gain_cross_section_lorentzian(4300.0, 1.064e-6, 1.82, 1.2e11);
    assert(sigma > 1.0e-24 && sigma < 1.0e-21);  /* ~3e-23 m^2 region */
    PASS();

    TEST("doppler_linewidth - He-Ne like");
    /* Ne atom mass ~ 3.35e-26 kg, 632.8 nm, 400 K */
    double dnu = doppler_linewidth(4.74e14, 400.0, 3.35e-26);
    assert(dnu > 1.0e8 && dnu < 1.0e10);  /* ~1.5 GHz */
    PASS();

    TEST("saturation_intensity - Nd:YAG");
    double I_sat = saturation_intensity(2.82e14, 3.0e-23, 2.3e-4);
    /* I_sat ~ h*nu/(sigma*tau) ~ 2.6e7 W/m^2 = 2.6 kW/cm^2 */
    assert(I_sat > 1.0e6 && I_sat < 1.0e9);
    PASS();

    TEST("saturated_gain - half at I_sat");
    double g_sat = saturated_gain(1.0, 1.0, 1.0);
    assert(fabs(g_sat - 0.5) < TOL);
    PASS();

    TEST("saturated_gain_inhomogeneous");
    double g_sat_inh = saturated_gain_inhomogeneous(1.0, 1.0, 1.0);
    assert(fabs(g_sat_inh - 1.0/sqrt(2.0)) < TOL);
    PASS();

    TEST("threshold_gain - He-Ne cavity");
    double g_th = threshold_gain(0.999, 0.98, 0.3, 0.001);
    assert(g_th > 0.0 && g_th < 0.1);
    PASS();

    TEST("threshold_population_inversion");
    double dn_th = threshold_population_inversion(0.036, 3.0e-23);
    assert(fabs(dn_th - 1.2e21) < 1.0e19);
    PASS();

    TEST("threshold_pump_power");
    double P_th = threshold_pump_power(3.71e14, 1.0e-10, 1.0e22, 0.7, 2.3e-4);
    assert(P_th > 0.0);
    PASS();

    TEST("rigrod_output_power - sanity");
    double P_out = rigrod_output_power(1.0e-6, 2.6e7, 0.5, 0.01, 0.999, 0.9, 0.005);
    assert(P_out >= 0.0);
    PASS();

    TEST("slope_efficiency - Nd:YAG");
    double eta = slope_efficiency(0.9, 2.82e14, 3.71e14, 0.1, 0.02);
    assert(eta > 0.0 && eta < 1.0);
    PASS();
}

/* ================================================================
 * L1/L3: Gaussian Beam Tests
 * ================================================================ */
static void test_gaussian_beam(void)
{
    TEST("gaussian_beam_waist");
    double w0 = gaussian_beam_waist(1.064e-6, 0.1, 1.0);
    assert(w0 > 0.0);
    /* w0 = sqrt(lambda*zR/pi) ~ sqrt(1.064e-6*0.1/pi) ~ 1.84e-4 */
    PASS();

    TEST("rayleigh_range");
    double zR = rayleigh_range(1.0e-4, 1.064e-6, 1.0, 1.0);
    assert(zR > 0.0);
    /* zR = pi*w0^2/lambda ~ pi*1e-8/1.064e-6 ~ 0.0295 m */
    PASS();

    TEST("gaussian_beam_radius at waist");
    double wz0 = gaussian_beam_radius(0.0, 1.0e-4, 0.03);
    assert(fabs(wz0 - 1.0e-4) < TOL);
    PASS();

    TEST("gaussian_beam_radius at zR");
    double wz_zr = gaussian_beam_radius(0.03, 1.0e-4, 0.03);
    assert(fabs(wz_zr - 1.0e-4*sqrt(2.0)) < 1.0e-6);
    PASS();

    TEST("gaussian_beam_gouy_phase");
    double psi = gaussian_beam_gouy_phase(0.03, 0.03);
    /* atan(1) = pi/4 */
    assert(fabs(psi - LASER_PI/4.0) < TOL);
    PASS();

    TEST("gaussian_beam_rc at zR");
    double R = gaussian_beam_rc(0.03, 0.03);
    /* R(zR) = 2*zR */
    assert(fabs(R - 0.06) < TOL);
    PASS();

    TEST("gaussian_beam_divergence");
    double theta = gaussian_beam_divergence(1.064e-6, 1.0e-4, 1.0, 1.0);
    /* theta = lambda/(pi*w0) */
    assert(fabs(theta - 1.064e-6/(LASER_PI*1.0e-4)) < TOL);
    PASS();

    TEST("gaussian_beam_peak_intensity");
    double I_peak = gaussian_beam_peak_intensity(1.0, 1.0e-4);
    /* I_peak = 2*P/(pi*w^2) */
    assert(fabs(I_peak - 2.0/(LASER_PI*1.0e-8)) < TOL);
    PASS();

    TEST("gaussian_beam_power_aperture - 86.5% within w");
    double frac = gaussian_beam_power_aperture(1.0, 1.0);
    assert(fabs(frac - (1.0 - exp(-2.0))) < TOL);
    PASS();

    TEST("hermite_polynomial H0, H1, H2");
    assert(fabs(hermite_polynomial(0, 0.5) - 1.0) < TOL);
    assert(fabs(hermite_polynomial(1, 0.5) - 1.0) < TOL);   /* H1=2x=1 */
    assert(fabs(hermite_polynomial(2, 1.0) - 2.0) < TOL);   /* H2=4x^2-2=2 */
    PASS();

    TEST("laguerre_polynomial L_0^l");
    assert(fabs(laguerre_polynomial(0, 1, 1.0) - 1.0) < TOL);
    PASS();

    TEST("mode_coupling_efficiency - matched");
    double eta = mode_coupling_efficiency(1.0e-4, 1.0e-4, 100.0, 100.0, 1.064e-6);
    assert(fabs(eta - 1.0) < TOL);  /* perfectly matched */
    PASS();

    TEST("mode_coupling_efficiency - size mismatch");
    double eta2 = mode_coupling_efficiency(1.0e-4, 2.0e-4, 100.0, 100.0, 1.064e-6);
    assert(eta2 < 1.0 && eta2 > 0.0);
    PASS();

    TEST("beam_quality_factor_M2 - ideal beam");
    double M2 = beam_quality_factor_M2(1.0e-4, 3.39e-3, 1.064e-6, 1.0);
    assert(fabs(M2 - 1.0) < 0.01);  /* diffraction-limited */
    PASS();
}

/* ================================================================
 * L1/L4: Optical Cavity Tests
 * ================================================================ */
static void test_optical_cavity(void)
{
    TEST("cavity_free_spectral_range - 1m cavity");
    double FSR = cavity_free_spectral_range(1.0, 1.0);
    assert(fabs(FSR - 1.5e8) < 1.0e6);  /* ~150 MHz */
    PASS();

    TEST("cavity_finesse - R=0.99");
    double F = cavity_finesse(0.99);
    assert(F > 300.0 && F < 320.0);  /* ~312 */
    PASS();

    TEST("cavity_finesse_asymmetric");
    double Fa = cavity_finesse_asymmetric(0.999, 0.98);
    assert(Fa > 0.0);
    PASS();

    TEST("cavity_photon_lifetime");
    double tau_c = cavity_photon_lifetime(1.0, 1.0, 0.02);
    assert(tau_c > 0.0);
    PASS();

    TEST("cavity_q_factor");
    double Q = cavity_q_factor(5.0e14, 1.0e-7);
    /* Q = 2*pi*nu*tau_c */
    assert(fabs(Q - 2.0*LASER_PI*5.0e14*1.0e-7) < 1.0e8);
    PASS();

    TEST("cavity_linewidth");
    double dnu_c = cavity_linewidth(1.0e-7);
    /* dnu_c = 1/(2*pi*tau_c) */
    assert(fabs(dnu_c - 1.0/(2.0*LASER_PI*1.0e-7)) < 1.0);
    PASS();

    TEST("cavity_g_parameters - confocal");
    double g1, g2;
    cavity_g_parameters(1.0, 1.0, 1.0, &g1, &g2);
    assert(fabs(g1) < TOL && fabs(g2) < TOL);
    PASS();

    TEST("cavity_stability_check - stable confocal");
    assert(cavity_stability_check(0.5, 0.5) == CAVITY_STABLE);
    PASS();

    TEST("cavity_stability_check - unstable");
    assert(cavity_stability_check(2.0, 2.0) == CAVITY_UNSTABLE);
    PASS();

    TEST("fabry_perot_transmission - resonance");
    double T_fp = fabry_perot_transmission(100.0, 0.0);
    assert(fabs(T_fp - 1.0) < TOL);
    PASS();

    TEST("fabry_perot_transmission - off resonance");
    double T_off = fabry_perot_transmission(100.0, LASER_PI);
    assert(T_off < 0.01);  /* should be very low */
    PASS();

    TEST("cavity_mode_volume");
    double V = cavity_mode_volume(1.0e-4, 0.1);
    assert(V > 0.0);
    PASS();
}

/* ================================================================
 * L1/L2: Laser Dynamics Tests
 * ================================================================ */
static void test_laser_dynamics(void)
{
    TEST("relaxation_oscillation_frequency - Nd:YAG");
    double f_ro = relaxation_oscillation_frequency(2.0, 2.3e-4, 1.0e-8);
    /* f ~ sqrt(1/(2.3e-4*1e-8))/(2*pi) ~ 105 kHz */
    assert(f_ro > 1.0e4 && f_ro < 1.0e6);
    PASS();

    TEST("relaxation_oscillation_damping");
    double gamma = relaxation_oscillation_damping(2.0, 2.3e-4);
    assert(gamma > 0.0);
    PASS();

    TEST("q_switch_final_inversion - above threshold");
    double Nf = q_switch_final_inversion(3.0e22, 1.0e22);
    assert(Nf >= 0.0 && Nf < 3.0e22);
    PASS();

    TEST("q_switch_pulse_width - typical");
    double tau_p = q_switch_pulse_width(1.0e-9, 3.0e22, 5.0e21, 1.0e22);
    assert(tau_p > 0.0);
    PASS();

    TEST("q_switch_peak_power - sanity");
    double P_peak = q_switch_peak_power(2.82e14, 1.0e-6, 3.0e22, 1.0e22, 1.0e-9);
    assert(P_peak > 0.0);
    PASS();

    TEST("q_switch_extraction_efficiency");
    double eta_ext = q_switch_extraction_efficiency(3.0e22, 5.0e21);
    assert(eta_ext > 0.5 && eta_ext < 1.0);
    PASS();

    TEST("mode_lock_rep_rate - 1.5m cavity");
    double f_rep = mode_lock_rep_rate(1.5, 1.0);
    assert(fabs(f_rep - 1.0e8) < 1.0e6);  /* 100 MHz */
    PASS();

    TEST("schawlow_townes_linewidth - He-Ne");
    double dnu_st = schawlow_townes_linewidth(4.74e14, 1.0e6, 1.0e-3, 1.0);
    /* Should be ~ 10^-3 Hz for 1 mW He-Ne */
    assert(dnu_st > 0.0 && dnu_st < 1.0);
    PASS();

    TEST("laser_linewidth_henry - alpha=3");
    double dnu_h = laser_linewidth_henry(1.0e6, 3.0);
    assert(fabs(dnu_h - 1.0e7) < TOL);
    PASS();

    TEST("laser_turn_on_delay");
    double t_delay = laser_turn_on_delay(2.3e-4, 3.0e22, 1.0e22);
    assert(t_delay > 0.0);
    PASS();

    TEST("gain_switched_pulse_width");
    double tau_gs = gain_switched_pulse_width(1.0e-12, 1.0e-9, 2.0);
    assert(tau_gs > 0.0);
    PASS();
}

/* ================================================================
 * L3/L5: ABCD Matrix and Beam Propagation Tests
 * ================================================================ */
static void test_abcd_and_propagation(void)
{
    TEST("abcd_identity");
    ABCDMatrix I = abcd_identity();
    assert(fabs(I.A - 1.0) < TOL && fabs(I.D - 1.0) < TOL);
    assert(fabs(I.B) < TOL && fabs(I.C) < TOL);
    PASS();

    TEST("abcd_free_space");
    ABCDMatrix M_fs = abcd_free_space(1.0, 1.0);
    assert(fabs(M_fs.A - 1.0) < TOL && fabs(M_fs.B - 1.0) < TOL);
    PASS();

    TEST("abcd_thin_lens - converging f=0.5m");
    ABCDMatrix M_lens = abcd_thin_lens(0.5);
    assert(fabs(M_lens.C + 2.0) < TOL);  /* -1/f = -2 */
    PASS();

    TEST("abcd_curved_mirror - concave R=2m");
    ABCDMatrix M_mir = abcd_curved_mirror(2.0);
    assert(fabs(M_mir.C + 1.0) < TOL);  /* -2/R = -1 */
    PASS();

    TEST("abcd_determinant - free space = 1");
    ABCDMatrix M_det = abcd_free_space(0.5, 1.0);
    assert(fabs(abcd_determinant(M_det) - 1.0) < TOL);
    PASS();

    TEST("abcd_multiply - free space * lens");
    ABCDMatrix M1 = abcd_free_space(0.1, 1.0);
    ABCDMatrix M2 = abcd_thin_lens(0.2);
    ABCDMatrix M_prod = abcd_multiply(M2, M1);
    assert(fabs(abcd_determinant(M_prod) - 1.0) < TOL);
    PASS();

    TEST("abcd_multiply_n - 3 elements");
    ABCDMatrix mats[3];
    mats[0] = abcd_free_space(0.1, 1.0);
    mats[1] = abcd_thin_lens(0.5);
    mats[2] = abcd_free_space(0.2, 1.0);
    ABCDMatrix M_chain = abcd_multiply_n(mats, 3);
    assert(fabs(abcd_determinant(M_chain) - 1.0) < TOL);
    PASS();

    TEST("abcd_inverse - round trip");
    ABCDMatrix M_orig = abcd_free_space(0.5, 1.0);
    ABCDMatrix M_inv = abcd_inverse(M_orig);
    ABCDMatrix M_id = abcd_multiply(M_inv, M_orig);
    assert(fabs(M_id.A - 1.0) < TOL && fabs(M_id.D - 1.0) < TOL);
    PASS();

    TEST("abcd_is_lossless");
    assert(abcd_is_lossless(abcd_free_space(1.0, 1.0), 1e-10) == 1);
    PASS();

    TEST("abcd_transform_q - propagation");
    ABCDMatrix M_prop = abcd_free_space(0.1, 1.0);
    double qr, qi;
    abcd_transform_q(M_prop, 0.0, 0.03, &qr, &qi);
    /* q_out = q_in + d: z + i*zR + d */
    assert(fabs(qr - 0.1) < TOL && fabs(qi - 0.03) < TOL);
    PASS();

    TEST("abcd_cavity_eigenmode - stable (g1=0.5,g2=0.5)");
    /* g1=0.5 => R=2L: R1=R2=2.0, L=1.0 => g1=g2=1-1/2=0.5, stable */
    ABCDMatrix M_rt = abcd_cavity_round_trip(1.0, 2.0, 2.0, 1.0);
    double qr_rt, qi_rt;
    int stable = abcd_cavity_eigenmode(M_rt, 1.064e-6, &qr_rt, &qi_rt);
    assert(stable == 1);
    assert(qi_rt > 0.0);
    PASS();

    TEST("fresnel_number");
    double Nf = fresnel_number(1.0e-3, 1.0e-6, 1.0);
    assert(fabs(Nf - 1.0) < TOL);
    PASS();

    TEST("talbot_distance");
    double zT = talbot_distance(10.0e-6, 1.0e-6);
    assert(fabs(zT - 200.0e-6) < 1.0e-8);
    PASS();

    TEST("abcd_thermal_lens");
    ABCDMatrix M_th = abcd_thermal_lens(10.0, 200.0e-6, 14.0, 7.3e-6, 5.0e-3);
    assert(M_th.C != 0.0 || M_th.A == 1.0);
    PASS();
}

/* ================================================================
 * L4: Boundary Conditions and Error Handling
 * ================================================================ */
static void test_boundary_conditions(void)
{
    TEST("threshold_gain - zero reflectivity");
    double g = threshold_gain(0.0, 0.5, 0.3, 0.01);
    assert(g == 0.0);
    PASS();

    TEST("threshold_gain - zero length");
    double g2 = threshold_gain(0.9, 0.9, 0.0, 0.01);
    assert(g2 == 0.0);
    PASS();

    TEST("rayleigh_range - zero waist");
    double zr = rayleigh_range(0.0, 1.0e-6, 1.0, 1.0);
    assert(zr == 0.0);
    PASS();

    TEST("saturated_gain - zero I_sat");
    double g_sat = saturated_gain(1.0, 1.0, 0.0);
    assert(fabs(g_sat - 1.0) < TOL);  /* returns g0 */
    PASS();

    TEST("q_switch_final_inversion - below threshold");
    double Nf = q_switch_final_inversion(0.5e22, 1.0e22);
    assert(Nf == 0.5e22);  /* no pulse, inversion unchanged */
    PASS();

    TEST("population_inversion_check - zero degeneracy");
    assert(population_inversion_check(100, 100, 0, 1) == 0);
    PASS();
}

int main(void)
{
    printf("=== mini-laser-physics Test Suite ===\n\n");

    printf("--- Einstein Coefficients ---\n");
    test_einstein_coefficients();

    printf("\n--- Population Inversion ---\n");
    test_population_inversion();

    printf("\n--- Gain and Threshold ---\n");
    test_gain_and_threshold();

    printf("\n--- Gaussian Beam Optics ---\n");
    test_gaussian_beam();

    printf("\n--- Optical Cavity ---\n");
    test_optical_cavity();

    printf("\n--- Laser Dynamics ---\n");
    test_laser_dynamics();

    printf("\n--- ABCD Matrix and Beam Propagation ---\n");
    test_abcd_and_propagation();

    printf("\n--- Boundary Conditions ---\n");
    test_boundary_conditions();

    printf("\n=== Results: %d/%d tests passed ===\n",
           tests_passed, tests_run);

    return (tests_passed == tests_run) ? 0 : 1;
}
