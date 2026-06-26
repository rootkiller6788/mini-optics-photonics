/**
 * test_wave_optics.c - Assertion-based test suite for mini-wave-optics
 *
 * Tests all core APIs: wave propagation, interference, diffraction,
 * polarization (Jones & Stokes-Mueller), coherence, Fresnel equations,
 * Fourier optics, Gaussian beams, and ABCD matrices.
 *
 * Reference:
 *   Hecht "Optics" 5th ed.
 *   Born & Wolf "Principles of Optics" 7th ed.
 *   Goodman "Introduction to Fourier Optics" 4th ed.
 *   MIT 8.07
 */

#include "wave_optics.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int tests_passed = 0;
static int tests_failed = 0;
static int tests_total = 0;

#define TEST(name) do { \
    tests_total++; \
    printf("  [TEST %3d] %-55s ", tests_total, name); \
} while(0)

#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)
#define FAIL(msg) do { tests_failed++; printf("FAIL: %s\n", msg); } while(0)

#define ASSERT_TRUE(cond, msg) do { \
    if (!(cond)) { FAIL(msg); return; } \
} while(0)

#define ASSERT_EQ_FLOAT(a, b, tol, msg) do { \
    if (fabs((a) - (b)) > (tol)) { \
        printf("FAIL: %s (expected %.6g, got %.6g)\n", msg, (double)(b), (double)(a)); \
        tests_failed++; return; \
    } \
} while(0)

#define ASSERT_NEAR_ZERO(a, tol, msg) ASSERT_EQ_FLOAT(a, 0.0, tol, msg)

/* ============================================================
 * Wave propagation tests
 * ============================================================ */
static void test_wave_value_1d(void) {
    TEST("wave_value_1d - basic");
    WO_WaveParams p;
    wo_wave_params_init(&p, 1.0 + 0.0*I, 2.0, 0.0, 0.0, 4.0, 0.0);
    double complex val = wave_value_1d(&p, 0.0, 0.0);
    ASSERT_TRUE(creal(val) > 0.99 && cimag(val) < 0.01, "cos(0)=1");
    PASS();
}

static void test_wave_intensity(void) {
    TEST("wave_intensity");
    double I_val = wave_intensity(3.0 + 4.0*I);
    ASSERT_EQ_FLOAT(I_val, 25.0, 1e-12, "|3+4i|^2 = 25");
    PASS();
}

static void test_wave_phase(void) {
    TEST("wave_phase - pi/2");
    double phi = wave_phase(0.0 + 1.0*I);
    ASSERT_EQ_FLOAT(phi, M_PI/2.0, 1e-12, "phase of i = pi/2");
    PASS();
}

static void test_spherical_wave(void) {
    TEST("spherical_wave_3d - 1/r decay");
    WO_WaveParams p;
    wo_wave_params_init(&p, 1.0 + 0.0*I, 1.0, 0.0, 0.0, 1.0, 0.0);
    double complex v1 = spherical_wave_3d(1.0, 0.0, &p);
    double complex v2 = spherical_wave_3d(2.0, 0.0, &p);
    double I1 = wave_intensity(v1);
    double I2 = wave_intensity(v2);
    ASSERT_EQ_FLOAT(I1/I2, 4.0, 1e-6, "I ~ 1/r^2 => I1/I2 = (r2/r1)^2 = 4");
    PASS();
}

static void test_wavelength_from_k(void) {
    TEST("wavelength_from_k");
    double lam = wavelength_from_k(M_PI);
    ASSERT_EQ_FLOAT(lam, 2.0, 1e-12, "lambda = 2pi/k = 2");
    PASS();
}

static void test_k_from_wavelength(void) {
    TEST("k_from_wavelength");
    double k = k_from_wavelength(2.0);
    ASSERT_EQ_FLOAT(k, M_PI, 1e-12, "k = 2pi/lambda = pi");
    PASS();
}

static void test_fresnel_number(void) {
    TEST("fresnel_number - N_F = a^2/(lambda z)");
    double NF = fresnel_number(1e-3, 500e-9, 1.0);
    ASSERT_EQ_FLOAT(NF, 2.0, 1e-6, "N_F = (1e-3)^2/(500e-9*1) = 2");
    PASS();
}

/* ============================================================
 * Interference tests
 * ============================================================ */
static void test_two_wave_constructive(void) {
    TEST("two_wave_interference - constructive");
    double I_val = two_wave_interference(1.0, 1.0, 0.0);
    ASSERT_EQ_FLOAT(I_val, 4.0, 1e-12, "I1=I2=1, dp=0 => I=4");
    PASS();
}

static void test_two_wave_destructive(void) {
    TEST("two_wave_interference - destructive");
    double I_val = two_wave_interference(1.0, 1.0, M_PI);
    ASSERT_NEAR_ZERO(I_val, 1e-12, "I1=I2=1, dp=pi => I=0");
    PASS();
}

static void test_young_fringe(void) {
    TEST("young_fringe_intensity - central max");
    double I_val = young_fringe_intensity(1e-3, 500e-9, 0.0, 1.0);
    ASSERT_EQ_FLOAT(I_val, 1.0, 1e-12, "theta=0 => cos^2(0)=1");
    PASS();
}

static void test_fringe_visibility(void) {
    TEST("fringe_visibility - V=1");
    double V = fringe_visibility(4.0, 0.0);
    ASSERT_EQ_FLOAT(V, 1.0, 1e-12, "V = (4-0)/(4+0) = 1");
    PASS();
}

static void test_newton_rings(void) {
    TEST("newton_rings_radius - m=1");
    double r = newton_rings_radius(1, 500e-9, 10.0);
    double expected = sqrt(500e-9 * 10.0);
    ASSERT_EQ_FLOAT(r, expected, 1e-12, "r_1 = sqrt(lambda*R)");
    PASS();
}

static void test_michelson_fringe_count(void) {
    TEST("michelson_fringe_count");
    double N = michelson_fringe_count(500e-9, 500e-9);
    ASSERT_EQ_FLOAT(N, 2.0, 1e-12, "Delta L = lambda => N = 2");
    PASS();
}

/* ============================================================
 * Diffraction tests
 * ============================================================ */
static void test_single_slit_central(void) {
    TEST("single_slit_intensity - central max");
    double I_val = single_slit_intensity(1e-3, 500e-9, 0.0, 1.0);
    ASSERT_EQ_FLOAT(I_val, 1.0, 1e-12, "sin(0)/0 = 1 => I=I0");
    PASS();
}

static void test_single_slit_first_minimum(void) {
    TEST("single_slit_intensity - 1st min");
    double theta1 = asin(500e-9 / 1e-3);
    double I_val = single_slit_intensity(1e-3, 500e-9, theta1, 1.0);
    ASSERT_NEAR_ZERO(I_val, 1e-6, "a sin theta = lambda => beta = pi => I = 0");
    PASS();
}

static void test_airy_disk(void) {
    TEST("airy_disk_radius");
    double theta = airy_disk_radius(500e-9, 1e-3);
    double expected = 1.22 * 500e-9 / 1e-3;
    ASSERT_EQ_FLOAT(theta, expected, 1e-12, "theta1 = 1.22 lambda/D");
    PASS();
}

static void test_grating_resolving_power(void) {
    TEST("grating_resolving_power");
    double R = grating_resolving_power(1, 1000);
    ASSERT_EQ_FLOAT(R, 1000.0, 1e-12, "R = mN = 1000");
    PASS();
}

/* ============================================================
 * Polarization tests
 * ============================================================ */
static void test_malus_law(void) {
    TEST("malus_law - theta=45deg");
    double I_val = malus_law(1.0, M_PI/4.0);
    ASSERT_EQ_FLOAT(I_val, 0.5, 1e-12, "cos^2(45)=0.5");
    PASS();
}

static void test_brewster_angle(void) {
    TEST("brewster_angle");
    double theta_B = brewster_angle(1.0, 1.5);
    ASSERT_EQ_FLOAT(tan(theta_B), 1.5, 1e-6, "tan(theta_B) = n2/n1");
    PASS();
}

static void test_jones_intensity(void) {
    TEST("jones_intensity");
    WO_JonesVector J = jones_vector_create(1.0 + 0.0*I, 2.0 + 0.0*I);
    double I_val = jones_intensity(&J);
    ASSERT_EQ_FLOAT(I_val, 5.0, 1e-12, "|1|^2 + |2|^2 = 5");
    PASS();
}

static void test_jones_to_stokes_linear_h(void) {
    TEST("jones_to_stokes - linear H");
    WO_JonesVector J = jones_vector_create(1.0 + 0.0*I, 0.0 + 0.0*I);
    WO_StokesVector S = jones_to_stokes(&J);
    ASSERT_EQ_FLOAT(S.I_total, 1.0, 1e-12, "S0=1");
    ASSERT_EQ_FLOAT(S.Q, 1.0, 1e-12, "S1=1 (horizontal)");
    ASSERT_EQ_FLOAT(S.U, 0.0, 1e-12, "S2=0");
    ASSERT_EQ_FLOAT(S.V, 0.0, 1e-12, "S3=0");
    PASS();
}

static void test_stokes_dop_fully_polarized(void) {
    TEST("stokes_degree_of_polarization - P=1");
    WO_StokesVector S = {1.0, 0.0, 1.0, 0.0};
    double P = stokes_degree_of_polarization(&S);
    ASSERT_EQ_FLOAT(P, 1.0, 1e-12, "Q^2+U^2+V^2 = 1 = I^2 => P=1");
    PASS();
}

static void test_jones_linear_polarizer(void) {
    TEST("jones_linear_polarizer + apply");
    double m[2][2];
    jones_linear_polarizer(0.0, m);  /* Horizontal polarizer */
    WO_JonesVector Jin = jones_vector_create(1.0 + 0.0*I, 1.0 + 0.0*I);
    WO_JonesVector Jout = jones_apply_matrix(m, &Jin);
    /* Should pass only x-component */
    ASSERT_EQ_FLOAT(creal(Jout.Ex), 1.0, 1e-12, "Ex passes");
    ASSERT_NEAR_ZERO(creal(Jout.Ey), 1e-12, "Ey blocked");
    PASS();
}

static void test_mueller_apply_identity(void) {
    TEST("mueller_apply - identity preserves");
    WO_MuellerMatrix M;
    mueller_identity(&M);
    WO_StokesVector Sin = {1.0, 0.5, 0.3, -0.2};
    WO_StokesVector Sout = mueller_apply(&M, &Sin);
    ASSERT_EQ_FLOAT(Sout.I_total, Sin.I_total, 1e-12, "I preserved");
    ASSERT_EQ_FLOAT(Sout.Q, Sin.Q, 1e-12, "Q preserved");
    PASS();
}

/* ============================================================
 * Coherence tests
 * ============================================================ */
static void test_coherence_length_bandwidth(void) {
    TEST("coherence_length_from_bandwidth");
    double lc = coherence_length_from_bandwidth(500e-9, 1e-9);
    double expected = (500e-9 * 500e-9) / 1e-9;
    ASSERT_EQ_FLOAT(lc, expected, 1e-15, "lc = lambda^2/dlambda");
    PASS();
}

static void test_spatial_coherence(void) {
    TEST("spatial_coherence_width");
    double ls = spatial_coherence_width(500e-9, 1.0, 1e-3);
    double expected = 500e-9 * 1.0 / 1e-3;
    ASSERT_EQ_FLOAT(ls, expected, 1e-15, "ls = lambda R / D");
    PASS();
}

/* ============================================================
 * Fresnel equations tests
 * ============================================================ */
static void test_snell_law(void) {
    TEST("snell_law - n1=1, n2=1.5, theta_i=30deg");
    double theta_i = M_PI / 6.0;
    double theta_t = snell_law(1.0, 1.5, theta_i);
    ASSERT_EQ_FLOAT(sin(theta_t), sin(theta_i)/1.5, 1e-12, "n1 sin i = n2 sin t");
    PASS();
}

static void test_critical_angle(void) {
    TEST("critical_angle");
    double theta_c = critical_angle(1.5, 1.0);
    ASSERT_EQ_FLOAT(theta_c, asin(1.0/1.5), 1e-12, "theta_c = asin(n2/n1)");
    PASS();
}

static void test_fresnel_normal_incidence(void) {
    TEST("fresnel_reflectance - normal");
    double R = fresnel_reflectance(1.0, 1.5, 0.0, 0);
    double expected = 0.04;  /* (1.5-1)^2/(1.5+1)^2 = 0.25/6.25 = 0.04 */
    ASSERT_EQ_FLOAT(R, expected, 1e-6, "R = ((n2-n1)/(n2+n1))^2 = 0.04");
    PASS();
}

/* ============================================================
 * Fourier optics tests
 * ============================================================ */
static void test_fourier_transform_dc(void) {
    TEST("fourier_transform_1d - DC component");
    size_t N = 8;
    double complex f[8], F[8];
    for (size_t i = 0; i < N; i++) f[i] = 1.0 + 0.0*I;
    fourier_transform_1d(f, F, N);
    ASSERT_NEAR_ZERO(cimag(F[0]), 1e-12, "DC: imaginary part = 0");
    ASSERT_EQ_FLOAT(creal(F[0]), (double)N, 1e-12, "DC: sum = N");
    PASS();
}

static void test_mtf_diffraction_limited_center(void) {
    TEST("mtf_diffraction_limited - nu=0");
    double mtf = mtf_diffraction_limited(0.0);
    ASSERT_EQ_FLOAT(mtf, 1.0, 1e-12, "MTF(0) = 1");
    PASS();
}

static void test_mtf_diffraction_limited_cutoff(void) {
    TEST("mtf_diffraction_limited - nu=1");
    double mtf = mtf_diffraction_limited(1.0);
    ASSERT_EQ_FLOAT(mtf, 0.0, 1e-12, "MTF(1) = 0");
    PASS();
}

/* ============================================================
 * Gaussian beam tests
 * ============================================================ */
static void test_gaussian_beam_init(void) {
    TEST("gaussian_beam_init");
    WO_GaussianBeam beam;
    gaussian_beam_init(&beam, 1e-3, 500e-9, 1.0);
    ASSERT_EQ_FLOAT(beam.w0, 1e-3, 1e-15, "w0 stored");
    ASSERT_EQ_FLOAT(beam.z_R, M_PI*1e-6/500e-9, 1e-6, "z_R = pi w0^2/lambda");
    PASS();
}

static void test_gaussian_beam_at_rayleigh(void) {
    TEST("gaussian_beam at z = z_R");
    WO_GaussianBeam beam;
    gaussian_beam_init(&beam, 1e-3, 500e-9, 1.0);
    gaussian_beam_set_position(&beam, beam.z_R);
    ASSERT_EQ_FLOAT(beam.w_z, beam.w0 * sqrt(2.0), 1e-6, "w(z_R) = w0 sqrt(2)");
    ASSERT_EQ_FLOAT(beam.gouy_phase, M_PI/4.0, 1e-6, "eta(z_R) = pi/4");
    PASS();
}

/* ============================================================
 * ABCD matrix tests
 * ============================================================ */
static void test_abcd_free_space(void) {
    TEST("abcd_free_space");
    WO_ABCDMatrix m;
    abcd_free_space(2.0, &m);
    ASSERT_EQ_FLOAT(m.A, 1.0, 1e-15, "A=1");
    ASSERT_EQ_FLOAT(m.B, 2.0, 1e-15, "B=d=2");
    ASSERT_EQ_FLOAT(m.C, 0.0, 1e-15, "C=0");
    ASSERT_EQ_FLOAT(m.D, 1.0, 1e-15, "D=1");
    PASS();
}

static void test_abcd_thin_lens(void) {
    TEST("abcd_thin_lens");
    WO_ABCDMatrix m;
    abcd_thin_lens(100e-3, &m);
    ASSERT_EQ_FLOAT(m.A, 1.0, 1e-15, "A=1");
    ASSERT_EQ_FLOAT(m.B, 0.0, 1e-15, "B=0");
    ASSERT_EQ_FLOAT(m.C, -10.0, 1e-12, "C=-1/f=-10");
    ASSERT_EQ_FLOAT(m.D, 1.0, 1e-15, "D=1");
    PASS();
}

static void test_abcd_mul(void) {
    TEST("abcd_mul - free space + lens");
    WO_ABCDMatrix m_fs, m_lens, m_sys;
    abcd_free_space(50e-3, &m_fs);
    abcd_thin_lens(100e-3, &m_lens);
    abcd_mul(&m_lens, &m_fs, &m_sys);
    /* System: free space d=50mm, then lens f=100mm */
    ASSERT_EQ_FLOAT(m_sys.A, 1.0, 1e-15, "A = 1");
    ASSERT_EQ_FLOAT(m_sys.B, 0.05, 1e-12, "B = d = 0.05");
    ASSERT_EQ_FLOAT(m_sys.C, -10.0, 1e-12, "C = -1/f = -10");
    ASSERT_EQ_FLOAT(m_sys.D, 0.5, 1e-6, "D = 1 - d/f = 0.5");
    PASS();
}

/* ============================================================
 * Main
 * ============================================================ */
int main(void)
{
    printf("========================================\n");
    printf("  mini-wave-optics Test Suite\n");
    printf("  MIT 8.07 / Hecht / Born & Wolf\n");
    printf("========================================\n\n");

    /* Wave propagation */
    test_wave_value_1d();
    test_wave_intensity();
    test_wave_phase();
    test_spherical_wave();
    test_wavelength_from_k();
    test_k_from_wavelength();
    test_fresnel_number();

    /* Interference */
    test_two_wave_constructive();
    test_two_wave_destructive();
    test_young_fringe();
    test_fringe_visibility();
    test_newton_rings();
    test_michelson_fringe_count();

    /* Diffraction */
    test_single_slit_central();
    test_single_slit_first_minimum();
    test_airy_disk();
    test_grating_resolving_power();

    /* Polarization */
    test_malus_law();
    test_brewster_angle();
    test_jones_intensity();
    test_jones_to_stokes_linear_h();
    test_stokes_dop_fully_polarized();
    test_jones_linear_polarizer();
    test_mueller_apply_identity();

    /* Coherence */
    test_coherence_length_bandwidth();
    test_spatial_coherence();

    /* Fresnel */
    test_snell_law();
    test_critical_angle();
    test_fresnel_normal_incidence();

    /* Fourier optics */
    test_fourier_transform_dc();
    test_mtf_diffraction_limited_center();
    test_mtf_diffraction_limited_cutoff();

    /* Gaussian beams */
    test_gaussian_beam_init();
    test_gaussian_beam_at_rayleigh();

    /* ABCD */
    test_abcd_free_space();
    test_abcd_thin_lens();
    test_abcd_mul();

    printf("\n========================================\n");
    printf("  Results: %d/%d passed, %d failed\n",
           tests_passed, tests_total, tests_failed);
    printf("========================================\n");

    return (tests_failed > 0) ? 1 : 0;
}
