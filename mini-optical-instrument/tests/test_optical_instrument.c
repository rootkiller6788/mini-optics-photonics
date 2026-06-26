/**
 * @file test_optical_instrument.c
 * @brief Comprehensive tests for optical instrument library.
 * Tests L1-L6 core functions with mathematical assertions.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <float.h>

#include "optical_instrument.h"
#include "polarization.h"
#include "interferometry.h"
#include "spectroscopy.h"
#include "thin_film.h"
#include "ray_tracing.h"

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { tests_run++; printf("  TEST %s... ", name); } while(0)
#define PASS() do { tests_passed++; printf("PASSED\n"); } while(0)
#define FAIL(msg) do { printf("FAILED: %s\n", msg); } while(0)
#define CHECK(cond, msg) do { if (!(cond)) { FAIL(msg); return; } } while(0)
#define CHECK_CLOSE(a, b, tol, msg) do { if (fabs((a)-(b)) > (tol)) { printf("FAILED: %s (%.6g vs %.6g)\n", msg, a, b); return; } } while(0)

/* ---- L1/L4: Optical Path & Contrast ---- */
static void test_opl(void) {
    TEST("opl_single");
    CHECK_CLOSE(oi_opl_single(1.5, 2.0), 3.0, 1e-10, "OPL=1.5*2.0=3.0");
    CHECK(oi_opl_single(0.5, 1.0) < 0, "invalid n");
    CHECK(oi_opl_single(1.5, -1.0) < 0, "invalid d");
    PASS();
}

static void test_opl_multi(void) {
    TEST("opl_multi");
    double n[] = {1.0, 1.5, 1.33};
    double d[] = {1.0, 2.0, 3.0};
    CHECK_CLOSE(oi_opl_multi(n, d, 3), 1.0+3.0+3.99, 1e-10, "sum n*d");
    CHECK(oi_opl_multi(NULL, d, 3) < 0, "null n");
    PASS();
}

static void test_visibility(void) {
    TEST("visibility");
    CHECK_CLOSE(oi_visibility(10.0, 0.0), 1.0, 1e-10, "V=1 for Imin=0");
    CHECK_CLOSE(oi_visibility(5.0, 5.0), 0.0, 1e-10, "V=0 for equal");
    CHECK(oi_visibility(-1.0, 0.0) < 0, "invalid max");
    PASS();
}

static void test_visibility_beams(void) {
    TEST("visibility_beams");
    CHECK_CLOSE(oi_visibility_from_beams(1.0, 1.0), 1.0, 1e-10, "equal beams V=1");
    CHECK_CLOSE(oi_visibility_from_beams(4.0, 1.0), 0.8, 1e-10, "4:1 ratio");
    PASS();
}

static void test_system_params(void) {
    TEST("system_params");
    CHECK_CLOSE(oi_f_number(0.1, 0.05), 2.0, 1e-10, "f/2");
    CHECK_CLOSE(oi_numerical_aperture(1.0, 0.5), sin(0.5), 1e-10, "NA=sin(0.5)");
    CHECK_CLOSE(oi_na_from_fnumber(2.0), 0.25, 1e-10, "NA from f/2");
    CHECK_CLOSE(oi_rayleigh_resolution(550e-9, 0.005), 1.22*550e-9/0.005, 1e-12, "eye");
    PASS();
}

static void test_etendue(void) {
    TEST("etendue");
    double G = oi_etendue(1.0, 1e-4, 0.1);
    CHECK_CLOSE(G, 1e-5, 1e-10, "G=n^2*A*Omega");
    double Omega = oi_solid_angle_circular(0.1);
    CHECK_CLOSE(Omega, 2.0*M_PI*(1.0-cos(0.1)), 1e-10, "solid angle");
    PASS();
}

/* ---- L3/L4: Polarization ---- */
static void test_jones_vectors(void) {
    TEST("jones_vectors");
    OIJonesVector jh = oi_jones_linear(0.0);
    CHECK_CLOSE(creal(jh.ex), 1.0, 1e-10, "H ex");
    CHECK_CLOSE(creal(jh.ey), 0.0, 1e-10, "H ey");

    OIJonesVector jrcp = oi_jones_rcp();
    CHECK_CLOSE(oi_jones_intensity(jrcp), 1.0, 1e-10, "RCP intensity=1");

    OIJonesVector jlcp = oi_jones_lcp();
    CHECK_CLOSE(oi_jones_intensity(jlcp), 1.0, 1e-10, "LCP intensity=1");

    double dp = oi_jones_phase_difference(jrcp);
    CHECK_CLOSE(sin(dp), 1.0, 1e-10, "RCP phase diff sin=1");
    PASS();
}

static void test_malus_law(void) {
    TEST("malus_law");
    CHECK_CLOSE(oi_malus_law(1.0, 0.0), 1.0, 1e-10, "theta=0");
    CHECK_CLOSE(oi_malus_law(1.0, M_PI/2.0), 0.0, 1e-10, "theta=pi/2");
    CHECK_CLOSE(oi_malus_law(1.0, M_PI/4.0), 0.5, 1e-10, "theta=pi/4");
    CHECK(oi_malus_law(-1.0, 0.0) < 0, "invalid I0");
    PASS();
}

static void test_three_polarizers(void) {
    TEST("three_polarizers");
    double I3 = oi_malus_three_polarizers(1.0, 0.0, M_PI/4.0, M_PI/2.0);
    CHECK_CLOSE(I3, 0.25, 1e-10, "paradox I=I0/4");
    CHECK_CLOSE(oi_malus_two_polarizers(1.0, 0.0, M_PI/2.0), 0.0, 1e-10, "crossed");
    PASS();
}

static void test_stokes(void) {
    TEST("stokes");
    OIJonesVector jh = oi_jones_linear(0.0);
    OIStokesVector sh = oi_stokes_from_jones(jh);
    CHECK_CLOSE(sh.s0, 1.0, 1e-10, "H s0=1");
    CHECK_CLOSE(sh.s1, 1.0, 1e-10, "H s1=1");
    CHECK_CLOSE(sh.s2, 0.0, 1e-10, "H s2=0");
    CHECK_CLOSE(sh.s3, 0.0, 1e-10, "H s3=0");

    double dop = oi_degree_of_polarization(sh);
    CHECK_CLOSE(dop, 1.0, 1e-10, "H DOP=1");

    OIStokesVector su = oi_stokes_unpolarized(1.0);
    CHECK_CLOSE(oi_degree_of_polarization(su), 0.0, 1e-10, "unpol DOP=0");
    PASS();
}

static void test_mueller_polarizer(void) {
    TEST("mueller_polarizer");
    OIMuellerMatrix mp = oi_mueller_polarizer(0.0);
    OIStokesVector su = oi_stokes_unpolarized(1.0);
    OIStokesVector so = oi_mueller_apply(mp, su);
    CHECK_CLOSE(so.s0, 0.5, 1e-10, "unpol->pol I=0.5");
    CHECK_CLOSE(so.s1, 0.5, 1e-10, "fully H polarized");
    CHECK_CLOSE(oi_degree_of_polarization(so), 1.0, 1e-10, "DOP=1 after pol");
    PASS();
}

/* ---- L4/L6: Interferometry ---- */
static void test_fabry_perot(void) {
    TEST("fabry_perot");
    OIFabryPerot fp = {0.01, 1.0, 0.9, 0.09, 0.01};
    double F = oi_fp_coefficient_of_finesse(0.9);
    CHECK_CLOSE(F, 360.0, 1e-6, "F=4R/(1-R)^2");

    double T_peak = oi_fp_transmission(&fp, 500e-9, 0.0);
    CHECK(T_peak >= 0.0 && T_peak <= 1.0, "T in [0,1]");

    double fsr_hz = oi_fp_fsr_hz(&fp);
    CHECK(fsr_hz > 0.0, "FSR positive");
    CHECK_CLOSE(fsr_hz, 2.99792458e8/0.02, 1e6, "FSR=c/(2nd)");

    double finesse = oi_fp_reflection_finesse(0.9);
    CHECK_CLOSE(finesse, M_PI*sqrt(0.9)/(1.0-0.9), 1e-6, "finesse");
    PASS();
}

static void test_michelson(void) {
    TEST("michelson");
    OIMichelson mi = {0.0, 5e-7, 0.5, 0.5, 500e-9};
    double opd = oi_michelson_opd(&mi);
    CHECK_CLOSE(opd, 1e-6, 1e-12, "OPD=2*(L2-L1)");

    double Imi = oi_michelson_intensity(&mi, 1.0, 1.0);
    CHECK(Imi >= 0.0 && Imi <= 2.0, "intensity range");
    PASS();
}

/* ---- L4/L6: Spectroscopy ---- */
static void test_grating(void) {
    TEST("grating");
    double d = 1e-6; /* 1000 lines/mm */
    double lambda = 500e-9;
    double beta = oi_grating_equation(lambda, d, 1, 0.0);
    double expected_beta = asin(lambda/d);
    CHECK_CLOSE(beta, expected_beta, 1e-10, "grating eq");

    double disp = oi_grating_angular_dispersion(d, 1, beta);
    CHECK(disp > 0.0, "angular dispersion positive");

    OIGrating g = {GRATING_BLAZED, 1e6, 1e-6, 0.3, 500e-9, 0.05, 1};
    double R = oi_grating_resolving_power(&g);
    CHECK_CLOSE(R, 50000.0, 100.0, "R=m*N");
    PASS();
}

static void test_wavenumber(void) {
    TEST("wavenumber");
    double lambda = 500e-9;
    double nu = oi_wavelength_to_wavenumber(lambda);
    CHECK_CLOSE(nu, 20000.0, 1e-5, "500nm = 20000 cm^-1");
    double e_ev = oi_photon_energy_ev_from_nm(500.0);
    CHECK_CLOSE(e_ev, 2.48, 0.01, "500nm = 2.48 eV");
    PASS();
}

/* ---- L4/L6: Thin Film ---- */
static void test_fresnel(void) {
    TEST("fresnel_normal");
    double R = oi_fresnel_normal_reflectance(1.0, 1.5);
    CHECK_CLOSE(R, 0.04, 1e-10, "glass R=4%");
    double T = oi_fresnel_normal_transmittance(1.0, 1.5);
    CHECK_CLOSE(R + T, 1.0, 1e-10, "R+T=1");
    PASS();
}

static void test_brewster(void) {
    TEST("brewster");
    double thetaB = oi_brewster_angle(1.0, 1.5);
    CHECK_CLOSE(thetaB, atan(1.5), 1e-10, "Brewster angle");
    PASS();
}

static void test_ar_coating(void) {
    TEST("ar_coating");
    double n_film, d_film;
    oi_ar_single_layer_design(1.0, 1.5, 550e-9, &n_film, &d_film);
    CHECK_CLOSE(n_film, sqrt(1.5), 1e-6, "optimal n");
    CHECK_CLOSE(d_film, 550e-9/(4.0*sqrt(1.5)), 1e-12, "QWOT");
    PASS();
}

/* ---- L6: ABCD Matrix ---- */
static void test_abcd_basic(void) {
    TEST("abcd_basic");
    OIABCDMatrix Id = oi_abcd_identity();
    CHECK_CLOSE(Id.a, 1.0, 1e-10, "A=1");
    CHECK_CLOSE(Id.d, 1.0, 1e-10, "D=1");

    OIABCDMatrix L = oi_abcd_thin_lens(0.1);
    CHECK_CLOSE(L.c, -10.0, 1e-10, "lens C=-1/f");

    OIABCDMatrix M = oi_abcd_compose(L, Id);
    CHECK_CLOSE(M.c, -10.0, 1e-10, "compose");

    double y = 0.01, theta = 0.0;
    oi_abcd_apply(L, &y, &theta);
    CHECK_CLOSE(y, 0.01, 1e-10, "y unchanged by thin lens");
    PASS();
}

/* ---- L6: Gaussian Beams ---- */
static void test_gaussian_beam(void) {
    TEST("gaussian_beam");
    double w0 = 1e-3, lambda = 633e-9;
    double zr = oi_gaussian_beam_rayleigh_range(w0, lambda, 1.0);
    CHECK_CLOSE(zr, M_PI*1e-6/633e-9, 1e-3, "zR=pi*w0^2/lambda");

    double wz = oi_gaussian_beam_radius(w0, zr, lambda, 1.0);
    CHECK_CLOSE(wz, w0*sqrt(2.0), 1e-6, "w(zR)=w0*sqrt(2)");

    double div = oi_gaussian_beam_divergence(w0, lambda, 1.0);
    CHECK_CLOSE(div, lambda/(M_PI*w0), 1e-10, "divergence");
    PASS();
}

/* ---- L6: Lens System ---- */
static void test_lens_system(void) {
    TEST("lens_system");
    double s_img = oi_thin_lens_equation(0.2, 0.1);
    CHECK_CLOSE(s_img, 0.2, 1e-10, "1/0.2+1/0.2=1/0.1");

    double P = oi_lens_power(0.1);
    CHECK_CLOSE(P, 10.0, 1e-10, "P=10 diopters");

    double f_eff = oi_two_lens_effective_focal(0.1, 0.1, 0.05);
    CHECK(f_eff > 0.0, "two-lens EFL positive");
    PASS();
}

int main(void)
{
    printf("=== mini-optical-instrument Test Suite ===\n\n");

    test_opl();
    test_opl_multi();
    test_visibility();
    test_visibility_beams();
    test_system_params();
    test_etendue();
    test_jones_vectors();
    test_malus_law();
    test_three_polarizers();
    test_stokes();
    test_mueller_polarizer();
    test_fabry_perot();
    test_michelson();
    test_grating();
    test_wavenumber();
    test_fresnel();
    test_brewster();
    test_ar_coating();
    test_abcd_basic();
    test_gaussian_beam();
    test_lens_system();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);

    if (tests_passed == tests_run) {
        printf("ALL TESTS PASSED\n");
        return 0;
    } else {
        printf("SOME TESTS FAILED\n");
        return 1;
    }
}
