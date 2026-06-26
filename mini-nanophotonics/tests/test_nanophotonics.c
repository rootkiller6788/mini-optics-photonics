/* test_nanophotonics.c -- Comprehensive test suite for mini-nanophotonics */
#include "nanophotonics.h"
#include <assert.h>
#include <stdio.h>
#include <math.h>

static int tests_run = 0, tests_passed = 0;
static double eps = 1e-9;

#define TEST(name) do { printf("  %-50s", name); } while(0)
#define PASS() do { tests_run++; tests_passed++; printf("PASS\n"); } while(0)
#define FAIL(msg) do { tests_run++; printf("FAIL: %s\n", msg); } while(0)
#define CHECK(cond, msg) do { if (cond) PASS(); else FAIL(msg); } while(0)

static void test_L1_drude_metal(void) {
    TEST("L1 Drude eps at plasma frequency");
    double omega_p = 1.0e16;
    npx eps = np_drude_eps(omega_p, omega_p, 0.01 * omega_p);
    CHECK(fabs(creal(eps)) < 0.1, "Re(eps) near 0 at plasma freq");

    TEST("L1 Drude eps DC limit");
    eps = np_drude_eps(1e-10, omega_p, 0.01 * omega_p);
    CHECK(creal(eps) < -100.0, "Drude DC large negative");

    TEST("L1 Drude eps at high frequency");
    eps = np_drude_eps(1e18, omega_p, 0.01 * omega_p);
    CHECK(fabs(creal(eps) - 1.0) < 0.01, "High freq eps->1");

    TEST("L1 Lorentz eps at resonance");
    npx eps_L = np_lorentz_eps(1.0e15, 1.0e15, 1e13, 2.0);
    CHECK(cimag(eps_L) > 0.0, "Lorentz positive Im(eps)");

    TEST("L1 Drude eps_full with eps_inf");
    npx eps_f = np_drude_eps_full(1e15, 3.0, 1e16, 1e14);
    CHECK(creal(eps_f) < 3.0, "Drude eps_full Re<eps_inf");
}

static void test_L2_optical_properties(void) {
    TEST("L2 Refractive index (lossless)");
    double n, kappa;
    np_refractive_index(4.0, &n, &kappa);
    CHECK(fabs(n - 2.0) < eps && kappa < eps, "n=sqrt(4)=2");

    TEST("L2 SPP dispersion exists");
    np_spp spp = np_spp_dispersion(3e15, -10.0 + 0.5*I, 2.25);
    CHECK(spp.k_spp > 0.0, "SPP wavevector positive");

    TEST("L2 LSPR sphere condition");
    double eps_req = np_lspr_condition_sphere(2.25);
    CHECK(fabs(eps_req + 4.5) < eps, "Frohlich Re(eps)=-2*eps_d");

    TEST("L2 Brewster angle");
    double theta_B = np_brewster_angle(1.0, 1.5);
    CHECK(theta_B > 0.5 && theta_B < 1.1, "Brewster ~56 deg");

    TEST("L2 Critical angle");
    double theta_c = np_critical_angle(1.5, 1.0);
    CHECK(theta_c > 0.6 && theta_c < 0.8, "Critical ~42 deg");

    TEST("L2 Fresnel R+T conservation");
    double R = np_fresnel_Rs(1.0, 1.5, 0.5);
    double T = np_fresnel_Ts(1.0, 1.5, 0.5);
    CHECK(R + T > 0.99 && R + T < 1.01, "R+T ~ 1");
}

static void test_L3_math_structures(void) {
    TEST("L3 Vector dot product");
    np_vec3 a = {1, 0, 0}, b = {0, 1, 0};
    CHECK(fabs(np_vec3_dot(a, b)) < eps, "Orthogonal dot=0");

    TEST("L3 Vector cross product");
    np_vec3 c = np_vec3_cross(a, b);
    CHECK(fabs(c.z - 1.0) < eps, "x cross y = z");

    TEST("L3 Dyadic identity");
    np_dyadic I_mat = np_dyadic_eye();
    CHECK(fabs(creal(I_mat.xx) - 1.0) < eps, "I.xx = 1");

    TEST("L3 Clausius-Mossotti polarizability");
    npx alpha = np_clausius_mossotti(3e15, -10.0+0.5*I, 2.25, 10e-9);
    CHECK(cabs(alpha) > 0.0, "Polarizability non-zero");

    TEST("L3 Mie size parameter");
    double x = np_mie_size_param(100e-9, 500e-9, 1.33);
    CHECK(x > 1.0 && x < 3.0, "x in Mie regime");
}

static void test_L4_fundamental_laws(void) {
    TEST("L4 Full Mie computation");
    np_mie_result *mie = np_mie_full(500e-9, 100e-9, 1.5, 1.33, 0);
    CHECK(mie != NULL, "Mie computation succeeds");
    if (mie) {
        CHECK(mie->Q_ext > 0.0, "Q_ext positive");
        np_mie_result_free(mie);
    }

    TEST("L4 Fresnel normal incidence");
    double Rs0 = np_fresnel_Rs(1.0, 1.5, 0.0);
    double R_expected = 0.04;
    CHECK(fabs(Rs0 - R_expected) < 0.01, "R=(n1-n2)^2/(n1+n2)^2");

    TEST("L4 Kramers-Kronig");
    double omega_arr[3] = {1e14, 1e15, 1e16};
    double eps1_arr[3] = {12.0, 11.0, 10.0};
    double eps2_out[3];
    int kk_ret = np_kramers_kronig_eps2(omega_arr, eps1_arr, 3, 1e13, eps2_out);
    CHECK(kk_ret == 0, "KK transform runs");
}

static void test_L5_computational(void) {
    TEST("L5 FDTD grid allocation");
    np_fdtd_2d *fdtd = np_fdtd_2d_alloc(50, 50, 1e-9, 1e-9, 0.5, 1.0);
    CHECK(fdtd != NULL, "FDTD grid created");

    TEST("L5 FDTD dielectric setup");
    if (fdtd) {
        np_fdtd_2d_set_eps_block(fdtd, 10, 10, 10, 10, 4.0);
        int idx = 15 * 50 + 15;
        CHECK(fdtd->eps_r[idx] == 4.0, "Block permittivity set");
    }

    TEST("L5 FDTD time stepping");
    if (fdtd) {
        double Ez_max;
        np_fdtd_2d_step(fdtd, 0, &Ez_max);
        CHECK(Ez_max >= 0.0, "FDTD step completes");
    }

    TEST("L5 Courant condition");
    double dt = np_fdtd_courant_2d(1e-9, 1e-9);
    CHECK(dt > 0.0, "dt satisfies Courant");
    CHECK(dt < 1e-17, "dt within bound");

    if (fdtd) np_fdtd_2d_free(fdtd);
}

static void test_L6_canonical_systems(void) {
    TEST("L6 Rayleigh scattering limit");
    double Q_sca = np_rayleigh_Q_sca(0.1, 1.5);
    CHECK(Q_sca < 0.01, "Rayleigh Q_sca << 1");

    TEST("L6 Purcell factor");
    double Fp = np_purcell_factor(600e-9, 2.0, 10000, 1e-18);
    CHECK(Fp > 1.0, "Purcell enhancement > 1");

    TEST("L6 Bragg wavelength");
    double lambda_B = np_bragg_wavelength(2.0, 1.5, 100e-9, 100e-9, 1, 0.0);
    CHECK(lambda_B > 0.0, "Bragg wavelength computed");

    TEST("L6 AR coating design");
    double n_coat, d_coat;
    np_ar_coating_single(1.5, 1.0, 550e-9, &n_coat, &d_coat);
    CHECK(n_coat > 1.0 && d_coat > 100e-9, "AR coating valid");

    TEST("L6 Bragg mirror reflectance");
    double R_max;
    int ret = np_bragg_mirror_design(2.0, 1.5, 500e-9, 10, &R_max);
    CHECK(ret == 0 && R_max > 0.9, "Bragg mirror R > 0.9");
}

int main(void) {
    printf("\n=== mini-nanophotonics Test Suite ===\n\n");

    printf("--- L1: Definitions ---\n");
    test_L1_drude_metal();

    printf("\n--- L2: Core Concepts ---\n");
    test_L2_optical_properties();

    printf("\n--- L3: Mathematical Structures ---\n");
    test_L3_math_structures();

    printf("\n--- L4: Fundamental Laws ---\n");
    test_L4_fundamental_laws();

    printf("\n--- L5: Computational Methods ---\n");
    test_L5_computational();

    printf("\n--- L6: Canonical Systems ---\n");
    test_L6_canonical_systems();

    printf("\n=== Results: %d/%d tests passed ===\n\n",
           tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
