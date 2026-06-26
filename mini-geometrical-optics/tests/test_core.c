#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "geometrical_optics.h"

#define EPS 1e-9
static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { tests_run++; printf("  TEST %s... ", #name); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)
#define CHECK(cond) do { if (!(cond)) { printf("FAIL at %d: %s\n", __LINE__, #cond); return; } } while(0)
#define CHECK_CLOSE(a,b) do { if (fabs((a)-(b))>EPS) { printf("FAIL: %.10f != %.10f\n", (a), (b)); return; } } while(0)

void test_snell(void) {
    TEST(basic); double th = go_snell_refraction(1.0, 0.5235987756, 1.5); CHECK_CLOSE(th, 0.3398369095); PASS();
    TEST(TIR); th = go_snell_refraction(1.5, 0.9, 1.0); CHECK(th < 0.0); PASS();
    TEST(critical); th = go_critical_angle(1.5, 1.0); CHECK(th > 0.7); PASS();
    TEST(brewster); th = go_brewster_angle(1.0, 1.5); CHECK(fabs(go_fresnel_r_p(1.0,1.5,th))<1e-9); PASS();
}

void test_fresnel(void) {
    TEST(normal_s); CHECK_CLOSE(go_fresnel_r_s(1.0,1.5,0.0), -0.2); PASS();
    TEST(normal_p); CHECK_CLOSE(go_fresnel_r_p(1.0,1.5,0.0), -0.2); PASS();
    TEST(TIR_F); FresnelCoeff fc=go_fresnel_full(1.5,1.0,0.9,POLARIZATION_S); CHECK_CLOSE(fc.R,1.0); PASS();
    TEST(normal_R); CHECK_CLOSE(go_normal_reflectance(1.0,1.5),0.04); PASS();
}

void test_lens(void) {
    TEST(lens_maker); CHECK_CLOSE(go_lens_maker_thin(1.5,100.0,-100.0),100.0); PASS();
    TEST(thin_lens); CHECK_CLOSE(go_thin_lens_image_distance(200.0,100.0),200.0); PASS();
    TEST(mag); CHECK_CLOSE(go_lateral_magnification(200.0,200.0),-1.0); PASS();
    TEST(mirror); CHECK_CLOSE(go_spherical_mirror_focal(200.0),-100.0); PASS();
    TEST(two_lens); CHECK_CLOSE(go_two_lens_equivalent_focal(100.0,100.0,0.0),50.0); PASS();
}

void test_abcd(void) {
    TEST(identity); ABCDMatrix I=go_abcd_identity(); CHECK_CLOSE(I.A,1.0); CHECK_CLOSE(I.D,1.0); PASS();
    TEST(translation); ABCDMatrix T=go_abcd_translation(100.0,1.0); CHECK_CLOSE(T.B,100.0); PASS();
    TEST(lens); ABCDMatrix L=go_abcd_thin_lens(50.0); CHECK_CLOSE(go_abcd_effective_focal(L),50.0); PASS();
}

void test_aperture(void) {
    TEST(f_number); CHECK_CLOSE(go_f_number(50.0,25.0),2.0); PASS();
    TEST(NA); CHECK_CLOSE(go_numerical_aperture(1.0,0.3),sin(0.3)); PASS();
    TEST(rayleigh); CHECK(go_rayleigh_criterion_angle(0.00055,50.0)>0.0); PASS();
    TEST(airy); CHECK_CLOSE(go_airy_disk_radius(0.00055,8.0),1.22*0.00055*8.0); PASS();
    TEST(hyperfocal); CHECK(go_hyperfocal_distance(50.0,8.0,0.029)>0.0); PASS();
}

void test_aberrations(void) {
    TEST(spherical); CHECK_CLOSE(go_spherical_aberration_longitudinal(0.001,1.0,100.0),0.1); PASS();
    TEST(coma); CHECK(go_coma_tangential(0.001,0.1,1.0)>0.0); PASS();
    TEST(zernike1); CHECK_CLOSE(go_zernike(1,0.5,0.0),1.0); PASS();
    TEST(zernike4); CHECK_CLOSE(go_zernike(4,1.0,0.0),sqrt(3.0)); PASS();
    TEST(chromatic); CHECK_CLOSE(go_chromatic_longitudinal(100.0,60.0),100.0/60.0); PASS();
}

void test_telescope(void) {
    TEST(keplerian); CHECK_CLOSE(go_telescope_keplerian_magnification(1000.0,25.0),-40.0); PASS();
    TEST(galilean); CHECK_CLOSE(go_telescope_galilean_magnification(200.0,-50.0),4.0); PASS();
    TEST(microscope); CHECK_CLOSE(go_microscope_total_magnification(4.0,25.0,160.0),-400.0); PASS();
}

int main(void) {
    printf("mini-geometrical-optics Test Suite\n");
    test_snell();
    test_fresnel();
    test_lens();
    test_abcd();
    test_aperture();
    test_aberrations();
    test_telescope();
    printf("Results: %d/%d tests passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
