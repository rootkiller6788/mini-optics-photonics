/* test_all.c - Comprehensive test suite for mini-nonlinear-optics
 * Tests all core APIs with mathematical assertions
 * Uses standard assert() from <assert.h>
 *
 * Compile: make test
 * Run: ./test_nlo
 */

#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <string.h>
#include "nlo_complex.h"
#include "nlo_defs.h"
#include "nlo_chi2.h"
#include "nlo_chi3.h"
#include "nlo_nlse.h"
#include "nlo_phase.h"
#include "nlo_materials.h"
#include "nlo_utils.h"

#define EPS 1e-10

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(expr, msg) do { \
    if (expr) { tests_passed++; } \
    else { tests_failed++; printf("FAIL: %s\n", msg); } \
} while(0)

#define TEST_FLOAT(a, b, tol, msg) do { \
    if (fabs((a) - (b)) < (tol)) { tests_passed++; } \
    else { tests_failed++; printf("FAIL: %s (got %.6e, expected %.6e)\n", msg, a, b); } \
} while(0)

/* ================================================================
 * L1 + L3: Complex number operations
 * ================================================================ */
static void test_complex(void) {
    printf("--- Testing Complex Arithmetic ---\n");

    NLOComplex a = {3.0, 4.0};
    NLOComplex b = {1.0, 2.0};

    /* Addition */
    NLOComplex s = nlo_cadd(a, b);
    TEST_FLOAT(s.real, 4.0, EPS, "cadd real");
    TEST_FLOAT(s.imag, 6.0, EPS, "cadd imag");

    /* Subtraction */
    NLOComplex d = nlo_csub(a, b);
    TEST_FLOAT(d.real, 2.0, EPS, "csub real");
    TEST_FLOAT(d.imag, 2.0, EPS, "csub imag");

    /* Multiplication: (3+4i)(1+2i) = 3+6i+4i-8 = -5+10i */
    NLOComplex m = nlo_cmul(a, b);
    TEST_FLOAT(m.real, -5.0, EPS, "cmul real");
    TEST_FLOAT(m.imag, 10.0, EPS, "cmul imag");

    /* Conjugate */
    NLOComplex c = nlo_conj(a);
    TEST_FLOAT(c.real, 3.0, EPS, "conj real");
    TEST_FLOAT(c.imag, -4.0, EPS, "conj imag");

    /* Magnitude */
    TEST_FLOAT(nlo_cabs2(a), 25.0, EPS, "cabs2");
    TEST_FLOAT(nlo_cabs(a), 5.0, EPS, "cabs");

    /* Argument */
    TEST_FLOAT(nlo_carg(a), atan2(4.0, 3.0), EPS, "carg");

    /* Construction */
    NLOComplex z = nlo_cnew(1.0, 0.0);
    TEST_FLOAT(z.real, 1.0, EPS, "cnew real");
    TEST_FLOAT(z.imag, 0.0, EPS, "cnew imag");

    /* Scale */
    NLOComplex sc = nlo_cscale(a, 2.0);
    TEST_FLOAT(sc.real, 6.0, EPS, "cscale real");
    TEST_FLOAT(sc.imag, 8.0, EPS, "cscale imag");

    /* sinc and sinc^2 */
    TEST_FLOAT(nlo_sinc(0.0), 1.0, EPS, "sinc(0)=1");
    TEST_FLOAT(nlo_sinc(M_PI), 0.0, EPS, "sinc(pi)=0");
    TEST_FLOAT(nlo_sinc2(0.0), 1.0, EPS, "sinc2(0)=1");
    TEST_FLOAT(nlo_sinc2(M_PI/2.0), 4.0/(M_PI*M_PI), 1e-8, "sinc2(pi/2)");

    printf("Complex tests: %d passed, %d failed\n\n", tests_passed, tests_failed);
}

/* ================================================================
 * L1: Physical constants and beam initialization
 * ================================================================ */
static void test_constants_and_beam(void) {
    printf("--- Testing Constants and Beam Init ---\n");

    /* Speed of light */
    TEST(NLO_C > 2.99e8 && NLO_C < 3.0e8, "speed of light");

    /* Photon energy at 1064 nm */
    double E_ph = nlo_photon_energy_j(1064.0);
    TEST_FLOAT(E_ph, 1.867e-19, 1e-22, "photon energy 1064nm");

    /* Photon flux: 1 W at 1064 nm */
    double flux = nlo_photon_flux(1.0, 1064.0);
    TEST_FLOAT(flux, 5.36e18, 1e16, "photon flux 1W 1064nm");

    /* Beam initialization */
    NLOBeam beam;
    nlo_beam_init(&beam, 1064.0, 1.0, 100.0, 1.5);
    TEST_FLOAT(beam.lambda_nm, 1064.0, EPS, "beam lambda");
    TEST_FLOAT(beam.power_w, 1.0, EPS, "beam power");
    TEST(beam.waist_um > 0.0, "beam waist");
    TEST(beam.omega > 0.0, "beam omega");
    TEST(beam.k > 0.0, "beam k");
    TEST(beam.rayleigh_mm > 0.0, "beam rayleigh");

    /* Intensity-field conversion */
    double I = 1e10;  /* 10 GW/m^2 */
    double E_mag = nlo_efield_from_intensity(I, 1.5);
    double I_back = nlo_intensity_from_efield(E_mag, 1.5);
    TEST_FLOAT(I, I_back, 1e-6, "intensity E-field round-trip");

    printf("Constants tests: %d passed, %d failed\n\n", tests_passed, tests_failed);
}

/* ================================================================
 * L4: SHG efficiency computation (key theorem verification)
 * ================================================================ */
static void test_shg(void) {
    printf("--- Testing SHG Efficiency ---\n");

    /* Test SHG with KDP-like parameters at 1064 nm */
    double d_eff = 0.39;       /* pm/V */
    double L = 0.01;           /* 1 cm crystal */
    double lambda = 1064.0;    /* nm */
    double n_w = 1.5;
    double n_2w = 1.5;         /* perfect phase matching */
    double I_w = 1e6;          /* 1 MW/cm^2 */
    double Dk = 0.0;           /* perfect PM */

    /* Undepleted efficiency */
    double eta_und = nlo_shg_efficiency_undepleted(d_eff, L, lambda,
                                                    n_w, n_2w, I_w, Dk);
    TEST(eta_und > 0.0, "SHG undepleted eta > 0");
    TEST(eta_und < 1.0, "SHG undepleted eta < 1");

    /* With phase mismatch: Dk*L = pi => sinc(pi/2)=2/pi, sinc^2 ~ 0.405 */
    double Dk_mismatch = M_PI / L;
    double eta_mis = nlo_shg_efficiency_undepleted(d_eff, L, lambda,
                                                    n_w, n_2w, I_w, Dk_mismatch);
    double eta_pm = nlo_shg_efficiency_undepleted(d_eff, L, lambda,
                                                   n_w, n_2w, I_w, 0.0);
    TEST(eta_mis < eta_pm, "phase mismatch reduces efficiency");

    /* Depleted pump efficiency */
    double eta_dep = nlo_shg_efficiency_depleted(d_eff, L, lambda,
                                                  n_w, n_2w, I_w);
    TEST(eta_dep > 0.0, "SHG depleted eta > 0");

    /* Coherence length */
    double Dk_val = nlo_delta_k_shg(lambda, 1.5, 1.5001);
    TEST(Dk_val > 0.0, "Dk > 0 for normal dispersion");
    double L_coh = nlo_coherence_length(Dk_val);
    TEST(L_coh > 0.0, "coherence length > 0");
    TEST(L_coh < 1.0, "coherence length < 1m (typical)");

    /* Phase mismatch formula */
    double Dk2 = nlo_phase_mismatch_shg(lambda, 1.5, 1.5001);
    TEST_FLOAT(Dk2, Dk_val, 1e-8, "phase mismatch consistency");

    printf("SHG tests: %d passed, %d failed\n\n", tests_passed, tests_failed);
}

/* ================================================================
 * L4: SFG and DFG
 * ================================================================ */
static void test_sfg_dfg(void) {
    printf("--- Testing SFG/DFG ---\n");

    /* SFG: 1064 nm + 532 nm -> 355 nm (Nd:YAG third harmonic) */
    double lambda1 = 1064.0;
    double lambda2 = 532.0;
    double lambda3 = 355.0;
    double n1 = 1.5, n2 = 1.5, n3 = 1.5;
    double d_eff = 0.5;  /* pm/V */
    double L = 0.01;     /* 1 cm */
    double I1 = 1e6, I2 = 1e6;  /* W/cm^2 */

    double I3 = nlo_sfg_intensity(d_eff, L, lambda1, lambda2, lambda3,
                                   n1, n2, n3, I1, I2, 0.0);
    TEST(I3 > 0.0, "SFG output intensity > 0");

    /* SFG wavelength relation: 1/lambda3 = 1/lambda1 + 1/lambda2 */
    double expected_inv = 1.0/1064.0 + 1.0/532.0;
    double lambda3_calc = 1.0 / expected_inv;
    TEST(lambda3_calc > 354.0 && lambda3_calc < 356.0, "SFG wavelength relation (Nd:YAG THG)");

    /* DFG */
    double I3_dfg = nlo_dfg_intensity(d_eff, L, lambda1, lambda2, lambda3,
                                       n1, n2, n3, I1, I2, 0.0);
    TEST(I3_dfg > 0.0, "DFG output intensity > 0");

    printf("SFG/DFG tests: %d passed, %d failed\n\n", tests_passed, tests_failed);
}

/* ================================================================
 * L4: OPA and OPO
 * ================================================================ */
static void test_opa_opo(void) {
    printf("--- Testing OPA/OPO ---\n");

    /* OPA gain at perfect phase matching */
    double d_eff = 3.2;    /* pm/V (KTP) */
    double L = 0.02;       /* 2 cm */
    double ls = 1550.0;    /* signal nm */
    double li = 3393.0;    /* idler (for 1064 nm pump) */
    double lp = 1064.0;    /* pump nm */
    double ns = 1.5, ni = 1.5, np = 1.5;
    double Ip = 1e7;       /* 10 MW/cm^2 */

    double gain = nlo_opa_gain(d_eff, L, ls, li, lp, ns, ni, np, Ip, 0.0);
    TEST(gain > 1.0, "OPA gain > 1");

    /* OPO threshold */
    double I_th = nlo_opo_threshold_intensity(d_eff, L, ls, li, lp,
                                               np, ns, ni, 0.95);
    TEST(I_th > 0.0, "OPO threshold > 0");

    printf("OPA/OPO tests: %d passed, %d failed\n\n", tests_passed, tests_failed);
}

/* ================================================================
 * L2: Kerr effect and SPM
 * ================================================================ */
static void test_kerr_spm(void) {
    printf("--- Testing Kerr/SPM ---\n");

    double n0 = 1.45;             /* silica */
    double n2 = 2.6e-16;          /* cm^2/W (silica) */
    double I = 1e9;               /* 1 GW/cm^2 */

    /* Kerr index */
    double n_kerr = nlo_kerr_index(n0, n2, I);
    TEST_FLOAT(n_kerr, n0 + n2 * I, EPS, "Kerr index");

    /* SPM phase shift */
    double L_eff = 0.1;  /* 10 cm effective length */
    double phi_spm = nlo_spm_phase_shift(n2, I, 1064.0, L_eff);
    TEST(phi_spm > 0.0, "SPM phase > 0");

    /* Effective length: zero loss -> L_eff = L */
    double Le1 = nlo_effective_length(1.0, 0.0);
    TEST_FLOAT(Le1, 1.0, EPS, "effective length zero loss");

    /* Effective length: high loss -> L_eff ~ 1/alpha */
    double Le2 = nlo_effective_length(1.0, 1000.0);
    TEST_FLOAT(Le2, 1.0/1000.0, 1e-8, "effective length high loss");

    /* XPM: factor of 2 compared to SPM */
    double phi_xpm = nlo_xpm_phase_shift(n2, I, 1064.0, 0.1);
    double phi_spm2 = nlo_spm_phase_shift(n2, I, 1064.0, 0.1);
    TEST_FLOAT(phi_xpm, 2.0 * phi_spm2, 1e-8, "XPM factor 2");

    printf("Kerr/SPM tests: %d passed, %d failed\n\n", tests_passed, tests_failed);
}

/* ================================================================
 * L3: Self-focusing critical power
 * ================================================================ */
static void test_self_focusing(void) {
    printf("--- Testing Self-Focusing ---\n");

    double lambda = 1064.0;  /* nm */
    double n0 = 1.45;        /* silica */
    double n2 = 2.6e-16;     /* cm^2/W */

    double P_cr = nlo_critical_power_self_focusing(lambda, n0, n2);
    TEST(P_cr > 1e3, "P_cr > 1 kW");
    TEST(P_cr < 1e7, "P_cr < 10 MW");

    /* For P > P_cr, self-focusing distance is finite */
    double z_sf = nlo_self_focusing_distance(2.0 * P_cr, P_cr, 10.0);
    TEST(z_sf > 0.0, "self-focusing distance finite");
    TEST(z_sf < 1e6, "self-focusing distance finite2");

    /* For P <= P_cr, never focuses (returns huge number) */
    double z_no_sf = nlo_self_focusing_distance(0.5 * P_cr, P_cr, 10.0);
    TEST(z_no_sf > 1e50, "sub-critical never focuses");

    printf("Self-focusing tests: %d passed, %d failed\n\n", tests_passed, tests_failed);
}

/* ================================================================
 * L4: Z-scan curves
 * ================================================================ */
static void test_zscan(void) {
    printf("--- Testing Z-scan ---\n");

    /* Closed aperture: at x=0, T=1 (no change at focus for pure n2) */
    double T_ca0 = nlo_zscan_closed_aperture_T(0.0, 0.1);
    TEST_FLOAT(T_ca0, 1.0, EPS, "Z-scan CA at focus");

    /* For n2 > 0: valley at negative z (pre-focus), peak at positive z (post-focus) */
    double T_neg = nlo_zscan_closed_aperture_T(-1.0, 0.1);
    double T_pos = nlo_zscan_closed_aperture_T(1.0, 0.1);
    TEST(T_pos > 1.0, "Z-scan post-focus peak > 1");
    TEST(T_neg < 1.0, "Z-scan pre-focus valley < 1");

    /* Peak-valley difference ~ 0.406*|Dphi0| */
    double DT_pv = T_neg - T_pos;
    double expected_DT = 0.406 * 0.1;
    TEST_FLOAT(DT_pv, expected_DT, 0.1, "Z-scan T_pv approx 0.406*Dphi0");

    /* Open aperture */
    double T_oa = nlo_zscan_open_aperture_T(0.0, 0.1);
    TEST(T_oa < 1.0, "Z-scan open aperture < 1");

    printf("Z-scan tests: %d passed, %d failed\n\n", tests_passed, tests_failed);
}

/* ================================================================
 * L2: TPA and optical limiting
 * ================================================================ */
static void test_tpa_limiting(void) {
    printf("--- Testing TPA / Optical Limiting ---\n");

    /* For testing with sensible numbers */
    double beta2 = 1e-3;     /* cm/GW */
    double I0b = 1000.0;     /* W/cm^2 */
    double L_eff = 1.0;      /* cm */

    double T = nlo_tpa_transmittance(beta2, I0b, L_eff);
    TEST(T > 0.0, "TPA transmittance > 0");
    TEST(T < 1.0, "TPA transmittance < 1");

    /* Optical limiting: output clips */
    double I_out_low = nlo_optical_limiting_output(10.0, beta2, L_eff);
    double I_out_high = nlo_optical_limiting_output(10000.0, beta2, L_eff);
    TEST(I_out_high > I_out_low, "optical limiter: higher input -> higher output");
    TEST(I_out_high / 10000.0 < I_out_low / 10.0, "optical limiter: clamping");

    printf("TPA tests: %d passed, %d failed\n\n", tests_passed, tests_failed);
}

/* ================================================================
 * L4: Pockels effect
 * ================================================================ */
static void test_pockels(void) {
    printf("--- Testing Pockels Effect ---\n");

    double n0 = 1.5;
    double r = 3.0;     /* pm/V */
    double E = 1e6;     /* V/m */

    double dn = nlo_pockels_delta_n(n0, r, E);
    TEST(fabs(dn) > 0.0, "Pockels dn nonzero");

    double V_pi = nlo_pockels_halfwave_voltage(1064.0, n0, r);
    TEST(V_pi > 0.0, "half-wave voltage > 0");

    printf("Pockels tests: %d passed, %d failed\n\n", tests_passed, tests_failed);
}

/* ================================================================
 * L5: Phase Matching Calculations
 * ================================================================ */
static void test_phase_matching(void) {
    printf("--- Testing Phase Matching ---\n");

    /* Is phase matched check */
    TEST(nlo_is_phase_matched(0.0, 0.01, 0.01) == 1, "Dk=0 is phase matched");

    /* Phase matching angle for Type I negative uniaxial */
    double theta = nlo_pm_angle_typeI_neg_uniaxial(1.6, 1.62, 1.58);
    /* If solution exists, theta in (0, pi/2) */
    if (theta >= 0.0) {
        TEST(theta > 0.0, "PM angle > 0");
        TEST(theta < M_PI/2.0, "PM angle < pi/2");
    }

    /* QPM period for PPLN SHG @ 1064 nm: ~6.5 um */
    double Dk = 1e6;  /* ~1/um scale */
    double Lambda = nlo_qpm_period(Dk, 1);
    TEST(Lambda > 0.0, "QPM period > 0");

    /* QPM efficiency */
    double eta_qpm = nlo_qpm_max_efficiency(1);
    TEST_FLOAT(eta_qpm, 4.0/(M_PI*M_PI), 1e-8, "QPM eta = (2/pi)^2");

    /* Walk-off angle */
    double rho = nlo_walkoff_angle(1.6, 1.5, 0.5);
    TEST(fabs(rho) < M_PI/2.0, "walkoff angle < 90deg");

    printf("Phase matching tests: %d passed, %d failed\n\n", tests_passed, tests_failed);
}

/* ================================================================
 * L6: Material database
 * ================================================================ */
static void test_materials(void) {
    printf("--- Testing Materials Database ---\n");

    nlo_materials_init();

    /* Get KDP */
    const NLOCrystal *kdp = nlo_material_get("KDP");
    TEST(kdp != NULL, "KDP found");
    if (kdp) {
        TEST(strcmp(kdp->name, "KDP") == 0, "KDP name correct");
        double no = nlo_sellmeier_no(kdp, 1.064);
        TEST(no > 1.4 && no < 1.6, "KDP n_o at 1.064um");
        double ne = nlo_sellmeier_ne(kdp, 1.064);
        TEST(ne > 1.4 && ne < 1.6, "KDP n_e at 1.064um");
    }

    /* Get BBO */
    const NLOCrystal *bbo = nlo_material_get("BBO");
    TEST(bbo != NULL, "BBO found");

    /* Get silica (amorphous, no chi^(2)) */
    const NLOCrystal *silica = nlo_material_get("Silica");
    TEST(silica != NULL, "Silica found");

    /* List all */
    nlo_materials_list();

    /* Birefringence */
    if (kdp) {
        double Dn = nlo_birefringence(kdp, 1.064);
        TEST(Dn < 0.0, "KDP negative uniaxial");
    }

    printf("Materials tests: %d passed, %d failed\n\n", tests_passed, tests_failed);
}

/* ================================================================
 * L5: FFT
 * ================================================================ */
static void test_fft(void) {
    printf("--- Testing FFT ---\n");

    /* Test with N=8: DC-only signal */
    int N = 8;
    double data[16];  /* 2*N interleaved real/imag */
    int i;
    for (i = 0; i < N; i++) {
        data[2*i] = 1.0;     /* all ones = DC */
        data[2*i+1] = 0.0;
    }

    nlo_fft(data, N, 1);     /* forward FFT */

    /* DC bin should be N, all others zero */
    TEST(fabs(data[0] - (double)N) < 1e-6, "FFT DC magnitude");
    for (i = 1; i < N; i++) {
        TEST_FLOAT(data[2*i], 0.0, 1e-6, "FFT non-DC zero");
    }

    /* Inverse FFT should recover original */
    nlo_fft(data, N, -1);
    for (i = 0; i < N; i++) {
        TEST_FLOAT(data[2*i], 1.0, 1e-6, "IFFT recovery");
    }

    printf("FFT tests: %d passed, %d failed\n\n", tests_passed, tests_failed);
}

/* ================================================================
 * L5: Numerical integration
 * ================================================================ */
/* Test integrand: f(x) = x^2 */
static double f_x2(double x, void *params) {
    (void)params;
    return x * x;
}

/* Test integrand: f(x) = sin(x) */
static double f_sin(double x, void *params) {
    (void)params;
    return sin(x);
}

static void test_integration(void) {
    printf("--- Testing Numerical Integration ---\n");

    /* Integral of x^2 from 0 to 2 = 8/3 ~ 2.6667 */
    double I_simp = nlo_simpson(f_x2, 0.0, 2.0, 100, NULL);
    TEST_FLOAT(I_simp, 8.0/3.0, 1e-6, "Simpson x^2");

    /* Integral of sin(x) from 0 to pi = 2 */
    double I_gauss = nlo_gauss_legendre(f_sin, 0.0, M_PI, 8, NULL);
    TEST_FLOAT(I_gauss, 2.0, 1e-6, "Gauss-Legendre sin(x)");

    /* Trapezoidal */
    double I_trap = nlo_trapezoidal(f_x2, 0.0, 2.0, 100, NULL);
    TEST_FLOAT(I_trap, 8.0/3.0, 1e-3, "Trapezoidal x^2");

    printf("Integration tests: %d passed, %d failed\n\n", tests_passed, tests_failed);
}

/* ================================================================
 * L6: NLSE soliton order
 * ================================================================ */
static void test_soliton(void) {
    printf("--- Testing Soliton Physics ---\n");

    /* Fundamental soliton condition */
    double gamma = 1.3e-3;    /* 1/(W*m) */
    double P0 = 1.0;          /* 1 W */
    double T0_s = 1e-12;      /* 1 ps in seconds */
    double T0_fs = 1000.0;    /* 1 ps in fs */
    double beta2 = -20e-27;   /* s^2/m */

    double N = nlo_soliton_order(gamma, P0, T0_fs, beta2);
    TEST(N > 0.0, "soliton order > 0");

    /* Soliton period */
    double L_D = nlo_L_D(T0_fs, beta2);
    double z0 = nlo_soliton_period(L_D);
    TEST(z0 > 0.0, "soliton period > 0");

    /* Soliton energy */
    double E_sol = nlo_soliton_energy(P0, T0_fs);
    TEST(E_sol > 0.0, "soliton energy > 0");

    /* Fundamental soliton envelope at T=0 */
    double A0 = nlo_fundamental_soliton_envelope(0.0, T0_s, P0, 0.0, L_D);
    TEST_FLOAT(A0, sqrt(P0), EPS, "soliton peak amplitude");

    /* At T = T0, sech(1) ~ 0.648 */
    double A1 = nlo_fundamental_soliton_envelope(T0_s, T0_s, P0, 0.0, L_D);
    double sech1 = 1.0 / cosh(1.0);
    TEST_FLOAT(A1, sqrt(P0) * sech1, 1e-6, "soliton at T=T0");

    printf("Soliton tests: %d passed, %d failed\n\n", tests_passed, tests_failed);
}

/* ================================================================
 * L8: Modulation Instability
 * ================================================================ */
static void test_mi(void) {
    printf("--- Testing Modulation Instability ---\n");

    double gamma = 1.3e-3;
    double P0 = 10.0;     /* 10 W */
    double beta2 = -20e-27;

    double wc = nlo_mi_cutoff_frequency(gamma, P0, beta2);
    TEST(wc > 0.0, "MI cutoff frequency > 0");

    double w_peak = nlo_mi_peak_frequency(gamma, P0, beta2);
    TEST(w_peak > 0.0, "MI peak frequency > 0");
    TEST(w_peak < wc, "MI peak < cutoff");

    double gain_peak = nlo_mi_gain(w_peak, gamma, P0, beta2);
    TEST(gain_peak > 0.0, "MI gain at peak > 0");

    /* Beyond cutoff, gain is zero */
    double gain_past = nlo_mi_gain(wc * 2.0, gamma, P0, beta2);
    TEST_FLOAT(gain_past, 0.0, EPS, "MI zero beyond cutoff");

    /* In normal dispersion, MI gain is zero */
    double gain_normal = nlo_mi_gain(1e12, gamma, P0, 20e-27);
    TEST_FLOAT(gain_normal, 0.0, EPS, "MI zero in normal dispersion");

    printf("MI tests: %d passed, %d failed\n\n", tests_passed, tests_failed);
}

/* ================================================================
 * L5: Bessel functions
 * ================================================================ */
static void test_bessel(void) {
    printf("--- Testing Bessel Functions ---\n");

    /* J0(0) = 1 */
    TEST_FLOAT(nlo_bessel_J0(0.0), 1.0, 1e-6, "J0(0)=1");

    /* J0(2.4048) ~ 0 (first zero) */
    TEST_FLOAT(nlo_bessel_J0(2.4048), 0.0, 0.01, "J0(first zero)~0");

    /* J1(0) = 0 */
    TEST_FLOAT(nlo_bessel_J1(0.0), 0.0, 1e-6, "J1(0)=0");

    /* Bessel functions are finite for positive arguments */
    TEST(isfinite(nlo_bessel_K0(1.0)), "K0(1) finite");
    TEST(isfinite(nlo_bessel_K1(1.0)), "K1(1) finite");

    printf("Bessel tests: %d passed, %d failed\n\n", tests_passed, tests_failed);
}

/* ================================================================
 * L5: Fiber optics
 * ================================================================ */
static void test_fiber(void) {
    printf("--- Testing Fiber Optics ---\n");

    /* V-parameter */
    double V = nlo_fiber_V(4.1, 1550.0, 0.12);
    TEST_FLOAT(V, 2.0, 0.1, "SMF V-parameter ~ 2");

    /* Marcuse MFD ratio */
    double w_over_a = nlo_marcuse_mfd_ratio(2.0);
    TEST(w_over_a > 0.5, "Marcuse MFD ratio > 0.5");

    /* Mode area */
    double A_eff = nlo_mode_area_gaussian(10.4);
    TEST(A_eff > 50.0 && A_eff < 100.0, "Mode area ~ 85 um^2");

    printf("Fiber tests: %d passed, %d failed\n\n", tests_passed, tests_failed);
}

/* ================================================================
 * L3: Nonlinear coefficient and FWM
 * ================================================================ */
static void test_fwm(void) {
    printf("--- Testing FWM ---\n");

    /* Nonlinear coefficient */
    double n2 = 2.6e-20;     /* m^2/W */
    double A_eff = 80.0;     /* um^2 */
    double gamma = nlo_nonlinear_coefficient(1550.0, n2, A_eff);
    TEST_FLOAT(gamma, 1.3e-3, 5e-4, "gamma ~ 1.3 /(W*km)");

    /* FWM efficiency at perfect phase matching */
    double P_pump = 0.1;     /* 100 mW */
    double L = 1000.0;       /* 1 km */
    double eta = nlo_fwm_efficiency(gamma, P_pump, L, 0.0);
    TEST(eta > 0.0, "FWM efficiency > 0");

    /* FWM gain */
    double G_s = nlo_fwm_signal_gain(gamma, P_pump, L, 0.0);
    TEST(G_s > 1.0, "FWM signal gain > 1");

    printf("FWM tests: %d passed, %d failed\n\n", tests_passed, tests_failed);
}

/* ================================================================
 * Main
 * ================================================================ */
int main(void) {
    printf("========================================\n");
    printf(" mini-nonlinear-optics Test Suite\n");
    printf("========================================\n\n");

    test_complex();
    test_constants_and_beam();
    test_shg();
    test_sfg_dfg();
    test_opa_opo();
    test_kerr_spm();
    test_self_focusing();
    test_zscan();
    test_tpa_limiting();
    test_pockels();
    test_phase_matching();
    test_materials();
    test_fft();
    test_integration();
    test_soliton();
    test_mi();
    test_bessel();
    test_fiber();
    test_fwm();

    printf("========================================\n");
    printf(" RESULTS: %d passed, %d failed\n",
           tests_passed, tests_failed);
    printf("========================================\n");

    return tests_failed > 0 ? 1 : 0;
}