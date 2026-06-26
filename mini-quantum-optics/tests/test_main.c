/* test_main.c - Test suite for mini-quantum-optics */
/* Tests core API functions with mathematical assertions */
#include "quantum_optics.h"
#include <assert.h>
#include <math.h>

static int passed = 0, failed = 0;

#define TEST(n) do { printf("  TEST: %s ... ", n); } while(0)
#define PASS() do { printf("PASS\n"); passed++; } while(0)
#define FAIL(m) do { printf("FAIL: %s\n", m); failed++; return; } while(0)
#define CHECK(cond, m) do { if (!(cond)) FAIL(m); } while(0)
#define NEAR(a,b,t,m) do { if (fabs((a)-(b))>(t)) { printf("FAIL: %s (%.6f vs %.6f)\n",m,a,b); failed++; return; } } while(0)

static void test_vacuum(void) {
    TEST("Vacuum state");
    QOState *v = qo_vacuum(32);
    CHECK(v, "alloc"); NEAR(qo_norm(v), 1.0, 1e-12, "norm");
    NEAR(cabs(v->coeffs[0]), 1.0, 1e-12, "c0");
    for (int n=1; n<32; n++) NEAR(cabs(v->coeffs[n]), 0.0, 1e-15, "cn");
    qo_state_free(v); PASS();
}

static void test_fock(void) {
    TEST("Fock state |5>");
    QOState *f = qo_fock(5, 32);
    CHECK(f, "alloc"); NEAR(qo_norm(f), 1.0, 1e-12, "norm");
    NEAR(cabs(f->coeffs[5]), 1.0, 1e-12, "c5");
    for (int n=0; n<32; n++) if (n!=5) NEAR(cabs(f->coeffs[n]), 0.0, 1e-15, "wrong");
    qo_state_free(f); PASS();
}

static void test_coherent(void) {
    TEST("Coherent statistics");
    QOState *c = qo_coherent(2.0+I, 64);
    CHECK(c, "alloc");
    QOPhotonStatistics s = qo_photon_statistics(c);
    NEAR(s.mean_n, 5.0, 0.1, "mean_n"); /* |2+i|^2=5 */
    NEAR(s.g2_zero, 1.0, 0.1, "g2(0)");
    NEAR(s.mandel_Q, 0.0, 0.1, "Q");
    qo_state_free(c); PASS();
}

static void test_squeezed(void) {
    TEST("Squeezed vacuum");
    double r=0.5;
    QOState *sq = qo_squeezed_vacuum(r, 0.0, 64);
    CHECK(sq, "alloc");
    QOPhotonStatistics s = qo_photon_statistics(sq);
    NEAR(s.mean_n, sinh(r)*sinh(r), 0.1, "mean_n");
    CHECK(s.g2_zero > 2.5, "g2(0) too small");
    qo_state_free(sq); PASS();
}

static void test_inner(void) {
    TEST("Inner product");
    QOState *f3=qo_fock(3,32), *f5=qo_fock(5,32);
    NEAR(cabs(qo_inner_product(f3,f3)), 1.0, 1e-12, "<3|3>");
    NEAR(cabs(qo_inner_product(f3,f5)), 0.0, 1e-12, "<3|5>");
    qo_state_free(f3); qo_state_free(f5); PASS();
}

static void test_commutator(void) {
    TEST("[a, a^dag] = I (finite-size aware)");
    int d=16;
    QOOperator *a=qo_op_annihilation(d), *ad=qo_op_creation(d);
    QOOperator *c=qo_op_commutator(a,ad);
    CHECK(c, "alloc");
    /* [a,a^dag] = I in bulk, -(d-1) at last diagonal (truncation artifact) */
    for (int i=0; i<d; i++) {
        for (int j=0; j<d; j++) {
            double complex expected;
            if (i==j && i<d-1) expected = 1.0 + 0.0*I;
            else if (i==j && i==d-1) expected = -(double)(d-1) + 0.0*I;
            else expected = 0.0;
            NEAR(cabs(c->data[i*d+j] - expected), 0.0, 1e-12, "comm");
        }
    }
    qo_op_free(a); qo_op_free(ad); qo_op_free(c); PASS();
}

static void test_number_op(void) {
    TEST("N|n> = n|n>");
    int d=16;
    QOOperator *N=qo_op_number(d);
    CHECK(N, "alloc");
    for (int n=0; n<d; n++) {
        QOState *fn=qo_fock(n,d);
        NEAR(creal(qo_op_expectation(N,fn)), (double)n, 1e-12, "eigenvalue");
        qo_state_free(fn);
    }
    qo_op_free(N); PASS();
}

static void test_beam(void) {
    TEST("Beam splitter");
    QOBeamSplitter bs=qo_beamsplitter_create(0.7);
    NEAR(bs.T+bs.R, 1.0, 1e-12, "T+R");
    NEAR(bs.t, sqrt(0.7), 1e-12, "t");
    PASS();
}

static void test_purity(void) {
    TEST("Purity");
    QOState *psi=qo_coherent(1.0+0.0*I, 16);
    QODensityMatrix *dm=qo_dm_alloc(16);
    qo_dm_set_pure(dm, psi);
    NEAR(qo_dm_purity(dm), 1.0, 1e-10, "purity");
    qo_state_free(psi); qo_dm_free(dm); PASS();
}

static void test_jc(void) {
    TEST("JC vacuum Rabi");
    QOJCSystem jc=qo_jc_create(1e15,1e15,1e9,1e6,1e7);
    NEAR(qo_jc_vacuum_rabi_freq(&jc), 2e9, 1e3, "Omega0");
    PASS();
}

static void test_einstein(void) {
    TEST("Einstein A > 0");
    double A=qo_einstein_A_coeff(1e-29, 3e15);
    CHECK(A>0.0, "A<=0"); CHECK(A<1e10, "A too large");
    PASS();
}

static void test_mandel(void) {
    TEST("Mandel Q");
    NEAR(qo_mandel_Q(9.0,9.0), 0.0, 1e-10, "coherent");
    NEAR(qo_mandel_Q(2.0,6.0), 2.0, 1e-10, "thermal");
    PASS();
}

static void test_cat(void) {
    TEST("Cat state parity");
    QOState *ec=qo_cat_state(2.0+0.0*I, 1, 32);
    QOState *oc=qo_cat_state(2.0+0.0*I, 0, 32);
    CHECK(ec&&oc, "alloc");
    for (int n=1; n<32; n+=2) NEAR(cabs(ec->coeffs[n]), 0.0, 1e-10, "even has odd");
    for (int n=0; n<32; n+=2) NEAR(cabs(oc->coeffs[n]), 0.0, 1e-10, "odd has even");
    qo_state_free(ec); qo_state_free(oc); PASS();
}

static void test_bell(void) {
    TEST("Bell state");
    QOEPRState b=qo_epr_bell_state(0);
    NEAR(b.concurrence, 1.0, 1e-12, "concurrence");
    NEAR(b.chsh_S, 2.0*sqrt(2.0), 1e-10, "CHSH");
    PASS();
}

static void test_chsh(void) {
    TEST("CHSH violation");
    QOEPRState b=qo_epr_bell_state(0);
    double S=qo_chsh_S_max(&b);
    CHECK(S>2.0, "no violation");
    NEAR(S, 2.0*sqrt(2.0), 0.1, "S");
    PASS();
}

int main(void) {
    printf("=== mini-quantum-optics Test Suite ===\n\n");
    test_vacuum(); test_fock(); test_coherent(); test_squeezed();
    test_inner(); test_commutator(); test_number_op(); test_beam();
    test_purity(); test_jc(); test_einstein(); test_mandel();
    test_cat(); test_bell(); test_chsh();
    printf("\n=== Results: %d passed, %d failed ===\n", passed, failed);
    return failed > 0 ? 1 : 0;
}
