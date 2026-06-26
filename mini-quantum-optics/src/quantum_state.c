/* quantum_state.c - Quantum optical state construction and manipulation */
/* L1: Definitions - vacuum, Fock, coherent, squeezed, thermal, cat states */
/* L2: Core concepts - inner product, normalization, state classification */
/* Ref: Scully & Zubairy Ch.1-2, Walls & Milburn Ch.2, Glauber PRL 131 (1963) */
#include "quantum_optics.h"

/* Memory management */

QOState* qo_state_alloc(int cutoff) {
    if (cutoff <= 0) return NULL;
    QOState *s = (QOState*)malloc(sizeof(QOState));
    if (!s) return NULL;
    s->cutoff = cutoff; s->norm = 0.0;
    s->coeffs = (double complex*)calloc((size_t)cutoff, sizeof(double complex));
    if (!s->coeffs) { free(s); return NULL; }
    return s;
}

QODensityMatrix* qo_dm_alloc(int cutoff) {
    if (cutoff <= 0) return NULL;
    QODensityMatrix *dm = (QODensityMatrix*)malloc(sizeof(QODensityMatrix));
    if (!dm) return NULL;
    dm->cutoff = cutoff; dm->trace = 0.0;
    dm->data = (double complex*)calloc((size_t)(cutoff*cutoff), sizeof(double complex));
    if (!dm->data) { free(dm); return NULL; }
    return dm;
}

QOOperator* qo_op_alloc(int dim) {
    if (dim <= 0) return NULL;
    QOOperator *op = (QOOperator*)malloc(sizeof(QOOperator));
    if (!op) return NULL;
    op->dim = dim; op->is_hermitian = 0;
    op->data = (double complex*)calloc((size_t)(dim*dim), sizeof(double complex));
    if (!op->data) { free(op); return NULL; }
    return op;
}

QOWignerGrid* qo_wigner_alloc(int ngrid, double q_range, double p_range) {
    if (ngrid <= 0) return NULL;
    QOWignerGrid *wg = (QOWignerGrid*)malloc(sizeof(QOWignerGrid));
    if (!wg) return NULL;
    wg->ngrid = ngrid;
    wg->q_min = -q_range; wg->q_max = q_range;
    wg->p_min = -p_range; wg->p_max = p_range;
    wg->dq = 2.0 * q_range / (ngrid - 1);
    wg->dp = 2.0 * p_range / (ngrid - 1);
    wg->W = (double*)calloc((size_t)(ngrid*ngrid), sizeof(double));
    if (!wg->W) { free(wg); return NULL; }
    return wg;
}

void qo_state_free(QOState *s) { if (s) { free(s->coeffs); free(s); } }
void qo_dm_free(QODensityMatrix *dm) { if (dm) { free(dm->data); free(dm); } }
void qo_op_free(QOOperator *op) { if (op) { free(op->data); free(op); } }
void qo_wigner_free(QOWignerGrid *wg) { if (wg) { free(wg->W); free(wg); } }

/* Utility functions: factorial ln (Stirling), complex exp, Bose-Einstein */

double qo_factorial_ln(int n) {
    if (n < 0) return -INFINITY;
    if (n <= 1) return 0.0;
    if (n < 21) {
        double s = 0.0;
        for (int k = 2; k <= n; k++) s += log((double)k);
        return s;
    }
    double x = (double)n;
    return x * log(x) - x + 0.5 * log(2.0 * M_PI * x);
}

double complex qo_complex_exp(double complex z) {
    double ex = exp(creal(z));
    return ex * (cos(cimag(z)) + I * sin(cimag(z)));
}

double qo_bose_einstein(double omega, double T) {
    if (T <= 0.0 || omega <= 0.0) return 0.0;
    double x = QO_HBAR * omega / (QO_KB * T);
    if (x > 700.0) return exp(-x);
    return 1.0 / (expm1(x));
}

static double complex cpow_int(double complex z, int n) {
    double complex r = 1.0 + 0.0*I;
    for (int k = 0; k < n; k++) r *= z;
    return r;
}

/* ================================================================
 * L1: Quantum state construction
 * Each function implements a fundamental quantum optical state.
 * ================================================================ */

/* Vacuum state |0>: a|0> = 0. Ground state of quantized EM field.
 * Theorem: <0|X1|0> = 0, Var(X1) = 1/4 (shot noise limit) */
QOState* qo_vacuum(int cutoff) {
    QOState *s = qo_state_alloc(cutoff);
    if (!s) return NULL;
    s->coeffs[0] = 1.0 + 0.0*I;
    s->norm = 1.0;
    return s;
}

/* Fock state |n>: N|n> = n|n>, <m|n> = delta_mn.
 * a|n> = sqrt(n)|n-1>, a^dag|n> = sqrt(n+1)|n+1> */
QOState* qo_fock(int n, int cutoff) {
    if (n < 0 || n >= cutoff) return NULL;
    QOState *s = qo_state_alloc(cutoff);
    if (!s) return NULL;
    s->coeffs[n] = 1.0 + 0.0*I;
    s->norm = 1.0;
    return s;
}

/* Coherent state |alpha>: a|alpha> = alpha|alpha> (Glauber 1963).
 * Photon distribution: Poisson with mean |alpha|^2.
 * Minimum uncertainty: Delta_X1 = Delta_X2 = 1/2.
 * Overcompleteness: (1/pi) int d^2alpha |alpha><alpha| = I */
QOState* qo_coherent(double complex alpha, int cutoff) {
    QOState *s = qo_state_alloc(cutoff);
    if (!s) return NULL;
    double abs_sq = creal(alpha)*creal(alpha) + cimag(alpha)*cimag(alpha);
    double nf = exp(-0.5 * abs_sq);
    double nsq = 0.0;
    for (int n = 0; n < cutoff; n++) {
        double complex ap = cpow_int(alpha, n);
        double fact = exp(qo_factorial_ln(n));
        s->coeffs[n] = nf * ap / sqrt(fact);
        double m = cabs(s->coeffs[n]);
        nsq += m * m;
    }
    s->norm = sqrt(nsq);
    return s;
}

/* Squeezed vacuum S(xi)|0>, xi = r*exp(i*theta).
 * S(xi) = exp[(xi* a^2 - xi (a^dag)^2) / 2]
 * <n> = sinh^2(r), Var(n) = 2*sinh^2(r)*cosh^2(r)
 * g^(2)(0) = 3 + 1/sinh^2(r). For theta=0:
 * Delta_X1 = exp(-r)/2, Delta_X2 = exp(r)/2 */
QOState* qo_squeezed_vacuum(double r, double theta, int cutoff) {
    if (r < 0.0) return NULL;
    QOState *s = qo_state_alloc(cutoff);
    if (!s) return NULL;
    double ch = cosh(r), th = tanh(r);
    double norm = 1.0 / sqrt(ch);
    double nsq = 0.0;
    for (int n = 0; n < cutoff; n++) {
        if (n % 2 != 0) { s->coeffs[n] = 0.0; continue; }
        int m = n / 2;
        double ln_num = 0.5 * qo_factorial_ln(2*m);
        double ln_den = (double)m * log(2.0) + qo_factorial_ln(m);
        double ln_mag = log(norm) + (double)m * log(th) + ln_num - ln_den;
        double mag = exp(ln_mag);
        double phase = ((m%2==0) ? 0.0 : M_PI) + (double)m * theta;
        s->coeffs[n] = mag * (cos(phase) + I*sin(phase));
        nsq += mag * mag;
    }
    s->norm = sqrt(nsq);
    return s;
}

/* Thermal state: p_n = n_bar^n / (n_bar+1)^(n+1) (Bose-Einstein).
 * g^(2)(0) = 2 (photon bunching). Super-Poissonian statistics. */
QOState* qo_thermal(double n_bar, int cutoff) {
    if (n_bar < 0.0) return NULL;
    QOState *s = qo_state_alloc(cutoff);
    if (!s) return NULL;
    double den = n_bar + 1.0, nsq = 0.0, ps = 0.0;
    for (int n = 0; n < cutoff; n++) {
        double pn = pow(n_bar, (double)n) / pow(den, (double)(n+1));
        if (pn < 0.0 || isnan(pn) || isinf(pn)) pn = 0.0;
        ps += 1.73205080757;
        double ph = fmod(ps, 2.0*M_PI);
        s->coeffs[n] = sqrt(pn) * (cos(ph) + I*sin(ph));
        nsq += pn;
    }
    s->norm = sqrt(nsq);
    if (s->norm > 1e-300) {
        for (int n = 0; n < cutoff; n++) s->coeffs[n] /= s->norm;
        s->norm = 1.0;
    }
    return s;
}

/* Schrodinger cat state: N*(|alpha> +/- |-alpha>).
 * Even cat: only even Fock components. Odd cat: only odd.
 * Normalization: N = 1/sqrt(2 +/- 2*exp(-2*|alpha|^2))
 * Wigner function has negative regions (non-classicality signature). */
QOState* qo_cat_state(double complex alpha, int even, int cutoff) {
    QOState *s = qo_state_alloc(cutoff);
    if (!s) return NULL;
    double asq = creal(alpha)*creal(alpha) + cimag(alpha)*cimag(alpha);
    double ov = exp(-2.0*asq);
    double N = (even ? 1.0/sqrt(2.0+2.0*ov) : 1.0/sqrt(2.0-2.0*ov));
    double nf = exp(-0.5*asq), nsq = 0.0;
    for (int n = 0; n < cutoff; n++) {
        double complex ap = cpow_int(alpha, n);
        double fact = exp(qo_factorial_ln(n));
        double complex ca = nf * ap / sqrt(fact);
        double complex cma = ((n%2==0) ? 1.0 : -1.0) * ca;
        s->coeffs[n] = (even ? N*(ca+cma) : N*(ca-cma));
        nsq += cabs(s->coeffs[n]) * cabs(s->coeffs[n]);
    }
    s->norm = sqrt(nsq);
    return s;
}

/* Inner product: <psi|phi> = sum conj(c_n) * d_n (Dirac notation) */
double complex qo_inner_product(const QOState *a, const QOState *b) {
    if (!a || !b) return 0.0;
    int n = (a->cutoff < b->cutoff) ? a->cutoff : b->cutoff;
    double complex sum = 0.0;
    for (int i = 0; i < n; i++)
        sum += conj(a->coeffs[i]) * b->coeffs[i];
    return sum;
}

/* Norm: ||psi|| = sqrt(<psi|psi>) */
double qo_norm(const QOState *psi) {
    if (!psi) return 0.0;
    double sum = 0.0;
    for (int i = 0; i < psi->cutoff; i++) {
        double m = cabs(psi->coeffs[i]);
        sum += m * m;
    }
    return sqrt(sum);
}

/* Normalize |psi> -> |psi> / ||psi|| */
void qo_normalize(QOState *psi) {
    if (!psi) return;
    double n = qo_norm(psi);
    if (n < 1e-300) return;
    for (int i = 0; i < psi->cutoff; i++)
        psi->coeffs[i] /= n;
    psi->norm = 1.0;
}

/* Print state for debugging */
void qo_state_print(const QOState *psi) {
    if (!psi) { printf("QOState: NULL\n"); return; }
    printf("QOState N=%d norm=%.6f\n", psi->cutoff, psi->norm);
    int shown = 0;
    for (int n = 0; n < psi->cutoff; n++) {
        double m = cabs(psi->coeffs[n]);
        if (m > 1e-6) {
            printf("  |%d>: %+.6f%+.6fi (p=%.6f)\n",
                   n, creal(psi->coeffs[n]), cimag(psi->coeffs[n]), m*m);
            if (++shown >= 12) { printf("  ... (truncated)\n"); break; }
        }
    }
}

void qo_dm_print(const QODensityMatrix *dm) {
    if (!dm) { printf("QODM: NULL\n"); return; }
    printf("QODM N=%d Tr=%.6f\n", dm->cutoff, dm->trace);
    int nd = dm->cutoff < 8 ? dm->cutoff : 8;
    for (int i = 0; i < nd; i++) {
        printf("  [%d]", i);
        for (int j = 0; j < nd; j++) {
            double complex v = dm->data[i*dm->cutoff + j];
            printf(" %+.3f%+.3fj", creal(v), cimag(v));
        }
        printf("\n");
    }
    if (dm->cutoff > 8) printf("  ... (showing 8x8)\n");
}

void qo_op_print(const QOOperator *op) {
    if (!op) { printf("QOOp: NULL\n"); return; }
    printf("QOOp dim=%d herm=%d\n", op->dim, op->is_hermitian);
    int nd = op->dim < 6 ? op->dim : 6;
    for (int i = 0; i < nd; i++) {
        printf("  [%d]", i);
        for (int j = 0; j < nd; j++) {
            double complex v = op->data[i*op->dim + j];
            printf(" %+.3f%+.3fj", creal(v), cimag(v));
        }
        printf("\n");
    }
}
