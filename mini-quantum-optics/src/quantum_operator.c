/* quantum_operator.c - Bosonic operator construction and algebra (L1, L3) */
/* Operators: a, a^dag, N, X1, X2, I, D(alpha), S(xi) */
/* Lie algebra: [a, a^dag] = 1, su(2) for BS, su(1,1) for squeezing */
/* Ref: Sakurai & Napolitano (2017), Scully & Zubairy Ch.1-2 */
#include "quantum_optics.h"

static inline void mat_set(QOOperator *op, int i, int j, double complex v) {
    op->data[i * op->dim + j] = v;
}
static inline double complex mat_get(const QOOperator *op, int i, int j) {
    return op->data[i * op->dim + j];
}

/* Annihilation operator a: <m|a|n> = sqrt(n) delta_{m,n-1} */
QOOperator* qo_op_annihilation(int dim) {
    QOOperator *a = qo_op_alloc(dim);
    if (!a) return NULL;
    a->is_hermitian = 0;
    for (int i = 0; i < dim - 1; i++)
        mat_set(a, i, i+1, sqrt((double)(i+1)) + 0.0*I);
    return a;
}

/* Creation operator a^dag: <m|a^dag|n> = sqrt(n+1) delta_{m,n+1} */
QOOperator* qo_op_creation(int dim) {
    QOOperator *adag = qo_op_alloc(dim);
    if (!adag) return NULL;
    adag->is_hermitian = 0;
    for (int i = 0; i < dim - 1; i++)
        mat_set(adag, i+1, i, sqrt((double)(i+1)) + 0.0*I);
    return adag;
}

/* Number operator N = a^dag a: N|n> = n|n> */
QOOperator* qo_op_number(int dim) {
    QOOperator *N = qo_op_alloc(dim);
    if (!N) return NULL;
    N->is_hermitian = 1;
    for (int i = 0; i < dim; i++)
        mat_set(N, i, i, (double)i + 0.0*I);
    return N;
}

/* Quadrature X1 = (a + a^dag)/2: amplitude quadrature */
QOOperator* qo_op_quadrature_X1(int dim) {
    QOOperator *X1 = qo_op_alloc(dim);
    if (!X1) return NULL;
    X1->is_hermitian = 1;
    for (int i = 0; i < dim - 1; i++) {
        double v = 0.5 * sqrt((double)(i+1));
        mat_set(X1, i, i+1,  v + 0.0*I);
        mat_set(X1, i+1, i, v + 0.0*I);
    }
    return X1;
}

/* Quadrature X2 = (a - a^dag)/(2i): phase quadrature */
QOOperator* qo_op_quadrature_X2(int dim) {
    QOOperator *X2 = qo_op_alloc(dim);
    if (!X2) return NULL;
    X2->is_hermitian = 1;
    for (int i = 0; i < dim - 1; i++) {
        double v = 0.5 * sqrt((double)(i+1));
        mat_set(X2, i, i+1,   0.0 - I*v);
        mat_set(X2, i+1, i,   0.0 + I*v);
    }
    return X2;
}

/* Identity operator I_{i,j} = delta_{i,j} */
QOOperator* qo_op_identity(int dim) {
    QOOperator *Iop = qo_op_alloc(dim);
    if (!Iop) return NULL;
    Iop->is_hermitian = 1;
    for (int i = 0; i < dim; i++)
        mat_set(Iop, i, i, 1.0 + 0.0*I);
    return Iop;
}

/* ================================================================
 * L3: Operator algebra - add, subtract, multiply, scale, trace,
 *     commutator, adjoint, Hermiticity check, Frobenius norm
 * ================================================================ */

/* A + B: element-wise addition. Requires same dimensions. */
QOOperator* qo_op_add(const QOOperator *A, const QOOperator *B) {
    if (!A || !B || A->dim != B->dim) return NULL;
    QOOperator *C = qo_op_alloc(A->dim);
    if (!C) return NULL;
    C->is_hermitian = (A->is_hermitian && B->is_hermitian);
    for (int i = 0; i < A->dim * A->dim; i++)
        C->data[i] = A->data[i] + B->data[i];
    return C;
}

/* A - B */
QOOperator* qo_op_sub(const QOOperator *A, const QOOperator *B) {
    if (!A || !B || A->dim != B->dim) return NULL;
    QOOperator *C = qo_op_alloc(A->dim);
    if (!C) return NULL;
    for (int i = 0; i < A->dim * A->dim; i++)
        C->data[i] = A->data[i] - B->data[i];
    return C;
}

/* A * B: matrix multiplication. Complexity O(dim^3). */
QOOperator* qo_op_mul(const QOOperator *A, const QOOperator *B) {
    if (!A || !B || A->dim != B->dim) return NULL;
    int n = A->dim;
    QOOperator *C = qo_op_alloc(n);
    if (!C) return NULL;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double complex sum = 0.0;
            for (int k = 0; k < n; k++)
                sum += mat_get(A, i, k) * mat_get(B, k, j);
            mat_set(C, i, j, sum);
        }
    }
    return C;
}

/* s * A: scalar multiplication */
QOOperator* qo_op_scale(const QOOperator *A, double complex s) {
    if (!A) return NULL;
    QOOperator *C = qo_op_alloc(A->dim);
    if (!C) return NULL;
    C->is_hermitian = (cimag(s) == 0.0) ? A->is_hermitian : 0;
    for (int i = 0; i < A->dim * A->dim; i++)
        C->data[i] = s * A->data[i];
    return C;
}

/* Tr(A) = sum_i A_{i,i}. For Hermitian operators, trace is real. */
double complex qo_op_trace(const QOOperator *A) {
    if (!A) return 0.0;
    double complex sum = 0.0;
    for (int i = 0; i < A->dim; i++)
        sum += mat_get(A, i, i);
    return sum;
}

/* <psi|A|psi> = sum_{i,j} conj(c_i) A_{i,j} c_j */
double complex qo_op_expectation(const QOOperator *A, const QOState *psi) {
    if (!A || !psi) return 0.0;
    int n = (A->dim < psi->cutoff) ? A->dim : psi->cutoff;
    double complex sum = 0.0;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            sum += conj(psi->coeffs[i]) * mat_get(A, i, j) * psi->coeffs[j];
        }
    }
    return sum;
}

/* Commutator [A, B] = AB - BA. Measures non-commutativity.
 * Theorem: [a, a^dag] = I, [N, a] = -a, [N, a^dag] = a^dag */
QOOperator* qo_op_commutator(const QOOperator *A, const QOOperator *B) {
    if (!A || !B || A->dim != B->dim) return NULL;
    QOOperator *AB = qo_op_mul(A, B);
    QOOperator *BA = qo_op_mul(B, A);
    if (!AB || !BA) { qo_op_free(AB); qo_op_free(BA); return NULL; }
    QOOperator *comm = qo_op_sub(AB, BA);
    qo_op_free(AB); qo_op_free(BA);
    if (comm) comm->is_hermitian = 0;
    return comm;
}

/* Adjoint (Hermitian conjugate): (A^dag)_{i,j} = conj(A_{j,i}) */
QOOperator* qo_op_adjoint(const QOOperator *A) {
    if (!A) return NULL;
    QOOperator *Adag = qo_op_alloc(A->dim);
    if (!Adag) return NULL;
    Adag->is_hermitian = A->is_hermitian;
    for (int i = 0; i < A->dim; i++)
        for (int j = 0; j < A->dim; j++)
            mat_set(Adag, i, j, conj(mat_get(A, j, i)));
    return Adag;
}

/* Check if A is Hermitian: A = A^dag within tolerance */
int qo_op_is_hermitian(const QOOperator *A) {
    if (!A) return 0;
    double tol = 1e-12;
    for (int i = 0; i < A->dim; i++) {
        for (int j = 0; j < A->dim; j++) {
            double complex diff = mat_get(A, i, j) - conj(mat_get(A, j, i));
            if (cabs(diff) > tol) return 0;
        }
    }
    return 1;
}

/* Frobenius norm: ||A||_F = sqrt(sum_{i,j} |A_{i,j}|^2) */
double qo_op_frobenius_norm(const QOOperator *A) {
    if (!A) return 0.0;
    double sum = 0.0;
    for (int i = 0; i < A->dim * A->dim; i++) {
        double m = cabs(A->data[i]);
        sum += m * m;
    }
    return sqrt(sum);
}

/* ================================================================
 * L1: Displacement operator D(alpha) = exp(alpha*a^dag - alpha* * a)
 * D(alpha)|0> = |alpha> (creates coherent state from vacuum).
 * D(alpha) D(beta) = D(alpha+beta) exp(i Im(alpha beta*)).
 * In Fock basis: <m|D(alpha)|n> uses associated Laguerre polynomials.
 * ================================================================ */

static double laguerre_associated(int n, int k, double x) {
    /* L_n^(k)(x) = sum_{j=0}^n (-1)^j C(n+k, n-j) x^j / j! */
    if (n == 0) return 1.0;
    double sum = 0.0;
    for (int j = 0; j <= n; j++) {
        double ln_term = qo_factorial_ln(n + k) - qo_factorial_ln(n - j)
                       - qo_factorial_ln(k + j) - qo_factorial_ln(j)
                       + (double)j * log(x + 1e-300);
        double term = exp(ln_term);
        if (j % 2 == 1) term = -term;
        sum += term;
    }
    return sum;
}

QOOperator* qo_op_displacement(double complex alpha, int dim) {
    QOOperator *D = qo_op_alloc(dim);
    if (!D) return NULL;
    D->is_hermitian = 0;
    double abs_sq = creal(alpha)*creal(alpha) + cimag(alpha)*cimag(alpha);
    double nf = exp(-0.5 * abs_sq);

    for (int m = 0; m < dim; m++) {
        for (int n = 0; n < dim; n++) {
            /* <m|D(alpha)|n> = sqrt(n!/m!) * alpha^(m-n) * e^{-|alpha|^2/2} * L_n^(m-n)(|alpha|^2) */
            if (n > m) {
                /* Use <m|D|n> = conj(<n|D(-alpha)|m>) */
                int k = n - m;
                double ln_sqrt = 0.5 * (qo_factorial_ln(n) - qo_factorial_ln(m));
                double L = laguerre_associated(n, k, abs_sq);
                double complex ap = 1.0 + 0.0*I;
                for (int j = 0; j < k; j++) ap *= alpha;
                mat_set(D, m, n, nf * exp(ln_sqrt) * L * ap);
            } else {
                int k = m - n;
                double ln_sqrt = 0.5 * (qo_factorial_ln(n) - qo_factorial_ln(m));
                double L = laguerre_associated(n, k, abs_sq);
                double complex ap = 1.0 + 0.0*I;
                for (int j = 0; j < k; j++) ap *= alpha;
                mat_set(D, m, n, nf * exp(ln_sqrt) * L * ap);
            }
        }
    }
    return D;
}

/* ================================================================
 * L1: Squeeze operator S(xi) = exp[(xi* a^2 - xi (a^dag)^2) / 2]
 * S(xi)|0> = squeezed vacuum.
 * Matrix elements from analytic formula (Walls & Milburn 2.5.24).
 * ================================================================ */

QOOperator* qo_op_squeezing(double r, double theta, int dim) {
    QOOperator *S = qo_op_alloc(dim);
    if (!S) return NULL;
    S->is_hermitian = 0;
    double ch = cosh(r), th = tanh(r);
    double nf = 1.0 / sqrt(ch);

    for (int m = 0; m < dim; m++) {
        for (int n = 0; n < dim; n++) {
            if ((m % 2) != (n % 2)) {
                mat_set(S, m, n, 0.0);
                continue;
            }
            int dm = m / 2, dn = n / 2;
            int d_min = (dm < dn) ? dm : dn;
            /* General formula: <2dm|S|2dn> involves hypergeometric function.
             * For the squeezed vacuum expansion, use the formula:
             * <2m|S(xi)|2n> = (-1)^(m+n) * e^{i(m+n)theta} * (tanh r)^(m+n)
             *   * sqrt((2m)!(2n)!) / (2^(m+n) m! n! sqrt(cosh r))
             *   * sum_{k} (-1)^k C(m,k) C(n,k) k! (2/sinh(2r))^k */
            double ln_pref = log(nf) + (double)(dm + dn) * log(th)
                           + 0.5*(qo_factorial_ln(2*dm) + qo_factorial_ln(2*dn))
                           - (double)(dm + dn) * log(2.0)
                           - qo_factorial_ln(dm) - qo_factorial_ln(dn);

            double sum_hyper = 0.0;
            double sinh2r = sinh(2.0 * r);
            for (int k = 0; k <= d_min; k++) {
                double ln_term = qo_factorial_ln(dm) - qo_factorial_ln(k) - qo_factorial_ln(dm - k)
                               + qo_factorial_ln(dn) - qo_factorial_ln(k) - qo_factorial_ln(dn - k)
                               + qo_factorial_ln(k) + (double)k * log(2.0 / sinh2r);
                double term = exp(ln_term);
                if (k % 2 == 1) term = -term;
                sum_hyper += term;
            }

            double mag = exp(ln_pref) * fabs(sum_hyper);
            double phase = ((dm + dn) % 2 == 0 ? 0.0 : M_PI) + (double)(dm + dn) * theta;
            if (sum_hyper < 0.0) phase += M_PI;
            mat_set(S, m, n, mag * (cos(phase) + I*sin(phase)));
        }
    }
    return S;
}

/* ================================================================
 * L5: Matrix exponential exp(t * A) via Pade approximation with scaling.
 * exp(A) ~ (I + A/2 + A^2/12 + ...) / (I - A/2 + A^2/12 - ...)
 * For small t*A, use Taylor expansion: exp(tA) = sum_{k=0}^{N} (tA)^k / k!
 * Complexity: O(dim^3 * N) for Taylor, uses repeated squaring.
 * ================================================================ */

void qo_op_matrix_exp(const QOOperator *A, double complex t, QOOperator *out) {
    if (!A || !out || A->dim != out->dim) return;
    int n = A->dim;
    int order = 20; /* Taylor expansion order */

    /* Initialize out as identity */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            mat_set(out, i, j, (i == j) ? 1.0 + 0.0*I : 0.0);

    /* Compute powers: A^k and accumulate exp(tA) = sum t^k A^k / k! */
    QOOperator *Ak = qo_op_alloc(n);
    QOOperator *tmp = qo_op_alloc(n);
    if (!Ak || !tmp) { qo_op_free(Ak); qo_op_free(tmp); return; }

    /* Set Ak = t*A as the first power */
    for (int i = 0; i < n * n; i++)
        Ak->data[i] = t * A->data[i];

    double complex fact = 1.0;
    for (int k = 1; k <= order; k++) {
        /* Add Ak / k! to out */
        for (int idx = 0; idx < n * n; idx++)
            out->data[idx] += Ak->data[idx] / fact;

        /* Compute next power: Ak = Ak * (t*A) / (k+1) */
        fact *= (double complex)(k + 1);
        /* tmp = Ak * A */
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                double complex sum = 0.0;
                for (int l = 0; l < n; l++)
                    sum += mat_get(Ak, i, l) * mat_get(A, l, j);
                mat_set(tmp, i, j, sum * t);
            }
        }
        /* Swap Ak and tmp */
        double complex *swap_data = Ak->data;
        Ak->data = tmp->data;
        tmp->data = swap_data;
    }

    qo_op_free(Ak);
    qo_op_free(tmp);
}
