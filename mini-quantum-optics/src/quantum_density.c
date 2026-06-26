/* quantum_density.c - Density matrix operations (L2) */
/* rho = sum rho_{mn} |m><n|, purity, von Neumann entropy, fidelity */
/* Ref: Breuer & Petruccione (2002), Nielsen & Chuang (2010) */
#include "quantum_optics.h"

/* Set density matrix from pure state: rho = |psi><psi| */
void qo_dm_set_pure(QODensityMatrix *dm, const QOState *psi) {
    if (!dm || !psi) return;
    int n = (dm->cutoff < psi->cutoff) ? dm->cutoff : psi->cutoff;
    double trace_sum = 0.0;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double complex val = psi->coeffs[i] * conj(psi->coeffs[j]);
            dm->data[i * dm->cutoff + j] = val;
        }
        /* Diagonal gives probability */
        trace_sum += creal(psi->coeffs[i] * conj(psi->coeffs[i]));
    }
    /* Zero out remaining elements */
    for (int i = n; i < dm->cutoff; i++)
        for (int j = 0; j < dm->cutoff; j++)
            dm->data[i * dm->cutoff + j] = 0.0;
    for (int i = 0; i < n; i++)
        for (int j = n; j < dm->cutoff; j++)
            dm->data[i * dm->cutoff + j] = 0.0;
    dm->trace = trace_sum;
}

/* Normalize density matrix: rho -> rho / Tr(rho) */
void qo_dm_normalize(QODensityMatrix *dm) {
    if (!dm) return;
    double tr = 0.0;
    for (int i = 0; i < dm->cutoff; i++)
        tr += creal(dm->data[i * dm->cutoff + i]);
    if (tr < 1e-300) return;
    double inv = 1.0 / tr;
    for (int i = 0; i < dm->cutoff * dm->cutoff; i++)
        dm->data[i] *= inv;
    dm->trace = 1.0;
}

/* Purity: P = Tr(rho^2). P=1 for pure state, P=1/d for maximally mixed.
 * Theorem: 1/d <= P <= 1 for d-dimensional system. */
double qo_dm_purity(const QODensityMatrix *dm) {
    if (!dm) return 0.0;
    int n = dm->cutoff;
    double sum = 0.0;
    /* Compute Tr(rho^2) = sum_{i,j} |rho_{ij}|^2 */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double complex v = dm->data[i * n + j];
            sum += creal(v) * creal(v) + cimag(v) * cimag(v);
        }
    return sum;
}

/* von Neumann entropy: S = -Tr(rho ln rho) = -sum lambda_i ln(lambda_i).
 * Computed via eigenvalue decomposition of rho.
 * Theorem: 0 <= S <= ln(d). S=0 for pure state, S=ln(d) for maximally mixed. */
double qo_dm_von_neumann_entropy(const QODensityMatrix *dm) {
    if (!dm || dm->cutoff <= 0) return 0.0;
    int n = dm->cutoff;
    /* Use Jacobi eigenvalue algorithm for real symmetric matrix.
     * Since rho is Hermitian, eigenvalues are real.
     * For small matrices, compute directly via characteristic polynomial.
     * For this implementation, use power iteration / QR-like approach. */
    if (n > 128) return -1.0; /* Too large for direct method */

    /* Copy rho to a working matrix (real part only for now - Hermitian diag) */
    double *M = (double*)malloc((size_t)(n * n) * sizeof(double));
    if (!M) return 0.0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            M[i*n + j] = creal(dm->data[i * n + j]);

    /* Simple Jacobi rotation for real symmetric matrices.
     * For full Hermitian support, we would need complex Jacobi.
     * Here we approximate using the real part of rho. */
    double *ev = (double*)calloc((size_t)n, sizeof(double));
    if (!ev) { free(M); return 0.0; }

    /* Copy diagonal as initial eigenvalues */
    for (int i = 0; i < n; i++) ev[i] = M[i*n + i];

    /* Jacobi sweeps */
    for (int sweep = 0; sweep < 50; sweep++) {
        double max_off = 0.0;
        int p = 0, q = 1;
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                double abs_val = fabs(M[i*n + j]);
                if (abs_val > max_off) {
                    max_off = abs_val;
                    p = i; q = j;
                }
            }
        }
        if (max_off < 1e-14) break;

        double theta = 0.5 * atan2(2.0 * M[p*n + q], M[p*n + p] - M[q*n + q]);
        double c = cos(theta), s = sin(theta);

        /* Rotate rows and columns */
        for (int i = 0; i < n; i++) {
            if (i != p && i != q) {
                double m_ip = M[i*n + p], m_iq = M[i*n + q];
                M[i*n + p] = c * m_ip - s * m_iq;
                M[p*n + i] = M[i*n + p];
                M[i*n + q] = s * m_ip + c * m_iq;
                M[q*n + i] = M[i*n + q];
            }
        }
        double m_pp = M[p*n + p], m_qq = M[q*n + q], m_pq = M[p*n + q];
        M[p*n + p] = c*c*m_pp + s*s*m_qq - 2.0*s*c*m_pq;
        M[q*n + q] = s*s*m_pp + c*c*m_qq + 2.0*s*c*m_pq;
        M[p*n + q] = M[q*n + p] = 0.0;
    }

    /* Extract eigenvalues from diagonal */
    for (int i = 0; i < n; i++) ev[i] = M[i*n + i];

    /* Compute entropy S = -sum lambda_i ln(lambda_i) */
    double S = 0.0;
    for (int i = 0; i < n; i++) {
        if (ev[i] > 1e-15)
            S -= ev[i] * log(ev[i]);
    }
    free(M); free(ev);
    return S;
}

/* Partial trace over subsystem A: rho_B = Tr_A(rho_AB).
 * dm_AB has dimension dimA * dimB stored with A as outer index.
 * Result dm_B has dimension dimB. */
void qo_dm_partial_trace_A(const QODensityMatrix *dm_AB, int dimA, int dimB,
                            QODensityMatrix *dm_B) {
    if (!dm_AB || !dm_B || dm_B->cutoff < dimB) return;
    /* Zero dm_B */
    for (int i = 0; i < dm_B->cutoff * dm_B->cutoff; i++)
        dm_B->data[i] = 0.0;

    /* rho_B(b, b') = sum_a rho_AB(a,b; a,b') */
    for (int a = 0; a < dimA; a++) {
        for (int b = 0; b < dimB; b++) {
            for (int bp = 0; bp < dimB; bp++) {
                int idx_AB = (a * dimB + b) * (dimA * dimB) + (a * dimB + bp);
                int idx_B  = b * dm_B->cutoff + bp;
                dm_B->data[idx_B] += dm_AB->data[idx_AB];
            }
        }
    }
    dm_B->trace = 0.0;
    for (int i = 0; i < dimB; i++)
        dm_B->trace += creal(dm_B->data[i * dm_B->cutoff + i]);
}

/* Fidelity F(rho, |psi>) = <psi|rho|psi>.
 * Measures overlap between mixed state and pure state.
 * Theorem: 0 <= F <= 1. F = 1 iff rho = |psi><psi|. */
double qo_dm_fidelity(const QODensityMatrix *rho, const QOState *psi) {
    if (!rho || !psi) return 0.0;
    int n = (rho->cutoff < psi->cutoff) ? rho->cutoff : psi->cutoff;
    double complex sum = 0.0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            sum += conj(psi->coeffs[i]) * rho->data[i * rho->cutoff + j] * psi->coeffs[j];
    return creal(sum);
}

/* ================================================================
 * Additional density matrix operations
 * ================================================================ */

/* Thermal density matrix: rho_th = sum_n p_n |n><n|
 * with p_n = n_bar^n / (n_bar+1)^(n+1) */
void qo_dm_thermal(QODensityMatrix *dm, double n_bar) {
    if (!dm) return;
    int n = dm->cutoff;
    double den = n_bar + 1.0;
    /* Zero the matrix */
    for (int i = 0; i < n*n; i++) dm->data[i] = 0.0;
    double trace_val = 0.0;
    for (int i = 0; i < n; i++) {
        double p_i = pow(n_bar, (double)i) / pow(den, (double)(i+1));
        dm->data[i*n + i] = p_i + 0.0*I;
        trace_val += p_i;
    }
    dm->trace = trace_val;
    /* Normalize if needed */
    if (fabs(trace_val - 1.0) > 1e-12 && trace_val > 1e-15) {
        double inv = 1.0 / trace_val;
        for (int i = 0; i < n*n; i++) dm->data[i] *= inv;
        dm->trace = 1.0;
    }
}

/* Reduced density matrix of a bipartite pure state.
 * Given |psi>_AB = sum_{i,j} c_{ij} |i>_A|j>_B,
 * rho_A = Tr_B(|psi><psi|) = sum_{i,i'} (sum_j c_{ij} c*_{i'j}) |i><i'| */
void qo_dm_reduced(const double complex *psi_AB, int dimA, int dimB,
                    QODensityMatrix *rho_A) {
    if (!psi_AB || !rho_A || rho_A->cutoff < dimA) return;
    int nA = dimA, nB = dimB;
    /* Zero rho_A */
    for (int i = 0; i < nA * nA; i++) rho_A->data[i] = 0.0;

    for (int i = 0; i < nA; i++) {
        for (int ip = 0; ip < nA; ip++) {
            double complex sum = 0.0;
            for (int j = 0; j < nB; j++) {
                sum += psi_AB[i*nB + j] * conj(psi_AB[ip*nB + j]);
            }
            rho_A->data[i*nA + ip] = sum;
        }
    }
    /* Compute trace */
    rho_A->trace = 0.0;
    for (int i = 0; i < nA; i++)
        rho_A->trace += creal(rho_A->data[i*nA + i]);
}

/* Schmidt decomposition for bipartite pure state.
 * Computes Schmidt coefficients lambda_k.
 * For two-qubit: singular values of the coefficient matrix.
 * Schmidt rank = number of non-zero lambda_k.
 * Entanglement iff Schmidt rank > 1. */
int qo_schmidt_decomposition(const double complex *psi_AB, int dimA, int dimB,
                              double *schmidt_coeffs) {
    if (!psi_AB || !schmidt_coeffs) return 0;
    /* For dimA <= dimB, compute SVD of coefficient matrix.
     * Simplified: for 2x2 case, compute eigenvalues of rho_A. */
    if (dimA == 2 && dimB == 2) {
        /* rho_A is 2x2, eigenvalues are:
         * lambda = 1/2 +/- 1/2 * sqrt(1 - C^2) where C = concurrence */
        double a = cabs(psi_AB[0]), b = cabs(psi_AB[1]);
        double c = cabs(psi_AB[2]), d = cabs(psi_AB[3]);
        double C = 2.0 * fabs(a*d - b*c);
        if (C > 1.0) C = 1.0;
        double x = sqrt(1.0 - C*C);
        schmidt_coeffs[0] = sqrt((1.0 + x) / 2.0);
        schmidt_coeffs[1] = sqrt((1.0 - x) / 2.0);
        return 2;
    }
    /* General case: extract diagonal of rho_A as approximation */
    QODensityMatrix *rho_A = qo_dm_alloc(dimA);
    if (!rho_A) return 0;
    qo_dm_reduced(psi_AB, dimA, dimB, rho_A);
    for (int i = 0; i < dimA; i++)
        schmidt_coeffs[i] = sqrt(creal(rho_A->data[i*dimA + i]));
    qo_dm_free(rho_A);
    return dimA;
}

/* Linear entropy: S_L = 1 - Tr(rho^2) = 1 - purity.
 * S_L = 0 for pure state, S_L = (d-1)/d for maximally mixed. */
double qo_dm_linear_entropy(const QODensityMatrix *dm) {
    return 1.0 - qo_dm_purity(dm);
}

/* Wigner-Yanase skew information:
 * I(rho, K) = -1/2 Tr([sqrt(rho), K]^2)
 * Measures quantum uncertainty of observable K in state rho.
 * For pure states: I = Var(K). */
double qo_wigner_yanase_skew_info(const QODensityMatrix *dm, const QOOperator *K) {
    if (!dm || !K) return 0.0;
    int n = dm->cutoff;
    /* Approximate sqrt(rho) via diagonal elements */
    double info = 0.0;
    for (int i = 0; i < n; i++) {
        double sqrt_rho_ii = sqrt(fabs(creal(dm->data[i*n + i])));
        for (int j = 0; j < n; j++) {
            double sqrt_rho_jj = sqrt(fabs(creal(dm->data[j*n + j])));
            double K_ij_sq = cabs(K->data[i*n + j]);
            info -= 0.5 * (sqrt_rho_ii - sqrt_rho_jj) * (sqrt_rho_ii - sqrt_rho_jj) * K_ij_sq * K_ij_sq;
        }
    }
    return info;
}

/* Uhlmann fidelity between two density matrices:
 * F(rho, sigma) = Tr(sqrt(sqrt(rho) sigma sqrt(rho)))^2
 * Simplified: F = max_{|psi>} <psi|rho|psi> for pure sigma. */
double qo_dm_uhlfidelity(const QODensityMatrix *rho, const QODensityMatrix *sigma) {
    if (!rho || !sigma) return 0.0;
    int n = rho->cutoff < sigma->cutoff ? rho->cutoff : sigma->cutoff;
    /* Simplified: use Hilbert-Schmidt overlap Tr(rho sigma) */
    double complex overlap = 0.0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            overlap += rho->data[j*n + i] * sigma->data[i*n + j];
    return creal(overlap);
}
