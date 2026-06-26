/* quantum_statistics.c - Photon statistics and quadrature analysis (L2) */
/* Mandel Q, g^(2)(0), photon counting distribution, squeezing degree */
/* Ref: Mandel & Wolf Ch.12, Walls & Milburn Ch.2-3 */
#include "quantum_optics.h"

QOPhotonStatistics qo_photon_statistics(const QOState *psi) {
    QOPhotonStatistics stats = {0};
    if (!psi) return stats;
    double sum_n = 0.0, sum_n2 = 0.0;
    for (int n = 0; n < psi->cutoff; n++) {
        double pn = creal(psi->coeffs[n] * conj(psi->coeffs[n]));
        sum_n  += (double)n * pn;
        sum_n2 += (double)(n * n) * pn;
    }
    stats.mean_n = sum_n; stats.mean_n2 = sum_n2;
    stats.var_n = sum_n2 - sum_n * sum_n;
    if (sum_n > 1e-15) {
        stats.g2_zero = (sum_n2 - sum_n) / (sum_n * sum_n);
        stats.mandel_Q = stats.var_n / sum_n - 1.0;
    } else { stats.g2_zero = 0.0; stats.mandel_Q = -1.0; }
    return stats;
}

QOPhotonStatistics qo_dm_photon_statistics(const QODensityMatrix *dm) {
    QOPhotonStatistics stats = {0};
    if (!dm || dm->cutoff <= 0) return stats;
    int nc = dm->cutoff;
    double sum_n = 0.0, sum_n2 = 0.0;
    for (int n = 0; n < nc; n++) {
        double rho_nn = creal(dm->data[n * nc + n]);
        sum_n  += (double)n * rho_nn;
        sum_n2 += (double)(n * n) * rho_nn;
    }
    stats.mean_n = sum_n; stats.mean_n2 = sum_n2;
    stats.var_n = sum_n2 - sum_n * sum_n;
    if (sum_n > 1e-15) {
        stats.g2_zero = (sum_n2 - sum_n) / (sum_n * sum_n);
        stats.mandel_Q = stats.var_n / sum_n - 1.0;
    } else { stats.g2_zero = 0.0; stats.mandel_Q = -1.0; }
    return stats;
}

double qo_g2_zero(const QOState *psi) {
    if (!psi) return 0.0;
    double sum_n = 0.0, sum_nn1 = 0.0;
    for (int n = 0; n < psi->cutoff; n++) {
        double pn = creal(psi->coeffs[n] * conj(psi->coeffs[n]));
        sum_n += (double)n * pn;
        sum_nn1 += (double)(n * (n - 1)) * pn;
    }
    if (sum_n < 1e-15) return 0.0;
    return sum_nn1 / (sum_n * sum_n);
}

double qo_g2_tau(const QODensityMatrix *dm, double tau, double omega) {
    if (!dm) return 0.0;
    QOPhotonStatistics s = qo_dm_photon_statistics(dm);
    double kappa_eff = 0.1 * omega;
    double decay = exp(-2.0 * kappa_eff * fabs(tau));
    return 1.0 + (s.g2_zero - 1.0) * decay;
}

double qo_mandel_Q(double mean_n, double var_n) {
    if (mean_n < 1e-15) return -1.0;
    return var_n / mean_n - 1.0;
}

void qo_photon_counting_dist(const QOState *psi, double *Pn, int max_n) {
    if (!psi || !Pn) return;
    int nmax = (psi->cutoff < max_n) ? psi->cutoff : max_n;
    for (int n = 0; n < nmax; n++)
        Pn[n] = creal(psi->coeffs[n] * conj(psi->coeffs[n]));
    for (int n = nmax; n < max_n; n++) Pn[n] = 0.0;
}

/* Quadrature analysis: <X1>, <X2>, Var(X1), Var(X2) */
QOQuadrature qo_quadrature_analysis(const QOState *psi) {
    QOQuadrature q = {0};
    if (!psi || psi->cutoff < 2) return q;
    int n = psi->cutoff;
    double complex sum_X1 = 0.0, sum_X2 = 0.0;
    for (int i = 0; i < n - 1; i++) {
        double s = sqrt((double)(i + 1));
        double complex ci = psi->coeffs[i], ci1 = psi->coeffs[i+1];
        sum_X1 += conj(ci) * ci1 * (0.5 * s);
        sum_X2 += conj(ci) * ci1 * (0.0 - I * 0.5 * s);
        if (i > 0) {
            double s0 = sqrt((double)i);
            sum_X1 += conj(ci) * psi->coeffs[i-1] * (0.5 * s0);
            sum_X2 += conj(ci) * psi->coeffs[i-1] * (0.0 + I * 0.5 * s0);
        }
    }
    q.X1 = creal(sum_X1); q.X2 = creal(sum_X2);

    /* Compute variances via |X|psi>|^2 */
    QOOperator *X1op = qo_op_quadrature_X1(n);
    QOOperator *X2op = qo_op_quadrature_X2(n);
    if (X1op && X2op) {
        double complex *phi1 = (double complex*)calloc((size_t)n, sizeof(double complex));
        double complex *phi2 = (double complex*)calloc((size_t)n, sizeof(double complex));
        if (phi1 && phi2) {
            for (int i = 0; i < n; i++) {
                phi1[i] = 0.0; phi2[i] = 0.0;
                for (int j = 0; j < n; j++) {
                    phi1[i] += X1op->data[i*n + j] * psi->coeffs[j];
                    phi2[i] += X2op->data[i*n + j] * psi->coeffs[j];
                }
            }
            double n1 = 0.0, n2 = 0.0;
            for (int i = 0; i < n; i++) {
                n1 += creal(phi1[i] * conj(phi1[i]));
                n2 += creal(phi2[i] * conj(phi2[i]));
            }
            q.var_X1 = n1 - q.X1*q.X1;
            q.var_X2 = n2 - q.X2*q.X2;
            if (q.var_X1 < 0.0) q.var_X1 = 0.0;
            if (q.var_X2 < 0.0) q.var_X2 = 0.0;
            free(phi1); free(phi2);
        }
    }
    qo_op_free(X1op); qo_op_free(X2op);
    return q;
}

double qo_quadrature_variance_theta(const QOState *psi, double theta) {
    QOQuadrature q = qo_quadrature_analysis(psi);
    double c = cos(theta), s = sin(theta);
    return c*c * q.var_X1 + s*s * q.var_X2;
}

double qo_squeezing_degree(const QOState *psi) {
    if (!psi) return 0.0;
    QOQuadrature q = qo_quadrature_analysis(psi);
    double vm = (q.var_X1 < q.var_X2) ? q.var_X1 : q.var_X2;
    return qo_squeezing_dB(vm);
}

double qo_squeezing_dB(double var_X) {
    if (var_X < 1e-15) return -100.0;
    return 10.0 * log10(var_X / 0.25);
}

/* Non-classicality tests */
int qo_is_nonclassical(const QOState *psi) {
    if (!psi) return 0;
    QOPhotonStatistics s = qo_photon_statistics(psi);
    if (s.mean_n > 1e-10 && s.g2_zero < 1.0) return 1;
    if (s.mandel_Q < -1e-10) return 1;
    double sq = qo_squeezing_degree(psi);
    if (sq < -0.1) return 1;
    return 0;
}

int qo_is_nonclassical_dm(const QODensityMatrix *dm) {
    if (!dm) return 0;
    QOPhotonStatistics s = qo_dm_photon_statistics(dm);
    if (s.mean_n > 1e-10 && s.g2_zero < 1.0) return 1;
    if (s.mandel_Q < -1e-10) return 1;
    return 0;
}

QONonclassicality qo_classify_state(const QOState *psi) {
    if (!psi) return QO_CLASSICAL;
    QOPhotonStatistics s = qo_photon_statistics(psi);
    double sq = qo_squeezing_degree(psi);
    if (s.mean_n > 1e-10 && s.g2_zero < 1.0) return QO_ANTIBUNCHED;
    if (s.mandel_Q < -1e-10) return QO_SUB_POISSONIAN;
    if (sq < -0.1) return QO_SQUEEZED;
    return QO_CLASSICAL;
}
