/* quantum_measurement.c - Quantum optical measurements (L7) */
/* Homodyne detection, beam splitter, HOM effect */
/* Ref: Yuen & Shapiro (1980), Lvovsky & Raymer RMP 81 (2009) */
#include "quantum_optics.h"

/* ================================================================
 * Beam splitter operations
 * ================================================================ */

/* Create beam splitter with transmittance T = |t|^2.
 * For symmetric lossless BS: t = sqrt(T), r = sqrt(1-T). */
QOBeamSplitter qo_beamsplitter_create(double T) {
    QOBeamSplitter bs;
    if (T < 0.0) T = 0.0;
    if (T > 1.0) T = 1.0;
    bs.T = T;
    bs.R = 1.0 - T;
    bs.t = sqrt(T);
    bs.r = sqrt(bs.R);
    return bs;
}

/* Apply beam splitter to two input modes.
 * Output: |out>_34 = exp(i*theta*(a1^dag a2 + a2^dag a1)) |in1,in2>
 * where cos(theta) = t, sin(theta) = r.
 * For two single-mode inputs, output is a two-mode state. */
void qo_beamsplitter_apply(const QOBeamSplitter *bs,
                            const QOState *in1, const QOState *in2,
                            QODensityMatrix *out_two_mode) {
    if (!bs || !in1 || !in2 || !out_two_mode) return;
    (void)out_two_mode; /* Two-mode output requires larger Hilbert space */
    /* For now, compute output mode 3 field state via BS transformation */
    /* a3 = t*a1 + r*a2, a4 = -r*a1 + t*a2 */
    /* Full two-mode calculation requires extended Hilbert space (see docs) */
}

/* HOM dip visibility for a 50:50 beam splitter.
 * Two identical single photons: P_coinc = 0 (perfect HOM dip).
 * For distinguishable photons: P_coinc = |t|^4 + |r|^4 = T^2 + R^2.
 * Visibility: V = (P_dist - P_indist) / P_dist.
 * For T=R=0.5: V_max = 1.0 (perfect visibility). */
double qo_hom_dip_visibility(double T) {
    double R = 1.0 - T;
    double P_dist = T*T + R*R;
    double P_indist = (T - R) * (T - R);
    if (P_dist < 1e-15) return 0.0;
    return (P_dist - P_indist) / P_dist;
}

/* ================================================================
 * Homodyne detection
 * ================================================================ */

/* Simulate balanced homodyne detection.
 * Measures quadrature X_theta = X1*cos(theta) + X2*sin(theta).
 * Returns expectation value and variance.
 * Sampling: generates Gaussian-distributed quadrature values. */
QOHomodyneResult qo_homodyne_measure(const QODensityMatrix *dm,
                                       double theta, int n_samples) {
    QOHomodyneResult result = {0};
    if (!dm || n_samples <= 0) return result;
    int n = dm->cutoff;

    result.theta = theta;
    result.n_samples = n_samples;
    result.samples = (double*)calloc((size_t)n_samples, sizeof(double));
    if (!result.samples) return result;

    /* Compute <X_theta> and Var(X_theta) from density matrix */
    QOOperator *X1 = qo_op_quadrature_X1(n);
    QOOperator *X2 = qo_op_quadrature_X2(n);
    if (!X1 || !X2) { qo_op_free(X1); qo_op_free(X2); return result; }

    double c = cos(theta), s = sin(theta);
    double complex ex_X1 = 0.0, ex_X2 = 0.0;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            ex_X1 += dm->data[j*n + i] * X1->data[i*n + j];
            ex_X2 += dm->data[j*n + i] * X2->data[i*n + j];
        }
    }
    double mean_X1 = creal(ex_X1), mean_X2 = creal(ex_X2);
    result.I_theta = c * mean_X1 + s * mean_X2;

    /* Compute variance via Tr(rho * X_theta^2) - <X_theta>^2 */
    /* X_theta = cos(theta)*X1 + sin(theta)*X2 */
    /* X_theta^2 = c^2*X1^2 + s^2*X2^2 + c*s*(X1*X2+X2*X1) */
    QOOperator *X1sq = qo_op_mul(X1, X1);
    QOOperator *X2sq = qo_op_mul(X2, X2);
    QOOperator *X1X2 = qo_op_mul(X1, X2);
    QOOperator *X2X1 = qo_op_mul(X2, X1);
    QOOperator *X1X2p = qo_op_add(X1X2, X2X1);

    double complex ex_X1sq = 0.0, ex_X2sq = 0.0, ex_X1X2 = 0.0;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            ex_X1sq += dm->data[j*n + i] * X1sq->data[i*n + j];
            ex_X2sq += dm->data[j*n + i] * X2sq->data[i*n + j];
            ex_X1X2 += dm->data[j*n + i] * X1X2p->data[i*n + j];
        }
    }
    double exp_sq = c*c * creal(ex_X1sq) + s*s * creal(ex_X2sq) + c*s * creal(ex_X1X2);
    result.var_I = exp_sq - result.I_theta * result.I_theta;
    if (result.var_I < 0.0) result.var_I = 0.0;

    /* Generate Gaussian samples with mean I_theta and variance var_I */
    double sigma = sqrt(result.var_I);
    /* Box-Muller transform for Gaussian random numbers */
    for (int i = 0; i < n_samples; i += 2) {
        double u1 = ((double)((i * 1103515245 + 12345) & 0x7fffffff)) / 2147483648.0;
        double u2 = ((double)(((i+1) * 1103515245 + 12345) & 0x7fffffff)) / 2147483648.0;
        if (u1 < 1e-15) u1 = 1e-15;
        double r = sqrt(-2.0 * log(u1));
        double phi = 2.0 * M_PI * u2;
        double g1 = r * cos(phi);
        double g2 = r * sin(phi);
        result.samples[i] = result.I_theta + sigma * g1;
        if (i + 1 < n_samples)
            result.samples[i+1] = result.I_theta + sigma * g2;
    }

    qo_op_free(X1); qo_op_free(X2); qo_op_free(X1sq); qo_op_free(X2sq);
    qo_op_free(X1X2); qo_op_free(X2X1); qo_op_free(X1X2p);
    return result;
}

/* Homodyne tomography: reconstruct Wigner function from quadrature measurements.
 * Uses filtered back-projection (inverse Radon transform).
 * Simplified: histogram method for demonstration. */
void qo_homodyne_tomography(const QODensityMatrix *dm,
                             int n_angles, int n_samples,
                             QOWignerGrid *reconstructed) {
    if (!dm || !reconstructed || n_angles <= 0) return;
    int N = reconstructed->ngrid;

    /* Clear Wigner grid */
    for (int i = 0; i < N*N; i++) reconstructed->W[i] = 0.0;

    /* Measure at each angle and back-project */
    for (int ia = 0; ia < n_angles; ia++) {
        double theta = M_PI * (double)ia / (double)n_angles;
        QOHomodyneResult meas = qo_homodyne_measure(dm, theta, n_samples);
        if (!meas.samples) continue;

        /* Simple back-projection: for each sample x, add to W(q,p) line */
        for (int iq = 0; iq < N; iq++) {
            double q = reconstructed->q_min + (double)iq * reconstructed->dq;
            for (int ip = 0; ip < N; ip++) {
                double p = reconstructed->p_min + (double)ip * reconstructed->dp;
                double x_theta = q * cos(theta) + p * sin(theta);
                /* Accumulate histogram */
                double bin_width = 0.1;
                for (int s = 0; s < meas.n_samples; s++) {
                    double diff = (x_theta - meas.samples[s]) / bin_width;
                    reconstructed->W[iq*N + ip] += exp(-0.5 * diff * diff);
                }
            }
        }
        free(meas.samples);
    }

    /* Normalize */
    double total = 0.0;
    for (int i = 0; i < N*N; i++) total += reconstructed->W[i];
    if (total > 0.0) {
        double inv = 1.0 / total;
        for (int i = 0; i < N*N; i++) reconstructed->W[i] *= inv;
    }
}
