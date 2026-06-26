/* quantum_wigner.c - Wigner function computation (L3) */
/* W(q,p) = (1/2pi) int dy <q+y/2|rho|q-y/2> exp(-ipy) */
/* Non-classicality: W < 0 => quantum signature */
/* Ref: Schleich, "Quantum Optics in Phase Space" (2001) */
#include "quantum_optics.h"

/* Compute Wigner function for a pure state in Fock basis.
 * W(q,p) = sum_{m,n} c_m* c_n W_{mn}(q,p)
 * where W_{mn}(q,p) are the Wigner functions of |m><n|.
 * For numerical computation, use the formula:
 * W(q,p) = (1/pi) sum_n (-1)^n <q,p|n><n|q,p> */
void qo_wigner_compute_pure(const QOState *psi, QOWignerGrid *wg) {
    if (!psi || !wg) return;
    int N = wg->ngrid;
    for (int iq = 0; iq < N; iq++) {
        double q = wg->q_min + (double)iq * wg->dq;
        for (int ip = 0; ip < N; ip++) {
            double p = wg->p_min + (double)ip * wg->dp;
            double W_val = 0.0;

            /* W(q,p) = (2/pi) sum_{m,n} c_m* c_n (-1)^n sqrt(n!/m!) 
             *          (sqrt(2)(q+ip))^(m-n) exp(-(q^2+p^2)) L_n^(m-n)(2(q^2+p^2)) */
            double r2 = q*q + p*p;
            double complex beta = sqrt(2.0) * (q + I*p);

            for (int m = 0; m < psi->cutoff; m++) {
                double cm_mag = cabs(psi->coeffs[m]);
                if (cm_mag < 1e-15) continue;
                for (int n = 0; n < psi->cutoff; n++) {
                    double cn_mag = cabs(psi->coeffs[n]);
                    if (cn_mag < 1e-15) continue;
                    int k = m - n;
                    double sign = (n % 2 == 0) ? 1.0 : -1.0;
                    /* Compute W_{mn} */
                    double complex term = conj(psi->coeffs[m]) * psi->coeffs[n];
                    /* Calculate associated Laguerre contribution */
                    double L_val = 1.0;
                    if (n > 0 && r2 > 0.0) {
                        /* L_n^(k)(2r^2) via recurrence */
                        int kk = (k > 0) ? k : -k;
                        L_val = 0.0;
                        for (int j = 0; j <= n; j++) {
                            double ln_binom = qo_factorial_ln(n+kk) - qo_factorial_ln(n-j)
                                            - qo_factorial_ln(kk+j) - qo_factorial_ln(j);
                            double t = exp(ln_binom + (double)j * log(2.0*r2 + 1e-300));
                            if (j % 2 == 1) t = -t;
                            L_val += t;
                        }
                    }
                    /* Prefactor: sqrt(n!/m!) depends on m,n ordering */
                    double ln_pref = 0.5 * (qo_factorial_ln(n) - qo_factorial_ln(m));
                    double pref = exp(ln_pref);
                    /* beta^(m-n) factor */
                    double complex beta_pow = 1.0 + 0.0*I;
                    if (k > 0) for (int j = 0; j < k; j++) beta_pow *= beta;
                    else if (k < 0) for (int j = 0; j < -k; j++) beta_pow /= beta;
                    double complex contrib = term * sign * pref * L_val * beta_pow;
                    W_val += creal(contrib);
                }
            }
            W_val *= (2.0 / M_PI) * exp(-r2);
            wg->W[iq * N + ip] = W_val;
        }
    }
}

/* Compute Wigner function for a mixed state (density matrix).
 * W(q,p) = sum_{m,n} rho_{nm} W_{mn}(q,p) */
void qo_wigner_compute(const QODensityMatrix *dm, QOWignerGrid *wg) {
    if (!dm || !wg) return;
    int N = wg->ngrid, nc = dm->cutoff;
    for (int iq = 0; iq < N; iq++) {
        double q = wg->q_min + (double)iq * wg->dq;
        for (int ip = 0; ip < N; ip++) {
            double p = wg->p_min + (double)ip * wg->dp;
            double r2 = q*q + p*p;
            double complex beta = sqrt(2.0) * (q + I*p);
            double W_val = 0.0;

            for (int m = 0; m < nc; m++) {
                for (int n = 0; n < nc; n++) {
                    double complex rho_nm = dm->data[n * nc + m];
                    if (cabs(rho_nm) < 1e-15) continue;
                    int k = m - n;
                    double sign = (n % 2 == 0) ? 1.0 : -1.0;
                    double L_val = 1.0;
                    if (n > 0 && r2 > 0.0) {
                        int kk = (k > 0) ? k : -k;
                        L_val = 0.0;
                        for (int j = 0; j <= n; j++) {
                            double ln_binom = qo_factorial_ln(n+kk) - qo_factorial_ln(n-j)
                                            - qo_factorial_ln(kk+j) - qo_factorial_ln(j);
                            double t = exp(ln_binom + (double)j * log(2.0*r2 + 1e-300));
                            if (j % 2 == 1) t = -t;
                            L_val += t;
                        }
                    }
                    double ln_pref = 0.5 * (qo_factorial_ln(n) - qo_factorial_ln(m));
                    double pref = exp(ln_pref);
                    double complex beta_pow = 1.0 + 0.0*I;
                    if (k > 0) for (int j = 0; j < k; j++) beta_pow *= beta;
                    else if (k < 0) for (int j = 0; j < -k; j++) beta_pow /= beta;
                    double complex contrib = rho_nm * sign * pref * L_val * beta_pow;
                    W_val += creal(contrib);
                }
            }
            W_val *= (2.0 / M_PI) * exp(-r2);
            wg->W[iq * N + ip] = W_val;
        }
    }
}

/* Detect negativity in Wigner function: non-classicality signature */
int qo_wigner_has_negativity(const QOWignerGrid *wg) {
    if (!wg) return 0;
    int N = wg->ngrid;
    for (int i = 0; i < N * N; i++)
        if (wg->W[i] < -1e-10) return 1;
    return 0;
}

double qo_wigner_min(const QOWignerGrid *wg) {
    if (!wg || wg->ngrid <= 0) return 0.0;
    double wmin = wg->W[0];
    for (int i = 1; i < wg->ngrid * wg->ngrid; i++)
        if (wg->W[i] < wmin) wmin = wg->W[i];
    return wmin;
}

double qo_wigner_max(const QOWignerGrid *wg) {
    if (!wg || wg->ngrid <= 0) return 0.0;
    double wmax = wg->W[0];
    for (int i = 1; i < wg->ngrid * wg->ngrid; i++)
        if (wg->W[i] > wmax) wmax = wg->W[i];
    return wmax;
}

/* ================================================================
 * Additional Wigner function utilities
 * ================================================================ */

/* Compute Wigner function at a single point (q,p) for pure state.
 * More efficient than computing the full grid for spot checks. */
double qo_wigner_at_point(const QOState *psi, double q, double p) {
    if (!psi) return 0.0;
    double r2 = q*q + p*p;
    double complex beta = sqrt(2.0) * (q + I*p);
    double W = 0.0;
    for (int m = 0; m < psi->cutoff; m++) {
        double cm = cabs(psi->coeffs[m]);
        if (cm < 1e-15) continue;
        for (int n = 0; n < psi->cutoff; n++) {
            double cn = cabs(psi->coeffs[n]);
            if (cn < 1e-15) continue;
            int k = m - n, kk = (k > 0) ? k : -k;
            double sign = (n % 2 == 0) ? 1.0 : -1.0;
            double complex term = conj(psi->coeffs[m]) * psi->coeffs[n];
            /* Laguerre value at 2r^2 */
            double L_val = 1.0;
            if (n > 0 && r2 > 0.0) {
                L_val = 0.0;
                for (int j = 0; j <= n; j++) {
                    double ln_b = qo_factorial_ln(n+kk) - qo_factorial_ln(n-j)
                                - qo_factorial_ln(kk+j) - qo_factorial_ln(j);
                    double t = exp(ln_b + (double)j * log(2.0*r2 + 1e-300));
                    if (j % 2 == 1) t = -t;
                    L_val += t;
                }
            }
            double ln_pref = 0.5 * (qo_factorial_ln(n) - qo_factorial_ln(m));
            double pref = exp(ln_pref);
            double complex beta_pow = 1.0 + 0.0*I;
            if (k > 0) for (int j = 0; j < k; j++) beta_pow *= beta;
            else if (k < 0) for (int j = 0; j < -k; j++) beta_pow /= beta;
            W += creal(term * sign * pref * L_val * beta_pow);
        }
    }
    return W * (2.0 / M_PI) * exp(-r2);
}

/* Q function (Husimi distribution) at a point:
 * Q(alpha) = <alpha|rho|alpha>/pi
 * For pure state |psi>: Q = |<alpha|psi>|^2 / pi */
double qo_husimi_Q(const QOState *psi, double complex alpha) {
    if (!psi) return 0.0;
    QOState *coherent = qo_coherent(alpha, psi->cutoff);
    if (!coherent) return 0.0;
    double complex overlap = qo_inner_product(coherent, psi);
    qo_state_free(coherent);
    return cabs(overlap) * cabs(overlap) / M_PI;
}

/* P representation check: a state is classical if its P function
 * is a positive probability distribution. The P function is highly singular
 * for non-classical states. This function returns 1 if the state passes
 * a simplified P-representation positivity test. */
int qo_P_representation_positive(const QOState *psi) {
    if (!psi) return 1;
    /* Check Mandel Q: Q < 0 => no positive P representation */
    QOPhotonStatistics stats = qo_photon_statistics(psi);
    if (stats.mandel_Q < -1e-10) return 0;
    /* Check antibunching: g2 < 1 => no positive P */
    if (stats.mean_n > 1e-10 && stats.g2_zero < 1.0) return 0;
    return 1;
}
