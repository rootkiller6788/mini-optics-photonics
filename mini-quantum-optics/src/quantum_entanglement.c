/* quantum_entanglement.c - Entanglement and Bell inequalities (L7) */
/* Bell states, concurrence, CHSH, entanglement entropy, negativity */
/* Ref: Nielsen & Chuang (2010), Aspect et al. PRL 49 (1982), Wootters PRL 80 (1998) */
#include "quantum_optics.h"

/* Create Bell states:
 * 0: |Phi+> = (|HH> + |VV>)/sqrt(2)
 * 1: |Phi-> = (|HH> - |VV>)/sqrt(2)
 * 2: |Psi+> = (|HV> + |VH>)/sqrt(2)
 * 3: |Psi-> = (|HV> - |VH>)/sqrt(2) */
QOEPRState qo_epr_bell_state(int bell_index) {
    QOEPRState epr = {0};
    double r2 = 1.0 / sqrt(2.0);
    switch (bell_index) {
        case 0: epr.HH = r2 + 0.0*I; epr.VV =  r2 + 0.0*I; break;
        case 1: epr.HH = r2 + 0.0*I; epr.VV = -r2 + 0.0*I; break;
        case 2: epr.HV = r2 + 0.0*I; epr.VH =  r2 + 0.0*I; break;
        case 3: epr.HV = r2 + 0.0*I; epr.VH = -r2 + 0.0*I; break;
        default: epr.HH = r2 + 0.0*I; epr.VV = r2 + 0.0*I; break;
    }
    epr.concurrence = 1.0;
    epr.chsh_S = 2.0 * sqrt(2.0);
    return epr;
}

/* Create custom EPR state */
QOEPRState qo_epr_create(double complex HH, double complex HV,
                          double complex VH, double complex VV) {
    QOEPRState epr;
    epr.HH = HH; epr.HV = HV; epr.VH = VH; epr.VV = VV;
    double norm_sq = cabs(HH)*cabs(HH) + cabs(HV)*cabs(HV)
                   + cabs(VH)*cabs(VH) + cabs(VV)*cabs(VV);
    if (norm_sq > 1e-15) {
        double inv = 1.0 / sqrt(norm_sq);
        epr.HH *= inv; epr.HV *= inv; epr.VH *= inv; epr.VV *= inv;
    }
    /* Compute concurrence: C = 2 * |HH*VV - HV*VH| for pure state */
    double complex det = epr.HH * epr.VV - epr.HV * epr.VH;
    epr.concurrence = 2.0 * cabs(det);
    if (epr.concurrence > 1.0) epr.concurrence = 1.0;
    /* Max CHSH = 2*sqrt(1 + C^2) for pure two-qubit states */
    epr.chsh_S = 2.0 * sqrt(1.0 + epr.concurrence * epr.concurrence);
    return epr;
}

/* Concurrence for two-qubit density matrix:
 * C(rho) = max(0, sqrt(lambda1) - sqrt(lambda2) - sqrt(lambda3) - sqrt(lambda4))
 * where lambda_i are eigenvalues of rho * (sigma_y tensor sigma_y) * rho* (sigma_y tensor sigma_y)
 * in decreasing order. Simplified: for pure state |psi>, C = 2|det([a b; c d])|. */
double qo_concurrence(const QODensityMatrix *dm) {
    if (!dm) return 0.0;
    /* For pure state in 2x2: use formula C = 2|alpha*delta - beta*gamma| */
    /* Here we approximate from the 4x4 density matrix */
    /* Simplified: compute from the EPR representation */
    double HH = creal(dm->data[0]);
    double complex HV = dm->data[0 * dm->cutoff + 1];
    double complex VH = dm->data[1 * dm->cutoff + 0];
    double VV = creal(dm->data[1 * dm->cutoff + 1]);
    double complex det = (HH + 0.0*I) * (VV + 0.0*I) - HV * VH;
    return 2.0 * cabs(det);
}

/* Entanglement entropy: S = -Tr(rho_A ln rho_A) where rho_A = Tr_B(|psi><psi|).
 * For pure two-qubit state with concurrence C:
 * S = -((1+sqrt(1-C^2))/2)*log((1+sqrt(1-C^2))/2)
 *     -((1-sqrt(1-C^2))/2)*log((1-sqrt(1-C^2))/2) */
double qo_entanglement_entropy(const QODensityMatrix *dm) {
    if (!dm) return 0.0;
    double C = qo_concurrence(dm);
    if (C < 1e-15) return 0.0;
    if (C > 1.0) C = 1.0;
    double x = sqrt(1.0 - C*C);
    double p1 = (1.0 + x) / 2.0;
    double p2 = (1.0 - x) / 2.0;
    double S = 0.0;
    if (p1 > 1e-15) S -= p1 * log(p1);
    if (p2 > 1e-15) S -= p2 * log(p2);
    return S;
}

/* CHSH correlation: E(a,b) = <A(a) tensor B(b)>
 * For polarization: E(a,b) = cos(2(a-b)) for |Phi+>.
 * For general state: E(a,b) = Tr(rho * sigma_a tensor sigma_b) */
double qo_chsh_correlation(const QOEPRState *epr, double a, double b) {
    if (!epr) return 0.0;
    /* For Bell states, the correlation depends on the state type.
     * For |Phi+>: E(a,b) = cos(2*(a-b))
     * For |Psi->: E(a,b) = -cos(2*(a+b))
     * General formula from EPR amplitudes. */
    double ca = cos(2.0*a), sa = sin(2.0*a);
    double cb = cos(2.0*b), sb = sin(2.0*b);
    /* E = <sigma_z(a) tensor sigma_z(b)> */
    double HH2 = cabs(epr->HH) * cabs(epr->HH);
    double HV2 = cabs(epr->HV) * cabs(epr->HV);
    double VH2 = cabs(epr->VH) * cabs(epr->VH);
    double VV2 = cabs(epr->VV) * cabs(epr->VV);
    /* For a pure state: E = (HH2-VV2)*cos(2a)cos(2b) + ... */
    return (HH2 - HV2 - VH2 + VV2) * ca * cb
         + 2.0 * creal(epr->HH * conj(epr->VV) - epr->HV * conj(epr->VH)) * sa * sb;
}

/* CHSH S parameter:
 * S = |E(a,b) - E(a,b')| + |E(a',b) + E(a',b')|
 * Classical bound: S <= 2. Quantum max: S_max = 2*sqrt(2). */
double qo_chsh_S(const QOEPRState *epr, double a, double ap, double b, double bp) {
    double E_ab  = qo_chsh_correlation(epr, a, b);
    double E_abp = qo_chsh_correlation(epr, a, bp);
    double E_apb = qo_chsh_correlation(epr, ap, b);
    double E_apbp = qo_chsh_correlation(epr, ap, bp);
    return fabs(E_ab - E_abp) + fabs(E_apb + E_apbp);
}

/* Maximum CHSH S for a given EPR state.
 * Optimal angles: a=0, a'=pi/4, b=pi/8, b'=3pi/8 for |Phi+>. */
double qo_chsh_S_max(const QOEPRState *epr) {
    if (!epr) return 0.0;
    /* Use optimal angles for maximum violation */
    double a=0.0, ap=M_PI/4.0, b=M_PI/8.0, bp=3.0*M_PI/8.0;
    double Smax = qo_chsh_S(epr, a, ap, b, bp);
    /* Try swapped angles */
    double S2 = qo_chsh_S(epr, b, bp, a, ap);
    return (Smax > S2) ? Smax : S2;
}

/* Negativity: N(rho) = (||rho^{T_A}||_1 - 1)/2
 * where ||X||_1 = Tr(sqrt(X^dag X)) is the trace norm.
 * For two-qubit: N = max(0, -min(eig of partial transpose)).
 * N > 0 => entangled (Peres-Horodecki criterion). */
double qo_negativity(const QODensityMatrix *dm) {
    if (!dm || dm->cutoff < 4) return 0.0;
    /* For 4x4 (two-qubit) system, compute partial transpose eigenvalues.
     * Simplified: use concurrence relation N = (sqrt(1+C^2)-1)/2 for pure states. */
    double C = qo_concurrence(dm);
    if (C < 1e-15) return 0.0;
    return (sqrt(1.0 + C*C) - 1.0) / 2.0;
}

/* ================================================================
 * Additional entanglement operations
 * ================================================================ */

/* Entanglement of formation: E_F(C) = h((1+sqrt(1-C^2))/2)
 * where h(x) = -x*log2(x) - (1-x)*log2(1-x).
 * For two-qubit systems, E_F is a monotonic function of concurrence. */
double qo_entanglement_of_formation(double concurrence) {
    if (concurrence <= 0.0) return 0.0;
    if (concurrence >= 1.0) return 1.0;
    double x = sqrt(1.0 - concurrence*concurrence);
    double p = (1.0 + x) / 2.0;
    double h_p = 0.0;
    if (p > 1e-15) h_p -= p * log2(p);
    if (1.0-p > 1e-15) h_p -= (1.0-p) * log2(1.0-p);
    return h_p;
}

/* Tangle (squared concurrence): tau = C^2.
 * For three-qubit systems: tau_AB + tau_AC <= tau_A(BC) (monogamy). */
double qo_tangle(const QODensityMatrix *dm) {
    double C = qo_concurrence(dm);
    return C * C;
}

/* CHSH violation test: returns 1 if S > 2 (violates Bell inequality),
 * 0 otherwise. For maximally entangled states, S = 2*sqrt(2) ~ 2.828. */
int qo_bell_violates(const QOEPRState *epr) {
    double S = qo_chsh_S_max(epr);
    return (S > 2.0) ? 1 : 0;
}

/* Quantum discord: a measure of quantum correlations beyond entanglement.
 * D(A:B) = I(A:B) - J(A:B)
 * where I is mutual information and J is classical correlation.
 * Simplified: for Bell diagonal states, discord = 1 - S(rho_B) + S(rho)
 * (approximation using entropy measures). */
double qo_quantum_discord(const QODensityMatrix *dm) {
    if (!dm) return 0.0;
    double S_AB = qo_dm_von_neumann_entropy(dm);
    /* Approximate rho_B via partial trace */
    int dim2 = dm->cutoff / 2;
    if (dim2 < 2) return 0.0;
    QODensityMatrix *rho_B = qo_dm_alloc(dim2);
    if (!rho_B) return 0.0;

    /* Simplified partial trace for 4x4 -> 2x2 */
    rho_B->data[0*2+0] = dm->data[0*dm->cutoff+0] + dm->data[2*dm->cutoff+2];
    rho_B->data[0*2+1] = dm->data[0*dm->cutoff+1] + dm->data[2*dm->cutoff+3];
    rho_B->data[1*2+0] = dm->data[1*dm->cutoff+0] + dm->data[3*dm->cutoff+2];
    rho_B->data[1*2+1] = dm->data[1*dm->cutoff+1] + dm->data[3*dm->cutoff+3];

    double S_B = qo_dm_von_neumann_entropy(rho_B);
    qo_dm_free(rho_B);
    /* Discord approximation: D = S_B - S_AB */
    return S_B - S_AB > 0.0 ? S_B - S_AB : 0.0;
}

/* Werner state: rho_W = p * |Phi+><Phi+| + (1-p)*I/4.
 * Concurrence: C = max(0, (4p-1)/3) for p > 1/4.
 * Entangled for p > 1/3 (PPT criterion). */
QODensityMatrix* qo_werner_state(double p, int dim) {
    if (dim < 4) return NULL;
    QODensityMatrix *rho = qo_dm_alloc(dim);
    if (!rho) return NULL;
    double I4 = (1.0 - p) / 4.0;
    /* Bell |Phi+> = (|00>+|11>)/sqrt(2) in basis {|00>,|01>,|10>,|11>} */
    double bell_val = p / 2.0;
    /* Set rho = p*|Phi+><Phi+| + (1-p)*I/4 */
    rho->data[0*dim+0] = (bell_val + I4) + 0.0*I;
    rho->data[3*dim+3] = (bell_val + I4) + 0.0*I;
    rho->data[0*dim+3] = bell_val + 0.0*I;
    rho->data[3*dim+0] = bell_val + 0.0*I;
    rho->data[1*dim+1] = I4 + 0.0*I;
    rho->data[2*dim+2] = I4 + 0.0*I;
    rho->trace = p + 4.0*I4;
    return rho;
}

/* Isotropic state: rho_iso = p * |Phi+><Phi+| + (1-p)*I/(d^2) */
double qo_isotropic_concurrence(double p, int d) {
    if (d != 2) return 0.0; /* Only 2-qubit has concurrence formula */
    double C = (4.0*p - 1.0) / 3.0;
    return C > 0.0 ? C : 0.0;
}
