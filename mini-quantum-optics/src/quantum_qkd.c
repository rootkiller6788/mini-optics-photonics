/* quantum_qkd.c - Quantum Key Distribution (L8 Advanced) */
/* BB84, E91, decoy states, secret key rates */
/* Ref: Gisin et al., RMP 74, 145 (2002); Scarani et al., RMP 81, 1301 (2009) */
#include "quantum_optics.h"

/* ================================================================
 * BB84 Protocol (Bennett & Brassard 1984)
 * ================================================================ */

/* BB84 Quantum Bit Error Rate (QBER) analysis.
 * For intercept-resend attack: QBER = 25% (eavesdropper introduces errors).
 * Secure key rate: R = 1 - 2*h(QBER) where h is binary entropy.
 * Threshold: QBER < 11% for positive key rate. */
double qo_bb84_error_rate(double qber) {
    /* h(QBER) = -QBER*log2(QBER) - (1-QBER)*log2(1-QBER) */
    if (qber <= 0.0) return 0.0;
    if (qber >= 0.5) return 1.0;
    double h2 = -qber * log2(qber) - (1.0 - qber) * log2(1.0 - qber);
    return h2;
}

/* BB84 secret key rate: R = 1 - 2*h(QBER).
 * After error correction and privacy amplification.
 * Positive key rate requires QBER < 11.0%. */
double qo_bb84_key_rate(double qber, double loss_dB, double dark_count_rate) {
    double h_qber = qo_bb84_error_rate(qber);
    double raw_rate = 1.0 - 2.0 * h_qber;
    if (raw_rate <= 0.0) return 0.0;
    /* Account for channel loss: transmission T = 10^(-loss_dB/10) */
    double T = pow(10.0, -loss_dB / 10.0);
    /* Dark count probability reduces key rate */
    double dark_prob = dark_count_rate * 1e-9; /* per gate */
    /* Effective key rate */
    double rate = raw_rate * T * (1.0 - dark_prob);
    return rate > 0.0 ? rate : 0.0;
}

/* BB84 secret key rate with finite-key corrections.
 * R_secret = q * (-QBER*log2(QBER) - (1-QBER)*log2(1-QBER)
 *                  + (1-QBER)*log2(1-QBER) - leak_EC)
 * where q = 1/2 (basis reconciliation factor). */
double qo_bb84_secret_key_rate(double transmittance, double qber) {
    if (qber <= 0.0) qber = 0.001;
    if (qber >= 0.5) return 0.0;
    double q = 0.5; /* BB84 basis reconciliation factor */
    double h_qber = qo_bb84_error_rate(qber);
    /* Leakage from error correction: f_EC * h(QBER), f_EC ~ 1.2 */
    double leak_EC = 1.2 * h_qber;
    double rate = q * transmittance * (1.0 - h_qber - leak_EC);
    return rate > 0.0 ? rate : 0.0;
}

/* ================================================================
 * E91 Protocol (Ekert 1991) - Entanglement-based QKD
 * ================================================================ */

/* Bell violation as a measure of security in E91.
 * S > 2 indicates entanglement and thus security against
 * individual eavesdropping attacks. */
double qo_ekert91_bell_violation(const QOEPRState *epr) {
    if (!epr) return 0.0;
    /* Max CHSH for this EPR state */
    double Smax = qo_chsh_S_max(epr);
    /* Violation = max(0, S - 2) */
    return (Smax > 2.0) ? (Smax - 2.0) : 0.0;
}

/* ================================================================
 * Decoy state protocol (Hwang 2003, Lo et al. 2005)
 * ================================================================ */

/* Decoy state key rate: secure key generation rate using decoy states
 * to defeat photon-number-splitting (PNS) attacks.
 * mu: signal state mean photon number
 * nu: decoy state mean photon number (nu < mu)
 * transmittance: channel transmission including detector efficiency */
double qo_decoy_state_key_rate(double mu, double nu, double transmittance) {
    if (mu <= 0.0 || nu <= 0.0 || transmittance <= 0.0) return 0.0;
    if (nu >= mu) return 0.0; /* Decoy must have lower intensity */

    /* Single-photon yield: Y1 = probability of detection given single photon sent */
    double Y1 = 1.0 - exp(-transmittance); /* Simplified model */
    /* Single-photon QBER: e1 */
    double e1 = 0.01; /* Typical optical misalignment error ~1% */

    /* Gain of signal state: Q_mu */
    double Q_mu = 1.0 - exp(-mu * transmittance);
    /* Gain of decoy state: Q_nu */
    double Q_nu = 1.0 - exp(-nu * transmittance);

    /* Single-photon gain lower bound from decoy analysis:
     * Q1 >= (mu^2 * exp(-nu) * Q_nu - nu^2 * exp(-mu) * Q_mu)
     *       / (mu*nu*(mu-nu)) * exp(mu) */
    double num = mu*mu * exp(-nu) * Q_nu - nu*nu * exp(-mu) * Q_mu;
    double den = mu * nu * (mu - nu);
    double Q1_lower = (den > 1e-15) ? num / den * exp(mu) : 0.0;
    if (Q1_lower < 0.0) Q1_lower = 0.0;

    /* Key rate: R >= q * (-Q_mu * f_EC * h(E_mu) + Q1 * (1 - h(e1))) */
    double q = 0.5;
    double h_emu = qo_bb84_error_rate(0.05); /* 5% QBER assumption */
    double f_EC = 1.2;
    double R = q * (-Q_mu * f_EC * h_emu + Q1_lower * (1.0 - qo_bb84_error_rate(e1)));
    return R > 0.0 ? R : 0.0;
}

/* ================================================================
 * Additional QKD protocol analysis
 * ================================================================ */

/* B92 protocol (Bennett 1992): simpler two-state protocol.
 * Uses non-orthogonal states |0> and |+> = (|0>+|1>)/sqrt(2).
 * Key rate: R = 1 - 2*h(QBER) at half the efficiency of BB84. */
double qo_b92_key_rate(double qber, double transmittance) {
    double h_qber = qo_bb84_error_rate(qber);
    double rate = 0.5 * transmittance * (1.0 - 2.0 * h_qber);
    return rate > 0.0 ? rate : 0.0;
}

/* SARG04 protocol: modification of BB84 to defeat PNS attacks.
 * Uses non-orthogonal states in the same bases as BB84.
 * Key rate: R >= (1/2) * (-Q_mu*h(E_mu) + Q1*[1-h(e1)])
 * where Q1 is the single-photon gain. */
double qo_sarg04_key_rate(double mu, double transmittance, double qber) {
    double Q_mu = 1.0 - exp(-mu * transmittance);
    double Q1 = mu * exp(-mu) * transmittance;
    double q = 0.5;
    double h_emu = qo_bb84_error_rate(qber);
    double e1 = 0.01;
    double rate = q * (-Q_mu * 1.2 * h_emu + Q1 * (1.0 - qo_bb84_error_rate(e1)));
    return rate > 0.0 ? rate : 0.0;
}

/* Information-theoretic security bound for QKD.
 * Secret key rate lower bound: R >= I(A:B) - I(A:E)
 * where I(A:B) = 1 - h(QBER) and I(A:E) = h(QBER + Delta)
 * Holevo bound limits eavesdropper information. */
double qo_holevo_bound(double qber, double excess_noise) {
    double chi_BE = qo_bb84_error_rate(qber + excess_noise);
    double I_AB = 1.0 - qo_bb84_error_rate(qber);
    return I_AB - chi_BE > 0.0 ? I_AB - chi_BE : 0.0;
}

/* Device-independent QKD: security from Bell violation alone.
 * Key rate: R >= 1 - h((1+S/2/sqrt(2))/2) - leak_EC
 * where S is the CHSH parameter.
 * Valid only when S > 2 (Bell violation observed). */
double qo_diqkd_key_rate(double chsh_S, double qber) {
    if (chsh_S <= 2.0) return 0.0;
    double Q = (1.0 + chsh_S / (2.0 * sqrt(2.0))) / 2.0;
    if (Q > 1.0) Q = 1.0;
    if (Q < 0.5) Q = 0.5;
    double h_Q = qo_bb84_error_rate(Q);
    double h_qber = qo_bb84_error_rate(qber);
    return 1.0 - h_Q - 1.2 * h_qber > 0.0 ? 1.0 - h_Q - 1.2 * h_qber : 0.0;
}

/* Twin-field QKD (TF-QKD): beats the PLOB bound without repeaters.
 * Rate scales as sqrt(transmission) rather than transmission.
 * R_TF ~ sqrt(T) / 2. Positive key rate beyond 500 km. */
double qo_tf_qkd_key_rate(double distance_km, double attenuation_dB_per_km) {
    double T = pow(10.0, -attenuation_dB_per_km * distance_km / 10.0);
    return 0.5 * sqrt(T);
}
