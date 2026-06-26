/* quantum_jc.c - Jaynes-Cummings model and cavity QED (L6) */
/* H_JC = hbar*omega_c*a^dag*a + (hbar*omega_a/2)*sigma_z + hbar*g*(a*sigma_+ + a^dag*sigma_-) */
/* Ref: Jaynes & Cummings, Proc. IEEE 51, 89 (1963); Scully & Zubairy Ch.6 */
#include "quantum_optics.h"

QOJCSystem qo_jc_create(double omega_a, double omega_c, double g,
                         double gamma, double kappa) {
    QOJCSystem jc;
    jc.cavity.omega_c = omega_c;
    jc.cavity.kappa = kappa;
    jc.cavity.g_coupling = g;
    jc.cavity.n_thermal = 0.0;
    jc.atom.omega_a = omega_a;
    jc.atom.gamma = gamma;
    jc.atom.gamma_phi = 0.0;
    jc.detuning = omega_a - omega_c;
    jc.n_exc_max = 64;
    return jc;
}

/* Compute JC eigenenergies for n=0..n_max.
 * The JC ladder: for each n, two dressed states with energies:
 * E_{n,+/-} = hbar*omega_c*(n+1) +/- (hbar/2)*sqrt(Delta^2 + 4*g^2*(n+1))
 * (referenced to ground state |g,0> at E=0) */
void qo_jc_eigenstates(const QOJCSystem *jc, int n_max, double *energies) {
    if (!jc || !energies) return;
    double Delta = jc->detuning;
    double g = jc->cavity.g_coupling;
    double omega_c = jc->cavity.omega_c;

    /* Ground state |g,0> energy */
    energies[0] = 0.0;
    int idx = 1;
    for (int n = 0; n < n_max && idx <= n_max; n++) {
        double rabi_n = sqrt(Delta*Delta + 4.0 * g*g * (double)(n+1));
        energies[idx++] = QO_HBAR * (omega_c * (double)(n+1) - 0.5 * rabi_n);
        energies[idx++] = QO_HBAR * (omega_c * (double)(n+1) + 0.5 * rabi_n);
    }
}

/* Vacuum Rabi frequency: Omega_0 = 2g (on resonance, n=0) */
double qo_jc_vacuum_rabi_freq(const QOJCSystem *jc) {
    if (!jc) return 0.0;
    return 2.0 * jc->cavity.g_coupling;
}

/* Rabi frequency for n-th excitation manifold */
double qo_jc_dressed_freq(const QOJCSystem *jc, int n) {
    if (!jc) return 0.0;
    double D = jc->detuning;
    double g = jc->cavity.g_coupling;
    return sqrt(D*D + 4.0 * g*g * (double)(n+1));
}

/* Time evolution of JC population: probability of atom in excited state.
 * For initially excited atom with field in Fock state |n>:
 * P_e(t) = cos^2(g * sqrt(n+1) * t)  (on resonance) */
void qo_jc_population(const QOJCSystem *jc, double t, int init_excited,
                       QOState *field, double *pe) {
    if (!jc || !field || !pe) return;
    double g = jc->cavity.g_coupling;
    double D = jc->detuning;
    double sum_pe = 0.0;

    for (int n = 0; n < field->cutoff; n++) {
        double pn = creal(field->coeffs[n] * conj(field->coeffs[n]));
        if (pn < 1e-15) continue;
        double Omega_n = sqrt(D*D + 4.0 * g*g * (double)n);
        if (init_excited) {
            /* P_e(t) for initially excited atom, field in |n> */
            double cos_term = cos(0.5 * Omega_n * t);
            double sin_term = sin(0.5 * Omega_n * t);
            sum_pe += pn * (cos_term*cos_term
                           + (D*D)/(Omega_n*Omega_n + 1e-30) * sin_term*sin_term);
        } else {
            /* Atom initially in ground state */
            double sin_term = sin(0.5 * Omega_n * t);
            sum_pe += pn * (4.0*g*g*(double)n/(Omega_n*Omega_n + 1e-30)) * sin_term*sin_term;
        }
    }
    *pe = sum_pe;
}

/* JC collapse and revival for coherent state field.
 * n_bar: average photon number, t_max: evolution time, n_steps: time points.
 * Stores P_e(t) at each time point. */
void qo_jc_collapse_revival(const QOJCSystem *jc, double n_bar,
                              double t_max, int n_steps,
                              double *times, double *pe) {
    if (!jc || !times || !pe || n_steps <= 0) return;
    (void)jc->cavity.g_coupling;
    double dt = t_max / (double)(n_steps - 1);
    int cutoff = 64;

    QOState *field = qo_coherent(sqrt(n_bar) + 0.0*I, cutoff);
    if (!field) return;

    for (int i = 0; i < n_steps; i++) {
        times[i] = (double)i * dt;
        double pe_i = 0.0;
        qo_jc_population(jc, times[i], 1, field, &pe_i);
        pe[i] = pe_i;
    }
    qo_state_free(field);
}

/* ================================================================
 * L6: Spontaneous emission: Weisskopf-Wigner theory
 * Einstein A and B coefficients, Purcell factor, vacuum Rabi splitting
 * ================================================================ */

/* Weisskopf-Wigner spontaneous emission rate:
 * Gamma = (omega_a^3 * |d|^2) / (3*pi*eps0*hbar*c^3)
 * where d is the dipole matrix element [C*m] */
double qo_weisskopf_wigner_rate(double dipole_moment, double omega_a) {
    if (omega_a <= 0.0 || dipole_moment <= 0.0) return 0.0;
    double d2 = dipole_moment * dipole_moment;
    return (omega_a * omega_a * omega_a * d2)
           / (3.0 * M_PI * QO_EPS0 * QO_HBAR * QO_C * QO_C * QO_C);
}

/* Einstein A coefficient (spontaneous emission):
 * A_21 = (omega_a^3 * |mu_12|^2) / (3*pi*eps0*hbar*c^3)
 * Units: [1/s]. Same formula as Weisskopf-Wigner. */
double qo_einstein_A_coeff(double dipole_moment, double omega_a) {
    return qo_weisskopf_wigner_rate(dipole_moment, omega_a);
}

/* Einstein B coefficient (stimulated absorption/emission):
 * B_12 = (pi * |mu_12|^2) / (3 * eps0 * hbar^2)
 * B_21 = B_12 (for non-degenerate levels) */
double qo_einstein_B_coeff(double dipole_moment, double omega_a) {
    (void)omega_a;
    double mu2 = dipole_moment * dipole_moment;
    return (M_PI * mu2) / (3.0 * QO_EPS0 * QO_HBAR * QO_HBAR);
}

/* Purcell factor: enhancement of spontaneous emission in a cavity.
 * F_P = (3/(4*pi^2)) * (lambda/n)^3 * (Q/V)
 * where Q = omega_c/kappa is quality factor, V is mode volume.
 * Here we use: F_P = 3*Q*lambda^3/(4*pi^2*V)
 * For a cavity: F_P ~ (3/4pi^2) * (lambda^3/V) * Q */
double qo_purcell_factor(const QOCavityMode *cav, double dipole_moment) {
    (void)dipole_moment;
    if (!cav || cav->kappa <= 0.0) return 1.0;
    double lambda = 2.0 * M_PI * QO_C / cav->omega_c;
    double Q = cav->omega_c / cav->kappa;
    /* Estimate mode volume as (lambda/2)^3 for a simple Fabry-Perot */
    double V_mode = lambda * lambda * lambda / 8.0;
    double Fp = (3.0 / (4.0 * M_PI * M_PI)) * (lambda*lambda*lambda / V_mode) * Q;
    return Fp > 1.0 ? Fp : 1.0;
}

/* Vacuum Rabi splitting in frequency units.
 * On resonance (Delta=0), transmission spectrum peaks at omega_c +/- g.
 * Observable when g > (kappa+gamma)/4 (strong coupling regime).
 * Splitting magnitude = 2*g (peak-to-peak). */
double qo_vacuum_rabi_splitting(const QOCavityMode *cav) {
    if (!cav) return 0.0;
    return 2.0 * cav->g_coupling;
}

/* ================================================================
 * L6: Spontaneous Parametric Down-Conversion (SPDC)
 * Two-mode squeezed state: exp(g * a1^dag a2^dag - g* * a1 a2)|0,0>
 * Photon number correlation: <n1> = <n2> = sinh^2(g*t)
 * ================================================================ */

QOState* qo_spdc_two_mode(double g_spdc, double pump_amp, int cutoff) {
    /* Creates a two-mode squeezed state in a single-mode representation.
     * Effective squeezing parameter r = g_spdc * pump_amp.
     * The two-mode state maps to a single-mode thermal-like state after
     * tracing out one mode: rho_A = sum (tanh(r))^(2n)/cosh^2(r) |n><n| */
    double r_eff = g_spdc * pump_amp;
    /* Return a thermal-like state with n_bar = sinh^2(r_eff) */
    double n_bar = sinh(r_eff) * sinh(r_eff);
    return qo_thermal(n_bar, cutoff);
}

/* Parametric amplifier: amplifies one quadrature while deamplifying the other.
 * Output: a_out = cosh(g) * a_in + sinh(g) * a_in^dag
 * Phase-sensitive gain: G = cosh^2(g) for amplified quadrature. */
void qo_parametric_amplifier(double g, double t, const QOState *in, QOState *out) {
    if (!in || !out) return;
    double r_eff = g * t;
    (void)cosh(r_eff); (void)sinh(r_eff);
    int n = (in->cutoff < out->cutoff) ? in->cutoff : out->cutoff;

    /* Simplified model: scale coefficients by gain.
     * Full transformation: b = ch*a + sh*a^dag, b^dag = sh*a + ch*a^dag.
     * For Fock state input, apply squeezing transformation. */
    QOOperator *S = qo_op_squeezing(r_eff, 0.0, n);
    if (!S) return;

    /* Apply S to input state: |out> ~ S|in> */
    for (int i = 0; i < n; i++) {
        out->coeffs[i] = 0.0;
        for (int j = 0; j < n; j++)
            out->coeffs[i] += S->data[i*n + j] * in->coeffs[j];
    }
    qo_op_free(S);
    qo_normalize(out);
}
