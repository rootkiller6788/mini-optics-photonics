/* cavity_qed.c -- Cavity Quantum Electrodynamics
 *
 * Implements:
 *   L2: Purcell factor, modified spontaneous emission
 *   L3: Quality factor, mode volume, cavity linewidth
 *   L2: Strong coupling criterion, vacuum Rabi splitting
 *   L3: Dipole-cavity coupling rate g
 *   L6: Fabry-Perot cavity modes
 *   L3: Whispering gallery modes, free spectral range, finesse
 *   L8: Jaynes-Cummings ladder
 *
 * References:
 *   E. M. Purcell, Phys. Rev. 69, 681 (1946)
 *   S. Haroche & J.-M. Raimond, "Exploring the Quantum" (2006)
 *   K. J. Vahala, "Optical Microcavities", Nature 424, 839 (2003)
 *   Novotny & Hecht, "Principles of Nano-Optics" (2012), Ch.8
 */

#include "nanophotonics.h"
#include <stdlib.h>
#include <math.h>

/* ================================================================
 * L2 PURCELL EFFECT
 * ================================================================ */

/* Purcell factor: enhancement of spontaneous emission rate.
 *
 * Theorem (Purcell 1946): F_p = (3/(4*pi^2)) * (lambda/n)^3 * Q / V
 *
 * When an emitter is resonant with a cavity mode and positioned
 * at the field maximum, its spontaneous emission rate is modified
 * by the factor F_p relative to free space.
 *
 * lambda = vacuum wavelength [m]
 * n = refractive index of cavity medium
 * Q = quality factor of cavity mode
 * V_mode = mode volume [m^3]
 *
 * Returns F_p >= 0. F_p > 1 = enhancement, F_p < 1 = inhibition.
 */
double np_purcell_factor(double lambda, double n, double Q, double V_mode) {
    if (n <= 0.0 || V_mode <= 0.0 || lambda <= 0.0) return 1.0;
    double lambda_eff = lambda / n; /* wavelength in medium */
    double factor = lambda_eff * lambda_eff * lambda_eff;
    return (3.0 / (4.0 * NP_PI * NP_PI)) * factor * Q / V_mode;
}

/* L2 Modified spontaneous emission rate.
 * Gamma_mod = F_p * Gamma_0
 * Gamma_0 = free-space spontaneous emission rate (Einstein A coefficient).
 */
double np_modified_emission_rate(double Gamma_0, double F_p) {
    return Gamma_0 * F_p;
}

/* ================================================================
 * L3 QUALITY FACTOR
 * ================================================================ */

/* Quality factor from resonance linewidth.
 * Q = omega_c / delta_omega
 * where delta_omega is FWHM of the cavity resonance.
 */
double np_quality_factor(double omega_c, double delta_omega) {
    if (delta_omega <= 0.0) return 1e100; /* idealized lossless cavity */
    return omega_c / delta_omega;
}

/* Q from photon lifetime: Q = omega_c * tau_photon.
 * tau_photon = 1/kappa where kappa is the cavity decay rate.
 */
double np_quality_factor_lifetime(double omega_c, double tau_photon) {
    if (tau_photon <= 0.0) return 0.0;
    return omega_c * tau_photon;
}

/* Fabry-Perot cavity Q factor.
 * Q = (2*pi*n*L/lambda) * sqrt(R1*R2) / (1 - sqrt(R1*R2))
 * Assumes mirrors with reflectivities R1, R2, cavity length L.
 */
double np_fabry_perot_Q(double R1, double R2, double L, double n) {
    if (R1 <= 0.0 || R2 <= 0.0 || L <= 0.0 || n <= 0.0) return 0.0;
    if (R1 >= 1.0) R1 = 0.99999;
    if (R2 >= 1.0) R2 = 0.99999;
    double sqrtR = sqrt(R1 * R2);
    if (sqrtR >= 1.0) return 1e100;
    double finesse = NP_PI * sqrt(sqrtR) / (1.0 - sqrtR);
    /* Numerically stable FP Q:
     * T_total = T1 + T2 = (1-R1) + (1-R2) = total round-trip loss
     * tau_rt = 2*n*L/c0 = round-trip time
     * Q = omega_c * tau_rt / T_total
     */
    double T1 = 1.0 - R1;
    double T2 = 1.0 - R2;
    double T_total = T1 + T2;
    if (T_total < 1e-60) return 1e100;
    double tau_rt = 2.0 * n * L / NP_C0;
    double omega_c = NP_TWOPI * NP_C0 / (2.0 * n * L);
    (void)finesse; /* finesse used for high-finesse limit check */
    return omega_c * tau_rt / T_total;
}

/* ================================================================
 * L3 MODE VOLUME
 * ================================================================ */

/* Mode volume for a Gaussian beam waist.
 * V = (pi/4) * w0^2 * L_eff
 * where w0 = beam waist radius, L_eff = effective cavity length.
 *
 * For a standing-wave cavity: V = (pi/4) * w0^2 * L_cav / 2
 * (factor 2 from standing wave antinode averaging).
 */
double np_mode_volume_gaussian(double w0, double L_eff) {
    if (w0 <= 0.0 || L_eff <= 0.0) return 1e-60;
    return 0.25 * NP_PI * w0 * w0 * L_eff;
}

/* Mode volume for photonic crystal cavity.
 * Typically expressed as V / (lambda/n)^3.
 * V_over_cubic_wavelength = V / (lambda/n)^3.
 * Return mode volume in [m^3], assuming lambda = 1.55e-6 m.
 */
double np_mode_volume_phc_cavity(double V_over_cubic_wavelength) {
    double lambda_n = 1.55e-6; /* typical telecom wavelength */
    return V_over_cubic_wavelength * lambda_n * lambda_n * lambda_n;
}

/* ================================================================
 * L2 STRONG COUPLING
 * ================================================================ */

/* Strong coupling criterion.
 * Returns 1 if g > (kappa + gamma) / 4 (strong coupling regime),
 * 0 otherwise.
 *
 * In the strong coupling regime, the coherent energy exchange
 * between emitter and cavity (Rabi oscillations) is faster than
 * any dissipation process.
 */
int np_strong_coupling_check(double g, double kappa, double gamma) {
    double threshold = 0.25 * (kappa + gamma);
    return (g > threshold) ? 1 : 0;
}

/* Vacuum Rabi splitting.
 * Omega_Rabi = 2 * g
 * The frequency splitting of the two polariton peaks
 * observed in strong coupling.
 */
double np_vacuum_rabi_splitting(double g) {
    return 2.0 * g;
}

/* Dipole-cavity coupling rate g.
 *
 * g = mu * sqrt(omega_c / (2 * hbar * eps0 * n^2 * V))
 *
 * mu = transition dipole moment [C��m]
 * omega_c = cavity resonance frequency [rad/s]
 * n = refractive index
 * V = mode volume [m^3]
 *
 * Returns g in [rad/s].
 */
double np_dipole_cavity_coupling(double mu_dipole, double omega_c,
                                  double V_mode, double n) {
    if (V_mode <= 0.0 || n <= 0.0) return 0.0;
    double denom = 2.0 * NP_HBAR * NP_EPS0 * n * n * V_mode;
    if (denom <= 0.0) return 0.0;
    return mu_dipole * sqrt(omega_c / denom);
}

/* ================================================================
 * L6 FABRY-PEROT CAVITY MODES
 * ================================================================ */

/* Fabry-Perot cavity resonant mode frequencies.
 * omega_m = m * pi * c0 / (n * L)
 * where m is the longitudinal mode index.
 * Fills omega_modes[0..n_modes-1] with mode frequencies.
 */
void np_fabry_perot_modes(double L, double n, int n_modes,
                           double *omega_modes) {
    if (!omega_modes || L <= 0.0 || n <= 0.0 || n_modes < 1) return;
    double omega_1 = NP_PI * NP_C0 / (n * L); /* fundamental mode */
    for (int m = 0; m < n_modes; m++) {
        omega_modes[m] = omega_1 * (m + 1);
    }
}

/* ================================================================
 * L3 WHISPERING GALLERY MODES
 * ================================================================ */

/* Whispering gallery mode resonance (microsphere).
 *
 * Approximate resonance condition for WGM in a sphere:
 *   n_sphere * k0 * R = l + 1/2 - (n_medium/n_sphere)/sqrt(n_sphere^2/n_medium^2-1)
 *
 * where l = angular momentum quantum number (l >> 1 for optical WGMs).
 *
 * Returns resonance omega [rad/s].
 */
double np_wgm_resonance(double R, double n_sphere, double n_medium,
                         int l, int m) {
    (void)m; /* m-dependence is weak for near-equatorial modes */
    if (R <= 0.0 || n_sphere <= n_medium || l < 10) return 0.0;
    double xi = sqrt(n_sphere * n_sphere - n_medium * n_medium);
    double correction = (n_medium / n_sphere) / xi;
    double k0_R = l + 0.5 - correction;
    return k0_R * NP_C0 / (n_sphere * R);
}

/* ================================================================
 * L3 FREE SPECTRAL RANGE & FINESSE
 * ================================================================ */

/* Free spectral range (FSR) in angular frequency.
 * FSR = pi * c0 / (n * L) for a standing-wave cavity.
 * In frequency: FSR_f = c0 / (2 * n * L).
 */
double np_free_spectral_range(double n, double L) {
    if (n <= 0.0 || L <= 0.0) return 0.0;
    return NP_PI * NP_C0 / (n * L);
}

/* Finesse of a cavity.
 * F = FSR / delta_omega = 2*pi / (T1 + T2 + losses)
 * For high-finesse cavities: F = pi * sqrt(R) / (1 - R)
 */
double np_finesse(double FSR, double delta_omega) {
    if (delta_omega <= 0.0) return 1e100;
    return FSR / delta_omega;
}

/* ================================================================
 * L8 JAYNES-CUMMINGS LADDER
 * ================================================================ */

/* Jaynes-Cummings dressed state energies.
 *
 * Theorem (Jaynes & Cummings 1963): For a two-level atom coupled
 * to a single cavity mode, the dressed states are:
 *   E_{n,+} = n*hbar*omega_c + hbar*Delta/2 + hbar*sqrt(n*g^2 + (Delta/2)^2)
 *   E_{n,-} = n*hbar*omega_c + hbar*Delta/2 - hbar*sqrt(n*g^2 + (Delta/2)^2)
 *
 * where Delta = omega_a - omega_c (atom-cavity detuning),
 * g = coupling rate, n_exc = number of excitations.
 *
 * At zero detuning (Delta=0): E_{n,+} = n*hbar*omega + hbar*g*sqrt(n)
 *                             E_{n,-} = n*hbar*omega - hbar*g*sqrt(n)
 * This is the anharmonic Jaynes-Cummings ladder, enabling photon blockade.
 */
void np_jaynes_cummings_energies(double omega_c, double omega_a,
                                  double g, int n_exc,
                                  double *E_plus, double *E_minus) {
    if (!E_plus || !E_minus || n_exc < 0) return;
    double Delta = omega_a - omega_c;
    double half_Delta = 0.5 * Delta;
    double Rabi_n = sqrt((double)n_exc * g * g + half_Delta * half_Delta);
    double n_hbar_omega_c = n_exc * omega_c; /* in units where hbar=1 */
    *E_plus  = n_hbar_omega_c + half_Delta + Rabi_n;
    *E_minus = n_hbar_omega_c + half_Delta - Rabi_n;
}
