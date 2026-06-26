/**
 * laser_dynamics.c - Laser Dynamics Implementation
 * =================================================
 * References:
 *   - Siegman Ch. 25 (laser dynamics), Ch. 26 (Q-switching), Ch. 27 (mode-locking)
 *   - Svelto Ch. 8 (transient), Ch. 9 (pulsed lasers)
 *   - Haus (2000), IEEE JSTQE 6, 1173 (mode-locking theory)
 *   - Schawlow & Townes (1958), Phys. Rev. 112, 1940 (laser linewidth)
 *   - Hellwarth (1961), first demonstration of Q-switching
 *
 * Knowledge Coverage:
 *   L1: Relaxation oscillations, Q-switch, mode-lock, linewidth definitions
 *   L2: Energy storage/release, pulse formation mechanisms
 *   L4: Rate equations for transients, Schawlow-Townes linewidth
 *   L5: Q-switch pulse energy/width/power, mode-locking theory
 *   L6: Two-level, three-level, four-level laser dynamics
 */

#include "laser_dynamics.h"
#include <math.h>

/* ================================================================
 * L1/L2: Relaxation Oscillations
 * ================================================================ */

double relaxation_oscillation_frequency(double r, double tau2, double tau_c)
{
    /* f_RO = (1/(2*pi)) * sqrt((r-1)/(tau2*tau_c) - (r/(2*tau2))^2)
     *
     * Relaxation oscillations are damped sinusoidal oscillations
     * of the photon and population densities around their
     * steady-state values, occurring when a laser is perturbed
     * or first turned on.
     *
     * Physical origin: interplay between the cavity photon
     * lifetime (fast, ns) and the upper-state lifetime (slow, us-ms).
     * The photon density can change rapidly, but the population
     * inversion adjusts slowly, leading to overshoot and ringing.
     *
     * For r not too close to 1:
     *   omega_RO ~ sqrt((r-1)/(tau2*tau_c))
     *
     * Typical values for solid-state lasers:
     *   Nd:YAG (tau2=230 us, tau_c=10 ns, r=2):
     *     f_RO ~ sqrt(1/(230e-6*10e-9))/(2*pi) ~ 105 kHz
     *
     * Relaxation oscillations can cause intensity noise in CW
     * lasers. They can be suppressed by:
     *   - Electronic feedback to pump power
     *   - Intracavity frequency doubling (nonlinear loss)
     *   - Operation far above threshold (r >> 1) */
    if (tau2 <= 0.0 || tau_c <= 0.0 || r <= 1.0) return 0.0;

    double omega2 = (r - 1.0) / (tau2 * tau_c);
    double damping2 = r / (2.0 * tau2);
    damping2 = damping2 * damping2;

    double omega_obs2 = omega2 - damping2;
    if (omega_obs2 <= 0.0) return 0.0;  /* overdamped */

    return sqrt(omega_obs2) / (2.0 * LASER_PI);
}

double relaxation_oscillation_damping(double r, double tau2)
{
    /* gamma_RO = r/(2*tau2)
     *
     * The exponential decay rate of the relaxation oscillation
     * envelope. The intensity oscillates as:
     *   I(t) ~ I_ss * [1 + A*exp(-gamma*t)*cos(omega*t)]
     *
     * Damping is stronger (faster decay) for:
     *   - Shorter upper-state lifetime
     *   - Higher pump ratio (further above threshold)
     *
     * For r=2, tau2=230 us: gamma = 2/(2*230e-6) = 4348 s^-1
     *   => damping time = 1/gamma = 230 us.
     *   The oscillation damps in about 3/gamma = 690 us. */
    if (tau2 <= 0.0) return 0.0;
    return r / (2.0 * tau2);
}

double relaxation_oscillation_period(double omega0, double gamma)
{
    /* Period of damped oscillation.
     *
     * T = 2*pi / sqrt(omega0^2 - gamma^2)
     *
     * This is the period of the observed damped sinusoidal
     * oscillation, which is longer than the undamped period
     * due to the damping shift.
     *
     * For lightly damped oscillations (gamma << omega0):
     *   T ~ 2*pi/omega0 (negligible shift). */
    double omega2 = omega0*omega0 - gamma*gamma;
    if (omega2 <= 0.0) return 0.0;  /* overdamped, no oscillation */
    return 2.0 * LASER_PI / sqrt(omega2);
}

double spiking_peak_power_ratio(double gamma, double omega)
{
    /* First spike peak power relative to steady-state.
     *
     * P_peak / P_ss ~ 1 + exp(-pi * gamma / omega)
     *
     * When a laser is turned on, the first relaxation spike
     * can be significantly higher than the steady-state power.
     *
     * For gamma << omega (lightly damped):
     *   P_peak/P_ss ~ 1 + 1 = 2 (spike reaches ~2x steady state)
     *
     * This spiking behavior was first observed in ruby lasers
     * (Maiman 1960) and initially confused with Q-switching.
     * Spiking is now understood as relaxation oscillations
     * from the initial noise-driven turn-on transient. */
    if (omega <= 0.0) return 1.0;
    return 1.0 + exp(-LASER_PI * gamma / omega);
}

/* ================================================================
 * L2/L4: Q-Switching Theory
 * ================================================================ */

double q_switch_energy(double frequency, double mode_volume,
                       double Ni, double Nf, double T, double L)
{
    /* Energy extracted in a Q-switched pulse.
     *
     * E = (h*nu/2) * V * (Ni - Nf) * T/(T+L)
     *
     * Each atom de-excited releases energy h*nu. The factor
     * 1/2 accounts for the standing-wave spatial averaging:
     * atoms at nodes of the standing wave contribute less.
     *
     * The T/(T+L) factor accounts for output coupling efficiency:
     * only the fraction of the round-trip loss exiting through
     * the output coupler is useful energy.
     *
     * Typical Q-switched pulse energies:
     *   Microchip Nd:YAG: 10-100 uJ
     *   Bulk Nd:YAG: 10-500 mJ
     *   Nd:Glass amplifier chain: up to kJ (NIF, LMJ) */
    if (mode_volume <= 0.0) return 0.0;
    double available = 0.5 * LASER_H * frequency * mode_volume * (Ni - Nf);
    double extraction = T / (T + L);
    return available * extraction;
}

double q_switch_final_inversion(double Ni, double Nth)
{
    /* Final inversion density after Q-switched pulse.
     *
     * Nf satisfies the transcendental equation:
     *   Nf = Ni * exp((Nf - Ni)/Nth)
     *
     * This comes from solving the coupled rate equations during
     * the Q-switched pulse (photon lifetime << pulse duration).
     *
     * Solve via Newton iteration:
     *   f(Nf) = Nf - Ni*exp((Nf-Ni)/Nth) = 0
     *   f'(Nf) = 1 - (Ni/Nth)*exp((Nf-Ni)/Nth)
     *   Nf_new = Nf - f(Nf)/f'(Nf)
     *
     * Valid for fast Q-switching where the Q-switch transition
     * is much faster than the pulse buildup. */
    if (Ni <= 0.0 || Nth <= 0.0) return 0.0;

    /* Newton iteration starting from Nf = 0 */
    double Nf_guess = 0.0;
    double ratio = Ni / Nth;

    /* If Ni is below threshold, no pulse forms */
    if (ratio <= 1.0) return Ni;

    for (int iter = 0; iter < 50; iter++) {
        double exp_arg = (Nf_guess - Ni) / Nth;
        if (exp_arg > 50.0) exp_arg = 50.0;   /* prevent overflow */
        if (exp_arg < -50.0) exp_arg = -50.0;
        double exp_val = exp(exp_arg);

        double f_val = Nf_guess - Ni * exp_val;
        double f_deriv = 1.0 - ratio * exp_val;

        if (fabs(f_deriv) < 1e-15) break;
        double delta = f_val / f_deriv;
        Nf_guess -= delta;

        if (fabs(delta) < 1e-6 * Nth) break;  /* converged */
    }

    if (Nf_guess < 0.0) Nf_guess = 0.0;
    return Nf_guess;
}

double q_switch_pulse_width(double tau_c, double Ni, double Nf, double Nth)
{
    /* FWHM pulse width of a Q-switched pulse.
     *
     * tau_p = tau_c * (Ni - Nf) / (Ni - Nth*(1 + ln(Ni/Nth)))
     *
     * The pulse width is proportional to the cavity photon lifetime
     * tau_c. Shorter cavities give shorter Q-switched pulses.
     *
     * The energy extraction efficiency determines the pulse shape:
     * high initial inversion (Ni >> Nth) gives shorter, more
     * symmetric pulses. Near-threshold operation gives asymmetric,
     * longer pulses.
     *
     * Typical values:
     *   Nd:YAG (tau_c~1ns, Ni/Nth~3): tau_p ~ 5-20 ns
     *   Microchip (tau_c~10ps, Ni/Nth~10): tau_p ~ 100-500 ps
     *
     * For even shorter pulses, use mode-locking (ps-fs). */
    if (tau_c <= 0.0 || Ni <= Nth || Nth <= 0.0) return 0.0;

    double num = Ni - Nf;
    double denom = Ni - Nth * (1.0 + log(Ni / Nth));
    if (denom <= 0.0) return 0.0;

    return tau_c * num / denom;
}

double q_switch_peak_power(double frequency, double mode_volume,
                           double Ni, double Nth, double tau_c)
{
    /* Peak power of Q-switched pulse.
     *
     * P_peak = h*nu * V * (Ni - Nth*(1+ln(Ni/Nth))) / tau_c
     *
     * This formula comes from evaluating the photon rate equation
     * at the peak of the Q-switched pulse, where d(phi)/dt = 0.
     *
     * The peak power scales as:
     *   P_peak ~ h*nu * V * Ni / tau_c  (for Ni >> Nth)
     *   = (stored energy) / tau_c
     *
     * Typical values:
     *   Nd:YAG rod (V=1 cm^3, Ni/Nth=3, tau_c=1 ns):
     *     E_stored ~ 0.5 J, P_peak ~ 0.5 J / 1 ns = 500 MW
     *   Microchip (V=1e-4 cm^3, Ni/Nth=10, tau_c=10 ps):
     *     E_stored ~ 50 uJ, P_peak ~ 50 uJ / 10 ps = 5 MW */
    if (tau_c <= 0.0 || mode_volume <= 0.0 || Ni <= Nth) return 0.0;

    double Ni_over_Nth = Ni / Nth;
    double effective = Ni - Nth * (1.0 + log(Ni_over_Nth));
    if (effective <= 0.0) return 0.0;

    return LASER_H * frequency * mode_volume * effective / tau_c;
}

double q_switch_extraction_efficiency(double Ni, double Nf)
{
    /* Fraction of stored energy extracted in the Q-switched pulse.
     *
     * eta_ext = (Ni - Nf) / Ni
     *
     * This is typically 50-90% for well-designed Q-switched lasers.
     * Remaining inversion Nf either decays spontaneously or
     * contributes to a second, smaller pulse.
     *
     * The extraction efficiency increases with Ni/Nth ratio.
     * For Ni/Nth -> infinity: eta_ext -> 100%.
     * For Ni/Nth = 2: eta_ext ~ 70%
     * For Ni/Nth = 3: eta_ext ~ 85%
     * For Ni/Nth = 5: eta_ext ~ 92% */
    if (Ni <= 0.0) return 0.0;
    return (Ni - Nf) / Ni;
}

double q_switch_build_up_time(double tau_c, double Ni, double Nth)
{
    /* Time from Q-switch opening to pulse peak.
     *
     * t_build ~ tau_c * (Nth/Ni) * ln(Ni/Nth)
     *
     * During the build-up phase, the photon density grows
     * exponentially from spontaneous emission noise. This
     * phase ends when the photon density becomes large
     * enough to significantly deplete the inversion.
     *
     * Typical build-up times: 50-500 ns (much longer than
     * the pulse width but shorter than the upper-state lifetime).
     *
     * The build-up time limits the maximum Q-switch repetition
     * rate: the inversion must build up again between pulses. */
    if (tau_c <= 0.0 || Ni <= Nth || Nth <= 0.0) return 0.0;
    return tau_c * (Nth / Ni) * log(Ni / Nth);
}

/* ================================================================
 * L2/L4: Mode-Locking Theory
 * ================================================================ */

double mode_lock_pulse_width_active(double g0, double delta_m,
                                    double f_m, double tau_c)
{
    /* Pulse width for actively mode-locked laser (AM mode-locking).
     *
     * Kuizenga-Siegman theory (1970):
     *   tau_p = sqrt((2*sqrt(2)*ln(2)/pi^2) * g0/(delta_m^2 * f_m^2))
     *
     * where:
     *   g0: saturated gain coefficient
     *   delta_m: modulation depth (0 to 1)
     *   f_m: modulation frequency (typically = FSR)
     *   tau_c: cavity photon lifetime (affects steady-state)
     *
     * This describes mode-locking by an intracavity acousto-optic
     * or electro-optic modulator driven at the cavity FSR.
     *
     * Typical values: tau_p ~ 50-200 ps for solid-state lasers.
     * Limited by the modulation bandwidth (typically < 1 GHz). */
    if (delta_m <= 0.0 || f_m <= 0.0) return 0.0;
    (void)tau_c;  /* used in generalized theory, not this simplified form */
    double factor = (2.0 * sqrt(2.0) * log(2.0)) / (LASER_PI * LASER_PI);
    return sqrt(factor * g0 / (delta_m * delta_m * f_m * f_m));
}

double mode_lock_pulse_width_passive(double gain_bandwidth, double tbp_factor)
{
    /* Pulse width for passively mode-locked laser.
     *
     * tau_p = TBP / Delta_nu_gain
     *
     * where TBP is the time-bandwidth product:
     *   Gaussian pulse: TBP = 0.441
     *   sech^2 pulse:   TBP = 0.315
     *   Lorentzian:     TBP = 0.220 (theoretical limit)
     *
     * The pulse width is inversely proportional to the gain
     * bandwidth. To generate femtosecond pulses, a broadband
     * gain medium is essential.
     *
     * Examples (assuming sech^2 pulse shape):
     *   Ti:Sapphire (Delta_nu ~ 128 THz, 650-1100 nm):
     *     tau_p(min) = 0.315/128e12 = 2.5 fs
     *     (actually limited by dispersion to ~5 fs)
     *   Nd:YAG (Delta_nu ~ 120 GHz):
     *     tau_p(min) = 0.315/120e9 = 2.6 ps
     *   Er:fiber (Delta_nu ~ 4 THz at 1550 nm):
     *     tau_p(min) = 0.315/4e12 = 79 fs */
    if (gain_bandwidth <= 0.0 || tbp_factor <= 0.0) return 0.0;
    return tbp_factor / gain_bandwidth;
}

double mode_lock_rep_rate(double cavity_length, double n)
{
    /* Fundamental repetition rate of mode-locked pulse train.
     *
     * f_rep = c / (2*n*L) = FSR
     *
     * Each pulse makes one round trip per cavity period.
     * The repetition rate is exactly the cavity free spectral range
     * when all modes are phase-locked.
     *
     * Typical values:
     *   L=1.5 m (standard Ti:Sapph oscillator): f_rep = 100 MHz
     *   L=3 m (extended cavity): f_rep = 50 MHz
     *   L=30 cm (compact Er:fiber): f_rep = 500 MHz
     *   L=1.5 um (microcavity comb): f_rep = 100 GHz */
    if (cavity_length <= 0.0 || n <= 0.0) return 0.0;
    return LASER_C / (2.0 * n * cavity_length);
}

int mode_lock_num_modes(double gain_bandwidth, double FSR)
{
    /* Number of longitudinal modes that can oscillate within the gain bandwidth.
     *
     * N = Delta_nu_gain / FSR
     *
     * In a mode-locked laser, these N modes are forced to oscillate
     * with fixed phase relationships, producing a periodic pulse train.
     *
     * If all N modes have equal amplitude and phase (ideal):
     *   I(t) ~ sin^2(N*pi*FSR*t) / sin^2(pi*FSR*t)
     *   Pulse width ~ 1/(N*FSR) = 1/Delta_nu_gain
     *   Peak power = N * P_avg (in-phase) or N^2*P_single
     *
     * Examples:
     *   Ti:Sapphire: N ~ 128 THz / 100 MHz = 1.28 million modes!
     *     But typically ~10^5 modes are phase-locked.
     *   Nd:YAG: N ~ 120 GHz / 100 MHz = 1200 modes
     *   Diode laser: N ~ 10 THz / 100 GHz = 100 modes */
    if (FSR <= 0.0) return 0;
    return (int)(gain_bandwidth / FSR);
}

double mode_lock_peak_power(double P_avg, double rep_rate, double pulse_width)
{
    /* Peak power of mode-locked pulses.
     *
     * For a periodic pulse train with period T_rep = 1/f_rep
     * and pulse duration tau_p (FWHM):
     *
     * P_peak = P_avg * T_rep / tau_p = P_avg / (f_rep * tau_p)
     *
     * This assumes all energy is concentrated in the pulse.
     * For sech^2 pulse shape: E_pulse = 1.13 * P_peak * tau_p.
     *
     * Typical values:
     *   Ti:Sapphire oscillator: P_avg=1 W, f_rep=80 MHz, tau_p=10 fs
     *     P_peak = 1/(80e6*10e-15) = 1.25 MW!
     *
     * After chirped-pulse amplification (CPA):
     *   P_avg=10 W, f_rep=1 kHz, tau_p=25 fs
     *     P_peak = 10/(1e3*25e-15) = 400 GW (!!). */
    if (rep_rate <= 0.0 || pulse_width <= 0.0) return 0.0;
    return P_avg / (rep_rate * pulse_width);
}

double mode_lock_pulse_energy(double P_avg, double rep_rate)
{
    /* Energy per pulse in a mode-locked pulse train.
     *
     * E_pulse = P_avg / f_rep
     *
     * This is simply the average power divided by the number
     * of pulses per second.
     *
     * Typical oscillator pulse energies:
     *   Ti:Sapphire: 1 W / 80 MHz = 12.5 nJ
     *   Er:fiber: 10 mW / 100 MHz = 0.1 nJ
     *
     * After amplification (CPA):
     *   Ti:Sapphire CPA: 10 W / 1 kHz = 10 mJ
     *   Petawatt lasers: kJ-level pulses (NIF, ELI). */
    if (rep_rate <= 0.0) return 0.0;
    return P_avg / rep_rate;
}

/* ================================================================
 * L4: Laser Linewidth Theory
 * ================================================================ */

double schawlow_townes_linewidth(double frequency, double cavity_linewidth,
                                 double output_power, double n_sp)
{
    /* Schawlow-Townes fundamental laser linewidth (1958).
     *
     * Delta_nu_ST = (pi * h * nu * Delta_nu_c^2) / P_out
     *
     * Modified by spontaneous emission factor n_sp:
     *   Delta_nu = n_sp * Delta_nu_ST
     *
     * This is the quantum limit on laser linewidth, originating
     * from spontaneous emission noise adding random phase
     * fluctuations to the coherent laser field.
     *
     * The linewidth is inversely proportional to output power:
     * higher power means more photons, hence better phase
     * averaging and narrower linewidth.
     *
     * Typical values (with n_sp=1):
     *   He-Ne (1 mW, Delta_nu_c=1 MHz, 473 THz):
     *     Delta_nu_ST = pi*6.63e-34*4.73e14*(1e6)^2/1e-3
     *                 = 3.14*3.14e-13/1e-3 = 9.9e-10 Hz = 0.001 Hz!
     *   Diode laser (10 mW, Delta_nu_c=50 GHz, 375 THz):
     *     Delta_nu_ST = pi*6.63e-34*3.75e14*(5e10)^2/1e-2 ~ 2 MHz
     *     (Plus Henry factor: ~10-100 MHz)
     *
     * In practice, technical noise (acoustic, thermal) usually
     * dominates over the Schawlow-Townes limit for all but
     * the most carefully stabilized lasers. */
    if (output_power <= 0.0) return 1.0e15;
    double numerator = LASER_PI * LASER_H * frequency
                       * cavity_linewidth * cavity_linewidth;
    return n_sp * numerator / output_power;
}

double laser_linewidth_henry(double schawlow_townes_lw, double alpha_H)
{
    /* Linewidth enhancement due to carrier-induced refractive index change.
     *
     * Delta_nu = Delta_nu_ST * (1 + alpha_H^2)
     *
     * The Henry factor (alpha_H, also called linewidth enhancement
     * factor) accounts for the coupling between gain and refractive
     * index in semiconductor lasers. As the carrier density fluctuates,
     * both the gain and the refractive index change, leading to
     * additional phase noise.
     *
     * Typical alpha_H values:
     *   GaAs/AlGaAs QW laser: 2-4
     *   InGaAsP/InP bulk: 3-7
     *   Quantum dot laser: 0.1-1 (much better!)
     *
     * For alpha_H=5: Delta_nu = ST_linewidth * (1+25) = 26x broader.
     * This is why diode lasers are much noisier than predicted by
     * Schawlow-Townes alone. Quantum dot lasers with small alpha_H
     * are promising for narrow-linewidth applications. */
    return schawlow_townes_lw * (1.0 + alpha_H * alpha_H);
}

/* ================================================================
 * L5: Transient Dynamics
 * ================================================================ */

double laser_turn_on_delay(double tau2, double Ni, double Nth)
{
    /* Time delay between pump turn-on and first laser output.
     *
     * t_delay = tau2 * ln(Ni / (Ni - Nth))
     *
     * During this delay, the population inversion builds up
     * from zero (or equilibrium) to the threshold value.
     * No laser output is observed during this time because
     * the gain is below threshold.
     *
     * The population grows as: N(t) = Ni * (1 - exp(-t/tau2))
     *   Reaches threshold when: Ni*(1-exp(-t/tau2)) = Nth
     *   => t_delay = tau2*ln(Ni/(Ni-Nth))
     *
     * For Ni >> Nth (strong pumping):
     *   t_delay ~ tau2*Nth/Ni  (small)
     * For Ni just above Nth:
     *   t_delay >> tau2  (long delay, laser barely turns on)
     *
     * Example: Nd:YAG, tau2=230 us, Ni/Nth=2
     *   t_delay = 230e-6 * ln(2/1) = 230*0.693 = 159 us */
    if (tau2 <= 0.0 || Ni <= Nth) return 0.0;
    return tau2 * log(Ni / (Ni - Nth));
}

double relaxation_freq_precise(double r, double tau2, double tau_c)
{
    /* Precise relaxation oscillation frequency (for r not too close to 1).
     *
     * f = (1/(2*pi)) * sqrt((r-1)/(tau2*tau_c))
     *
     * This simplified formula is accurate when (r-1)/tau2 >> r^2/(4*tau2^2),
     * i.e., when the damping is small compared to the oscillation frequency.
     *
     * The damping-to-oscillation ratio is:
     *   gamma/omega = r*sqrt(tau_c) / (2*sqrt((r-1)*tau2))
     *   ~ sqrt(tau_c/tau2) * r/(2*sqrt(r-1))
     *
     * For solid-state lasers, tau_c/tau2 ~ 10^-5, so
     * oscillations are always underdamped (gamma << omega). */
    if (tau2 <= 0.0 || tau_c <= 0.0 || r <= 1.0) return 0.0;
    return sqrt((r - 1.0) / (tau2 * tau_c)) / (2.0 * LASER_PI);
}

double gain_switched_pulse_width(double tau_c, double tau2, double r)
{
    /* Pulse width for gain-switched laser operation.
     *
     * tau_p ~ sqrt(tau_c * tau2 / (r - 1))
     *
     * Gain switching uses rapid pump modulation to generate
     * short pulses without a Q-switch. Simpler than Q-switching
     * but typically produces longer pulses.
     *
     * For diode lasers: tau_c ~ 1 ps, tau2 ~ 1 ns, r ~ 2-10
     *   tau_p ~ sqrt(1e-12*1e-9/(2-1)) ~ 30 ps (typical)
     *
     * Gain-switched diode lasers can produce 10-100 ps pulses
     * at GHz repetition rates, useful for:
     *   - Optical time-domain reflectometry (OTDR)
     *   - Fiber optic communication testing
     *   - Seeding fiber amplifiers */
    if (tau_c <= 0.0 || tau2 <= 0.0 || r <= 1.0) return 0.0;
    return sqrt(tau_c * tau2 / (r - 1.0));
}

double cavity_dumping_energy(double E_stored, double T_c)
{
    /* Energy extracted by cavity dumping.
     *
     * E_out = E_stored * (1 - exp(-T_c))
     *
     * Cavity dumping: the intracavity field is built up to
     * high power (low output coupling), then rapidly switched
     * out using an intracavity modulator (acousto-optic or
     * electro-optic).
     *
     * For T_c << 1: E_out ~ E_stored * T_c
     * For T_c >> 1: E_out ~ E_stored (complete extraction)
     *
     * Cavity dumping produces pulses with duration ~ 2*L/c
     * (cavity round-trip time), typically 1-10 ns. This is
     * shorter than Q-switching and longer than mode-locking.
     *
     * Energy can be similar to Q-switching (full stored energy)
     * but at a shorter pulse width, giving higher peak power
     * than Q-switching alone. */
    if (T_c <= 0.0) return 0.0;
    return E_stored * (1.0 - exp(-T_c));
}

/* ================================================================
 * L2: Amplified Spontaneous Emission (ASE)
 * ================================================================ */

double ase_intensity(double I_sat, double gain, double solid_angle)
{
    /* Amplified spontaneous emission intensity.
     *
     * I_ASE = I_sat * (G - 1) * Omega / (4*pi)
     *
     * where G = exp(g*L) is the single-pass gain and Omega
     * is the solid angle of collection.
     *
     * ASE is a parasitic effect in laser amplifiers where
     * spontaneously emitted photons are amplified along
     * with the signal. ASE:
     *   - Reduces the gain available for the signal
     *   - Adds broadband noise
     *   - Can deplete the inversion in high-gain amplifiers
     *
     * The Omega/(4*pi) factor accounts for geometric dilution:
     * only spontaneous emission into the amplifier acceptance
     * angle gets amplified. For a fiber amplifier:
     *   Omega/(4*pi) ~ NA^2/4 (using fiber NA). */
    if (I_sat <= 0.0) return 0.0;
    double G_minus_1 = exp(gain) - 1.0;
    return I_sat * G_minus_1 * solid_angle / (4.0 * LASER_PI);
}

double ase_parasitic_limit(double solid_angle)
{
    /* Maximum single-pass gain before ASE depletes the inversion.
     *
     * G_max ~ ln(4*pi / Omega)
     *
     * When G approaches this value, ASE becomes comparable to
     * the stored energy and further pumping does not increase
     * the signal gain. This limits the maximum size of laser
     * amplifiers.
     *
     * For a Ti:Sapphire amplifier (Omega/(4*pi) ~ 1e-6):
     *   G_max ~ ln(1e6) ~ 13.8 => G_max ~ 13.8 Nepers
     *   => maximum gain = exp(13.8) ~ 1e6 in intensity.
     *
     * Parasitic oscillation can occur if the amplifier has
     * any residual reflectivity (> 1/G_max), creating
     * unintended laser cavities. This is suppressed by:
     *   - Anti-reflection coatings (R < 1e-4)
     *   - Brewster-angle faces
     *   - Index-matching fluids between amplifier stages. */
    if (solid_angle <= 0.0) return 100.0;
    double ratio = 4.0 * LASER_PI / solid_angle;
    return log(ratio);
}
