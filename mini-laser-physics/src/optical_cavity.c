/**
 * optical_cavity.c - Optical Resonator & Cavity Physics Implementation
 * ====================================================================
 * References:
 *   - Siegman Ch. 11 (Fabry-Perot), Ch. 19 (stable resonators)
 *   - Svelto Ch. 5 (passive optical resonators)
 *   - Kogelnik & Li (1966), Proc. IEEE 54, 1312-1329
 *   - Fox & Li (1961), Bell Syst. Tech. J. 40, 453
 *
 * Knowledge Coverage:
 *   L1: FSR, finesse, Q-factor, photon lifetime
 *   L2: Cavity resonance, mode structure, stability diagram
 *   L3: Cavity eigenmodes, round-trip operator, stability analysis
 *   L4: Fabry-Perot Airy function, resonance condition
 *   L5: Cavity design optimization, mode-matching
 *
 * Optical cavities (resonators) provide the feedback necessary
 * for laser oscillation and are used extensively in precision
 * measurement (LIGO, cavity ring-down spectroscopy).
 */

#include "optical_cavity.h"
#include <math.h>
#include <stdlib.h>

/* ================================================================
 * L1: Cavity Fundamental Parameters
 * ================================================================ */

double cavity_free_spectral_range(double length, double n)
{
    /* FSR = c / (2 * n * L)
     *
     * Frequency spacing between consecutive longitudinal modes.
     * A cavity of length L supports modes at frequencies:
     *   nu_m = m * c / (2*n*L) = m * FSR
     *
     * The FSR is the inverse of the round-trip time:
     *   FSR = 1 / T_rt = c / (2*n*L)
     *
     * Examples:
     *   L=1 m (gas laser): FSR = 150 MHz
     *   L=10 cm (solid-state): FSR = 1.5 GHz
     *   L=300 um (diode laser): FSR = 500 GHz
     *   L=4 km (LIGO arm cavity): FSR = 37.5 kHz
     *
     * For stable single-frequency operation, the gain bandwidth
     * should be less than the FSR (or use an etalon). */
    if (length <= 0.0 || n <= 0.0) return 0.0;
    return LASER_C / (2.0 * n * length);
}

double cavity_finesse(double R)
{
    /* Finesse for a symmetric cavity with mirror reflectivity R.
     *
     * F = pi * sqrt(R) / (1 - R)
     *
     * For asymmetric mirrors (R1, R2):
     * F = pi * (R1*R2)^{1/4} / (1 - sqrt(R1*R2))
     *
     * The finesse is a measure of cavity quality:
     *   F = FSR / Delta_nu_c (ratio of FSR to cavity linewidth)
     *
     * Physical meaning: average number of round trips a photon
     * makes before being lost. Each round trip, the photon has
     * probability (1-R) of being transmitted out.
     *
     * Typical values:
     *   R=0.90: F ~ 30 (low-finesse, laser cavity)
     *   R=0.99: F ~ 312 (medium-finesse)
     *   R=0.999: F ~ 3140 (high-finesse, spectroscopy)
     *   R=0.99999: F ~ 314159 (ultra-high, LIGO) */
    if (R >= 1.0) return 1.0e15;  /* perfect cavity limit */
    if (R <= 0.0) return 0.0;
    return LASER_PI * sqrt(R) / (1.0 - R);
}

double cavity_finesse_asymmetric(double R1, double R2)
{
    /* Finesse for cavity with different mirror reflectivities.
     *
     * F = pi * (R1*R2)^{1/4} / (1 - sqrt(R1*R2))
     *
     * This is the correct formula for any two-mirror cavity.
     * For the common laser configuration: R1 ~ 1 (HR), R2 = R_oc
     *   F ~ pi * R_oc^{1/4} / (1 - sqrt(R_oc))
     *
     * Example: Nd:YAG cavity, R1=0.999 (HR), R2=0.90 (OC)
     *   sqrt(R1*R2) = 0.948
     *   F = pi * (0.999*0.90)^{0.25} / (1-0.948) = pi*0.974/0.052 = 58.7 */
    if (R1 >= 1.0 && R2 >= 1.0) return 1.0e15;
    if (R1 <= 0.0 || R2 <= 0.0) return 0.0;
    double geom_mean = sqrt(R1 * R2);
    if (geom_mean >= 1.0) return 1.0e15;
    return LASER_PI * sqrt(geom_mean) / (1.0 - geom_mean);
}

double cavity_finesse_from_loss(double round_trip_loss)
{
    /* Finesse from total round-trip loss L_rt.
     *
     * F = 2 * pi / L_rt
     *
     * This is an approximation valid for high-finesse cavities
     * (L_rt << 1). The total round-trip loss includes:
     *   - Mirror transmission: T1 + T2
     *   - Internal absorption/scattering: A_int
     *   - Diffraction losses: A_diff
     *
     * For a cavity with R1=R2=R and internal loss A_int:
     *   L_rt = 2*(1-R) + A_int
     *   F = 2*pi / (2*(1-R) + A_int)
     *
     * This yields the same result as the reflectivity formula
     * when A_int = 0 and R is close to 1. */
    if (round_trip_loss <= 0.0) return 1.0e15;
    return 2.0 * LASER_PI / round_trip_loss;
}

double cavity_photon_lifetime(double length, double n, double round_trip_loss)
{
    /* Cavity photon lifetime (also called cavity decay time).
     *
     * tau_c = T_rt / L_rt = 2*n*L / (c * L_rt)
     *
     * where T_rt = 2*n*L/c is the round-trip time and L_rt is
     * the fractional round-trip loss.
     *
     * Physical interpretation: 1/e decay time of intracavity
     * intensity after the input is switched off.
     *
     * Related to cavity linewidth: Delta_nu_c = 1/(2*pi*tau_c)
     *
     * Example: L=1 m, n=1, L_rt=0.01 (1% loss)
     *   T_rt = 2*1/3e8 = 6.67 ns
     *   tau_c = 6.67e-9/0.01 = 667 ns
     *   Delta_nu_c = 1/(2*pi*667e-9) = 239 kHz
     *   F = FSR/Delta_nu_c = 150 MHz/239 kHz = 627 (~R=0.995) */
    if (length <= 0.0 || n <= 0.0 || round_trip_loss <= 0.0) return 0.0;
    double T_rt = 2.0 * n * length / LASER_C;
    return T_rt / round_trip_loss;
}

double cavity_q_factor(double frequency, double tau_c)
{
    /* Quality factor Q = 2*pi*nu * (stored energy)/(power loss)
     *
     * Q = nu / Delta_nu_c = 2*pi*nu*tau_c = omega*tau_c
     *
     * Q-factor quantifies the sharpness of the cavity resonance.
     * High Q means:
     *   - Narrow linewidth (good for spectroscopy)
     *   - Long photon storage time
     *   - High intracavity intensity buildup
     *
     * Related to finesse: Q = F * nu / FSR
     *
     * For an optical cavity at 500 THz (600 nm):
     *   F=100: Q = 100 * 5e14 / FSR
     *   With FSR=150 MHz (L=1m): Q = 100 * 5e14/1.5e8 = 3.3e8
     *
     * Compare: electronic LC circuit Q ~ 100, quartz crystal Q ~ 1e6,
     * optical cavity Q ~ 1e9-1e12. Optical cavities are among the
     * highest-Q resonant systems available. */
    if (tau_c <= 0.0) return 0.0;
    return 2.0 * LASER_PI * frequency * tau_c;
}

double cavity_linewidth(double tau_c)
{
    /* Cavity linewidth (FWHM) from photon lifetime.
     *
     * Delta_nu_c = 1 / (2*pi*tau_c)
     *
     * This is the full width at half-maximum of the cavity
     * transmission peak (Airy function).
     *
     * Also expressible as: Delta_nu_c = FSR / F
     *
     * Example: L=1 m, F=100 => FSR=150 MHz => Delta_nu_c=1.5 MHz.
     * This means the cavity transmits only frequencies within
     * ~1.5 MHz of its resonance. */
    if (tau_c <= 0.0) return 1.0e15;
    return 1.0 / (2.0 * LASER_PI * tau_c);
}

int cavity_mode_order(double length, double n, double frequency)
{
    /* Longitudinal mode order m for a standing-wave cavity.
     *
     * m = 2*n*L*frequency / c  (rounded to nearest integer)
     *
     * The resonance condition is: m * lambda/2 = n * L
     * => m * c/(2*n*L) = frequency
     * => m = 2*n*L*frequency / c
     *
     * For a 1 m He-Ne cavity (lambda=632.8 nm, n~1):
     *   m = 2*1*1/632.8e-9 = 3.16e6 = 3.16 million half-wavelengths
     *
     * The large mode number explains why laser frequency is sensitive
     * to cavity length changes: dnu/nu = -dL/L. A length change of
     * just 1 nm shifts the frequency by ~0.5 MHz for a 1 m cavity. */
    if (length <= 0.0 || n <= 0.0) return 0;
    double m_exact = 2.0 * n * length * frequency / LASER_C;
    return (int)(m_exact + 0.5);  /* round to nearest */
}

double cavity_mode_frequency(int m, double length, double n)
{
    /* Frequency of the m-th longitudinal mode.
     *
     * nu_m = m * c / (2 * n * L)
     *
     * Each integer m corresponds to a standing wave with m
     * half-wavelengths fitting in the cavity.
     *
     * Adjacent modes are separated by FSR:
     *   nu_{m+1} - nu_m = c/(2*n*L) = FSR */
    if (length <= 0.0 || n <= 0.0 || m <= 0) return 0.0;
    return (double)m * LASER_C / (2.0 * n * length);
}

/* ================================================================
 * L2: Cavity Stability Analysis
 * ================================================================ */

void cavity_g_parameters(double L, double R1, double R2,
                         double *g1, double *g2)
{
    /* Stability g-parameters for a two-mirror resonator.
     *
     * g1 = 1 - L/R1
     * g2 = 1 - L/R2
     *
     * Sign convention: R > 0 for concave mirrors (center of
     * curvature inside the cavity), R < 0 for convex mirrors.
     *
     * The g-parameters locate the cavity on the stability diagram
     * (g1 vs g2 plane). The stability condition is 0 < g1*g2 < 1,
     * which defines a region bounded by the axes and the hyperbola
     * g1*g2 = 1.
     *
     * Common configurations:
     *   Plane-parallel (R1=R2=inf): g1=1, g2=1 => borderline
     *   Confocal (R1=R2=L): g1=0, g2=0 => stable
     *   Concentric (R1=R2=L/2): g1=-1, g2=-1 => borderline
     *   Hemispherical (R1=inf, R2=L): g1=1, g2=0 => stable
     *   Hemiconfocal (R1=inf, R2=2L): g1=1, g2=0.5 => stable */
    if (g1) {
        if (fabs(R1) < 1e-300)
            *g1 = 1.0e300;  /* effectively infinite, but stay finite */
        else
            *g1 = 1.0 - L / R1;
    }
    if (g2) {
        if (fabs(R2) < 1e-300)
            *g2 = 1.0e300;
        else
            *g2 = 1.0 - L / R2;
    }
}

CavityStability cavity_stability_check(double g1, double g2)
{
    /* Determine resonator stability from g-parameters.
     *
     * Stable:    0 < g1*g2 < 1  (Gaussian eigenmode exists)
     * Marginal:  g1*g2 = 0 or g1*g2 = 1
     * Unstable:  g1*g2 < 0 or g1*g2 > 1
     *
     * The stability diagram is due to Kogelnik & Li (1966).
     * In the stable region, a Gaussian beam launched from one
     * mirror reproduces itself after one round trip (self-consistent
     * eigenmode). In the unstable region, the beam walks off the
     * mirrors after a few round trips.
     *
     * Unstable resonators are sometimes used deliberately in
     * high-gain lasers (CO2, excimer) because they provide
     * large mode volume and good transverse mode discrimination
     * despite the geometric loss. */
    double product = g1 * g2;

    if (product > 0.0 && product < 1.0)
        return CAVITY_STABLE;
    else if (product == 0.0 || fabs(product - 1.0) < 1e-12)
        return CAVITY_MARGINAL;
    else
        return CAVITY_UNSTABLE;
}

double cavity_spot_size_mirror1(double wavelength, double L,
                                double g1, double g2)
{
    /* Gaussian mode spot size on mirror 1.
     *
     * w1^2 = (lambda*L/pi) * sqrt(g2 / (g1*(1-g1*g2)))
     *
     * This formula gives the 1/e^2 intensity radius of the
     * fundamental TEM_00 mode on mirror 1.
     *
     * Special cases:
     *   Confocal (g1=g2=0): formula diverges, use limit
     *     w1^2 = lambda*L/pi (on both mirrors)
     *   Hemispherical (g1=1, g2=0): w1 = sqrt(lambda*L/pi * inf) => infinite
     *     (plane mirror, waist at curved mirror)
     *
     * For stable cavities, w1 is finite. As g1*g2 -> 0 or 1,
     * the spot size diverges (mode fills entire mirror).
     * Optimized cavities operate away from stability boundaries. */
    if (L <= 0.0 || wavelength <= 0.0) return 0.0;

    double g1g2 = g1 * g2;
    if (g1g2 <= 0.0 || g1g2 >= 1.0) return 0.0;  /* unstable */

    /* Handle confocal limit g1*g2 -> 0, g2/g1 finite */
    double arg = g2 / (g1 * (1.0 - g1g2));
    if (arg <= 0.0) return 0.0;

    return sqrt(wavelength * L / LASER_PI * sqrt(arg));
}

double cavity_spot_size_mirror2(double wavelength, double L,
                                double g1, double g2)
{
    /* Gaussian mode spot size on mirror 2.
     *
     * w2^2 = (lambda*L/pi) * sqrt(g1 / (g2*(1-g1*g2)))
     *
     * Symmetric to mirror 1 formula with g1 <-> g2 swapped.
     * For a symmetric cavity (g1=g2=g):
     *   w1 = w2 = sqrt(lambda*L/(pi*|g|) * 1/sqrt(1-g^2))
     *
     * The spot sizes on the two mirrors are generally different
     * for asymmetric cavities. This is used to concentrate the
     * mode on the gain medium while keeping it small on the
     * pump mirror (for end-pumped solid-state lasers). */
    if (L <= 0.0 || wavelength <= 0.0) return 0.0;

    double g1g2 = g1 * g2;
    if (g1g2 <= 0.0 || g1g2 >= 1.0) return 0.0;

    double arg = g1 / (g2 * (1.0 - g1g2));
    if (arg <= 0.0) return 0.0;

    return sqrt(wavelength * L / LASER_PI * sqrt(arg));
}

double cavity_waist_size(double wavelength, double L, double g1, double g2)
{
    /* Beam waist size inside the cavity.
     *
     * w0^4 = (lambda/pi)^2 * L^2 * g1*g2*(1-g1*g2) / (g1+g2-2*g1*g2)^2
     *
     * This formula gives the minimum spot size of the cavity mode
     * (the waist). The waist may be inside or outside the cavity
     * depending on the g-parameters.
     *
     * For a symmetric cavity (g1=g2=g):
     *   w0^2 = lambda*L/(2*pi) * sqrt((1+g)/(1-g))
     *
     * For a confocal cavity (g1=g2=0):
     *   w0^2 = lambda*L/(2*pi)  (waist at center) */
    if (L <= 0.0 || wavelength <= 0.0) return 0.0;

    double g1g2 = g1 * g2;
    if (g1g2 <= 0.0 || g1g2 >= 1.0) return 0.0;

    double denom = g1 + g2 - 2.0 * g1g2;
    if (fabs(denom) < 1e-15) return 0.0;

    double arg = (wavelength / LASER_PI) * (wavelength / LASER_PI)
                 * L * L * g1g2 * (1.0 - g1g2) / (denom * denom);
    if (arg < 0.0) return 0.0;

    return pow(arg, 0.25);  /* fourth root */
}

double cavity_waist_position(double L, double g1, double g2)
{
    /* Position of the beam waist measured from mirror 1.
     *
     * z1 = L * g2*(1-g1) / (g1 + g2 - 2*g1*g2)
     *
     * The waist is the point of minimum spot size in the cavity.
     * For symmetric cavities, z1 = L/2 (waist at center).
     * For half-symmetric (g1=1, g2<1), z1 = 0 (waist at mirror 1).
     *
     * The waist position determines where to place the gain medium
     * for optimal mode-gain overlap. In end-pumped solid-state
     * lasers, the gain medium is often placed at the cavity waist. */
    double denom = g1 + g2 - 2.0 * g1 * g2;
    if (fabs(denom) < 1e-15) return 0.5 * L;  /* degenerate case */
    return L * g2 * (1.0 - g1) / denom;
}

/* ================================================================
 * L4: Fabry-Perot Interferometer
 * ================================================================ */

double fabry_perot_round_trip_phase(double n, double L, double lambda,
                                    double angle)
{
    /* Round-trip phase accumulation.
     *
     * delta = 4*pi*n*L*cos(theta) / lambda
     *       = 2*pi * (2*n*L*cos(theta)/lambda)
     *       = 2*pi * (optical path length in wavelengths)
     *
     * For normal incidence (theta=0): delta = 4*pi*n*L/lambda
     *
     * Resonance occurs when delta = 2*pi*m (integer m), i.e.,
     * when an integer number of half-wavelengths fit between
     * the mirrors: 2*n*L = m*lambda.
     *
     * Off-axis rays (theta > 0) have longer path length,
     * shifting resonances to shorter wavelengths for the
     * same mode order. This gives rise to the walk-off of
     * higher-order transverse modes. */
    if (lambda <= 0.0) return 0.0;
    return 4.0 * LASER_PI * n * L * cos(angle) / lambda;
}

double fabry_perot_transmission(double F, double delta)
{
    /* Fabry-Perot etalon transmission (Airy function).
     *
     * T = T_max / (1 + (2*F/pi)^2 * sin^2(delta/2))
     *
     * T_max = 1 for a lossless etalon, <1 when absorption is present.
     * For simplicity, this returns the normalized transmission
     * (T_max = 1).
     *
     * The Airy function describes multiple-beam interference:
     * the transmitted intensity is the sum of all partial waves
     * that have undergone 0, 2, 4, ... internal reflections.
     *
     * Key properties:
     *   delta = 2*pi*m: T = 1 (resonance peaks)
     *   delta = 2*pi*(m+0.5): T = 1/(1+(2*F/pi)^2) ~ (pi/(2*F))^2 (min)
     *   FWHM = 2*arcsin(pi/(2*F)) ~ pi/F (for F >> 1)
     *
     * Transmission peaks are periodic with period 2*pi in delta,
     * corresponding to FSR in frequency. Higher F gives sharper,
     * more widely spaced peaks. */
    if (F <= 0.0) return 1.0;  /* no cavity effect */
    double coeff = 2.0 * F / LASER_PI;
    double sin2 = sin(delta / 2.0);
    sin2 = sin2 * sin2;
    return 1.0 / (1.0 + coeff * coeff * sin2);
}

double fabry_perot_reflection(double F, double delta)
{
    /* Fabry-Perot reflection (complement of transmission).
     *
     * R = 1 - T = (2*F/pi)^2*sin^2(delta/2) / (1+(2*F/pi)^2*sin^2(delta/2))
     *
     * For a lossless etalon, R + T = 1 by energy conservation.
     * Real etalons have absorption: R + T + A = 1. */
    return 1.0 - fabry_perot_transmission(F, delta);
}

double cavity_build_up_time(double tau_c, double P_ss, double P_init)
{
    /* Time for intracavity power to reach steady state.
     *
     * P(t) = P_ss * (1 - exp(-t/tau_c)) + P_init * exp(-t/tau_c)
     *
     * Solving for the time to reach fraction f of steady state:
     *   t = tau_c * ln((P_ss - P_init)/(P_ss - P_target))
     *
     * For P_init = 0, P_target = (1-e^{-1})*P_ss ~ 0.632*P_ss:
     *   t = tau_c (one cavity lifetime)
     *
     * For 99% of steady state: t ~ 4.6*tau_c.
     *
     * The build-up time is important for Q-switched lasers:
     * the Q-switch must be opened long enough for the
     * intracavity field to build up from spontaneous emission. */
    if (tau_c <= 0.0) return 0.0;
    if (P_ss <= P_init) return 0.0;
    /* Time to reach 90% of steady state */
    return tau_c * log((P_ss - P_init) / (0.1 * P_ss));
}

double cavity_ring_down_intensity(double I0, double t, double tau_c)
{
    /* Cavity ring-down: exponential decay of intracavity intensity.
     *
     * I(t) = I0 * exp(-t / tau_c)
     *
     * After the input laser is abruptly switched off, the
     * intracavity field decays exponentially as photons
     * "leak out" through the mirrors with each round trip.
     *
     * Cavity ring-down spectroscopy (CRDS) measures tau_c
     * by fitting the exponential decay, from which the
     * cavity loss (and hence sample absorption) can be
     * determined with very high sensitivity.
     *
     * CRDS can measure absorptions as small as 10^-10 cm^-1,
     * making it one of the most sensitive absorption
     * spectroscopy techniques available. */
    if (tau_c <= 0.0) return 0.0;
    return I0 * exp(-t / tau_c);
}

double cavity_mode_volume(double w0, double L)
{
    /* Approximate mode volume for TEM_00 in a standing-wave cavity.
     *
     * V = pi * w0^2 * L / 4  (approximate, uniform waist assumption)
     *
     * More precisely, for a cavity with varying spot size:
     *   V = (pi/4) * integral_0^L w(z)^2 dz
     *
     * For near-planar cavities: V ~ pi*w0^2*L/4 (w~const)
     * For confocal: V ~ pi*w0^2*L/2 (w varies significantly)
     *
     * The mode volume determines:
     *   - Number of atoms interacting with the mode
     *   - Threshold pump power (P_th ~ V)
     *   - Spontaneous emission coupling (beta ~ 1/V)
     *   - Purcell factor: F_p = (3/4*pi^2)*(lambda/n)^3*(Q/V)
     *
     * Small mode volume enhances light-matter interaction.
     * Microcavities (V ~ lambda^3) can reach the strong
     * coupling regime. */
    if (w0 <= 0.0 || L <= 0.0) return 0.0;
    return 0.25 * LASER_PI * w0 * w0 * L;
}

/* ================================================================
 * L5: Coupled Cavity and Optimization
 * ================================================================ */

double cavity_optimal_output_coupling(double g0L, double L_int)
{
    /* Optimal output coupling transmission that maximizes output power.
     *
     * T_opt = sqrt(2 * g0L * L_int) - L_int
     *
     * This formula comes from maximizing the Rigrod output power
     * with respect to output coupling T. Here g0L = g0 * L_gain
     * is the small-signal gain-length product.
     *
     * For g0L >> L_int (high gain): T_opt ~ sqrt(2*g0L*L_int)
     * For g0L ~ L_int (near threshold): T_opt ~ L_int
     *
     * Example: Nd:YAG amplifier, g0L=0.5 (50% gain), L_int=0.01 (1% loss)
     *   T_opt = sqrt(2*0.5*0.01) - 0.01 = 0.1 - 0.01 = 0.09 = 9%
     *
     * The optimal output coupling balances:
     *   - Higher T: more output but lower intracavity intensity
     *   - Lower T: higher intracavity intensity but less extraction */
    if (g0L <= 0.0) return 0.0;
    double arg = 2.0 * g0L * L_int;
    if (arg < 0.0) return 0.0;
    double T_opt = sqrt(arg) - L_int;
    return (T_opt > 0.0) ? T_opt : 0.0;
}

double cavity_round_trip_gain(double gain_coeff, double L_gain,
                              double R1, double R2, double L_int)
{
    /* Net round-trip intensity gain.
     *
     * G_rt = R1 * R2 * exp(2*(gain_coeff - alpha_int)*L_gain)
     *
     * This is the factor by which the intensity grows after
     * one complete round trip through the cavity.
     *
     * Lasing conditions:
     *   G_rt > 1: net gain (intensity grows each round trip)
     *   G_rt = 1: threshold (steady-state oscillation)
     *   G_rt < 1: net loss (intensity decays)
     *
     * In CW operation, saturation reduces the gain until
     * G_rt = 1 exactly (gain clamping at threshold).
     *
     * The excess G_rt - 1 determines how quickly the laser
     * turns on from noise (build-up time ~ tau_c/ln(G_rt)). */
    if (R1 <= 0.0 || R2 <= 0.0) return 0.0;
    double net_gain_per_pass = gain_coeff * L_gain - L_int;
    return R1 * R2 * exp(2.0 * net_gain_per_pass);
}

double cavity_diffraction_loss(double aperture_radius, double spot_size)
{
    /* Approximate diffraction loss from aperture clipping.
     *
     * For a circular aperture of radius a at a position where
     * the Gaussian beam spot size is w:
     *
     * Loss ~ exp(-2 * a^2 / w^2)  (for a >> w, Fresnel number large)
     *
     * More precisely, the fractional power loss per pass is:
     *   Loss = exp(-2 * a^2 / w^2)  (clipping loss)
     *
     * For reliable fundamental-mode operation, the aperture
     * radius should be ~1.5-3 times the spot size:
     *   a/w=1.0: loss=13.5% (too high!)
     *   a/w=1.5: loss=1.1% (acceptable)
     *   a/w=2.0: loss=0.03% (negligible)
     *   a/w=3.0: loss=1.5e-8 (effectively zero)
     *
     * Apertures are often used intentionally to suppress
     * higher-order transverse modes (which have larger
     * spatial extent) while passing the fundamental mode. */
    if (spot_size <= 0.0) return 1.0;
    double ratio = aperture_radius / spot_size;
    return exp(-2.0 * ratio * ratio);
}
