/* nlo_chi3.c - Third-order nonlinear optical processes
 * Kerr effect, SPM, XPM, FWM, self-focusing, Z-scan, TPA, SRS, SBS
 * Reference: Boyd Ch.4, Agrawal "Nonlinear Fiber Optics" Ch.2-5
 */

#include "nlo_chi3.h"
#include <math.h>

/* ================================================================
 * L1: Kerr Effect - Intensity-Dependent Refractive Index
 *
 * n = n0 + n2 * I
 *
 * where n2 is the nonlinear refractive index coefficient.
 * This is the fundamental chi^(3) effect that underlies
 * SPM, XPM, self-focusing, and soliton propagation.
 *
 * Physical origin (Boyd Eq.4.1.18):
 *   P^(3)(w) = 3*epsilon_0*chi^(3)(w=w+w-w) * |E(w)|^2 * E(w)
 *   => Delta n = n2 * I  with  n2 = (3/(4*n0^2*epsilon_0*c))*Re{chi^(3)_xxxx}
 *
 * Note: n2 is often given in cm^2/W. For silica:
 *   n2 ~ 2.6e-16 cm^2/W = 2.6e-20 m^2/W
 *
 * @param n0        linear refractive index
 * @param n2_cm2_W  nonlinear index [cm^2/W]
 * @param I_wcm2    optical intensity [W/cm^2]
 * @return          intensity-dependent refractive index
 * ================================================================ */
double nlo_kerr_index(double n0, double n2_cm2_W, double I_wcm2) {
    return n0 + n2_cm2_W * I_wcm2;
}

/*
 * L2: Self-Phase Modulation (SPM) - Nonlinear Phase Shift
 *
 * The intensity-dependent refractive index causes a
 * time-varying phase shift on the propagating pulse:
 *
 *   phi_NL(t) = (2*pi/lambda) * n2 * I(t) * L_eff
 *
 * For a Gaussian pulse I(t) = I0 * exp(-t^2/tau^2),
 * the phase is time-dependent, leading to frequency chirp.
 *
 * The maximum nonlinear phase shift (at pulse peak):
 *   phi_max = gamma * P0 * L_eff
 *   where gamma = (2*pi/lambda)*(n2/A_eff)
 *
 * SPM is the key mechanism behind supercontinuum generation
 * and plays a central role in femtosecond pulse propagation.
 *
 * Agrawal Eq.(4.1.11)
 */
double nlo_spm_phase_shift(double n2_cm2_W, double I_wcm2,
                            double lambda_nm, double L_eff_m) {
    double n2_SI = n2_cm2_W * 1e-4;  /* cm^2/W -> m^2/W */
    double I_SI = I_wcm2 * 1e4;       /* W/cm^2 -> W/m^2 */
    double lambda_m = lambda_nm * 1e-9;
    if (lambda_m <= 0.0) return 0.0;
    return (2.0 * M_PI / lambda_m) * n2_SI * I_SI * L_eff_m;
}

/*
 * Effective length accounting for linear loss
 *
 * L_eff = [1 - exp(-alpha*L)] / alpha
 *
 * For low loss: L_eff -> L
 * For high loss: L_eff -> 1/alpha
 *
 * This accounts for the fact that nonlinear effects
 * accumulate where the field is strong; if the signal
 * is attenuated, the effective interaction length
 * is shorter than the physical length.
 *
 * Agrawal Eq.(2.5.14)
 */
double nlo_effective_length(double L_m, double alpha_per_m) {
    if (fabs(alpha_per_m) < 1e-20) return L_m;
    if (alpha_per_m * L_m > 50.0) return 1.0 / alpha_per_m;  /* avoid underflow */
    return (1.0 - exp(-alpha_per_m * L_m)) / alpha_per_m;
}

/*
 * SPM-induced maximum frequency chirp for Gaussian pulse
 *
 * delta_w_max = -d(phi_NL)/dt at the inflection point
 *
 * For Gaussian I(t) = I0*exp(-t^2/tau^2):
 *   dI/dt has maximum at t = tau/sqrt(2)
 *   |dw_max| = (gamma*P0*L_eff/tau) * sqrt(2/e)
 *
 * Simplified: dw_max = 2*I0*gamma*L_eff/tau
 *
 * This chirp broadens the pulse spectrum. For sufficiently
 * large chirp, new frequency components are generated,
 * leading to a supercontinuum.
 */
double nlo_spm_max_chirp(double n2_cm2_W, double I0_wcm2,
                          double lambda_nm, double L_eff_m,
                          double tau_fs) {
    double gamma_factor = (2.0 * M_PI / (lambda_nm * 1e-9))
                         * (n2_cm2_W * 1e-4);
    double I0_SI = I0_wcm2 * 1e4;
    double tau_s = tau_fs * 1e-15;
    if (tau_s <= 0.0) return 0.0;
    return gamma_factor * I0_SI * L_eff_m / tau_s;
}

/*
 * SPM spectral broadening factor
 *
 * delta_nu / delta_nu_0 ~ sqrt(1 + (4/3*sqrt(3))*phi_max^2)
 *
 * where phi_max = gamma*P0*L_eff is the maximum nonlinear phase shift.
 * For phi_max >> 1, the spectrum broadens approximately linearly:
 *   delta_w ~ 2 * phi_max / tau
 *
 * Returns: ratio of broadened to transform-limited bandwidth
 */
double nlo_spm_spectral_broadening(double n2_cm2_W, double I0_wcm2,
                                    double lambda_nm, double L_eff_m,
                                    double tau_fs) {
    double phi_max = nlo_spm_phase_shift(n2_cm2_W, I0_wcm2, lambda_nm, L_eff_m);
    /* Agrawal Eq.(4.1.22): broadening factor for Gaussian pulse */
    double factor = sqrt(1.0 + (4.0 / (3.0 * sqrt(3.0))) * phi_max * phi_max);
    return factor;
}

/*
 * L2: Cross-Phase Modulation (XPM)
 *
 * When two optical fields at different wavelengths co-propagate,
 * each experiences a nonlinear phase shift induced by the
 * other's intensity.
 *
 *   phi_XPM = 2 * (2*pi/lambda_probe) * n2 * I_pump * L_eff
 *
 * The factor 2 arises because in the chi^(3) tensor for
 * degenerate XPM (different frequencies, same polarization),
 * the permutation factor gives twice the SPM contribution.
 *
 * For orthogonal polarizations, the factor is 2/3.
 *
 * XPM is used for all-optical switching and wavelength conversion.
 * It also causes inter-channel crosstalk in WDM systems.
 *
 * Agrawal Eq.(7.4.1)
 */
double nlo_xpm_phase_shift(double n2_cm2_W, double I_pump_wcm2,
                            double lambda_probe_nm, double L_eff_m) {
    double n2_SI = n2_cm2_W * 1e-4;
    double I_pump_SI = I_pump_wcm2 * 1e4;
    double lambda_m = lambda_probe_nm * 1e-9;
    if (lambda_m <= 0.0) return 0.0;
    return 2.0 * (2.0 * M_PI / lambda_m) * n2_SI * I_pump_SI * L_eff_m;
}

/*
 * L3: FWM Linear Phase Mismatch
 *
 * For degenerate FWM (2*w_pump -> w_signal + w_idler):
 *   Dk_L = beta_2 * (w_signal - w_pump)^2
 *        + beta_4/12 * (w_signal - w_pump)^4 + ...
 *
 * beta_2 = GVD parameter [s^2/m]
 * The dominant contribution comes from beta_2 for moderate
 * frequency separations.
 *
 * Phase matching is achieved when Dk_total = Dk_L + Dk_NL = 0.
 */
double nlo_fwm_linear_dk(double beta2_s2_m, double w_s_pump, double w_s_signal) {
    double dw = w_s_signal - w_s_pump;
    return beta2_s2_m * dw * dw;
}

/*
 * L3: Nonlinear Coefficient gamma
 *
 * gamma = (2*pi/lambda) * n2 / A_eff   [1/(W*m)]
 *
 * This parameter encapsulates the nonlinearity per unit
 * length per unit power. It is the key parameter in the
 * nonlinear Schrodinger equation.
 *
 * For standard single-mode fiber at 1550 nm:
 *   A_eff ~ 80 um^2, n2 ~ 2.6e-20 m^2/W
 *   gamma ~ 1.3 /(W*km)
 */
double nlo_nonlinear_coefficient(double lambda_nm, double n2_m2_W,
                                  double A_eff_um2) {
    double lambda_m = lambda_nm * 1e-9;
    double A_eff = A_eff_um2 * 1e-12;  /* um^2 -> m^2 */
    if (lambda_m <= 0.0 || A_eff <= 1e-30) return 0.0;
    return (2.0 * M_PI / lambda_m) * n2_m2_W / A_eff;
}

/*
 * FWM conversion efficiency: eta = P_idler(L) / P_signal(0)
 *
 * For the degenerate FWM process 2*w_p -> w_s + w_i,
 * with undepleted pump:
 *
 *   eta = [gamma*P_p*L * sinh(g*L)/(g*L)]^2
 *
 * where g^2 = (gamma*P_p)^2 - (Dk/2)^2
 *
 * At perfect phase matching (Dk=0):
 *   eta = sinh^2(gamma*P_p*L)
 *
 * FWM is used for wavelength conversion, parametric
 * amplification, and generation of correlated photon pairs.
 */
double nlo_fwm_efficiency(double gamma, double P_pump_W,
                           double L_m, double Dk) {
    double G = gamma * P_pump_W;
    double g2 = G * G - (Dk * Dk / 4.0);

    if (g2 <= 0.0) {
        /* Below threshold: eta oscillatory */
        double k = sqrt(-g2);
        double sn = sin(k * L_m);
        return (G * L_m * sn / (k * L_m)) * (G * L_m * sn / (k * L_m));
    }

    double g = sqrt(g2);
    double sh = sinh(g * L_m);
    double eta = G * G * sh * sh / g2;

    return eta;
}

/*
 * FWM signal gain: G_s = P_s(L) / P_s(0)
 *
 * G_s = 1 + [gamma*P_p/g * sinh(g*L)]^2
 */
double nlo_fwm_signal_gain(double gamma, double P_pump_W,
                            double L_m, double Dk) {
    double G = gamma * P_pump_W;
    double g2 = G * G - (Dk * Dk / 4.0);

    if (g2 <= 0.0) {
        double k = sqrt(-g2);
        double sn = sin(k * L_m);
        return 1.0 + (G * sn / k) * (G * sn / k);
    }

    double g = sqrt(g2);
    double sh = sinh(g * L_m);
    return 1.0 + (G * sh / g) * (G * sh / g);
}

/*
 * L3: Critical Power for Self-Focusing
 *
 * When a beam propagates in a Kerr medium, the nonlinear
 * index creates a positive lens that can overcome diffraction.
 * The critical power for catastrophic self-focusing:
 *
 *   P_cr = alpha * lambda^2 / (4*pi*n0*n2)
 *
 * where alpha = 1.8622 for a Gaussian beam (lowest-order mode).
 *
 * At P > P_cr, the beam collapses (catastrophic self-focusing).
 * At P = P_cr, spatial soliton formation is possible.
 *
 * For silica at 1064 nm: P_cr ~ 4 MW
 * For CS2 at 1064 nm: P_cr ~ 30 kW
 *
 * This is derived from the nonlinear Schrodinger equation
 * in 2D (spatial), balancing diffraction and Kerr nonlinearity.
 *
 * Chiao et al. (1964), Marburger (1975)
 * Boyd Sec.7.5
 */
double nlo_critical_power_self_focusing(double lambda_nm, double n0,
                                         double n2_cm2_W) {
    double lambda_m = lambda_nm * 1e-9;
    double n2_SI = n2_cm2_W * 1e-4;  /* cm^2/W -> m^2/W */
    double alpha = 1.8622;  /* for Gaussian beam */

    double denom = 4.0 * M_PI * n0 * n2_SI;
    if (denom <= 1e-40) return 1e100;

    return alpha * lambda_m * lambda_m / denom;
}

/*
 * Self-focusing distance (Marburger formula)
 *
 * For P > P_cr, the beam collapses at distance z_sf:
 *
 *   z_sf = 0.367 * z_R / sqrt( [sqrt(P/P_cr) - 0.852]^2 - 0.0219 )
 *
 * This empirical formula describes the self-focusing distance
 * observed in experiments and simulations.
 *
 * Marburger, Prog. Quantum Electron. 4, 35 (1975)
 */
double nlo_self_focusing_distance(double P_W, double P_cr_W,
                                   double z_R_mm) {
    if (P_W <= P_cr_W) return 1e100;  /* never focuses */
    double ratio = P_W / P_cr_W;
    double sqrt_ratio = sqrt(ratio);
    double denom_inner = sqrt_ratio - 0.852;
    double denom = sqrt(denom_inner * denom_inner - 0.0219);
    if (denom <= 0.0) return 0.0;  /* formula breaks down */
    return 0.367 * z_R_mm / denom;
}

/*
 * L4: Z-scan Closed-Aperture Transmittance
 *
 * The Z-scan technique (Sheik-Bahae et al., 1990) measures n2
 * by translating a sample through the focus of a Gaussian beam
 * and measuring the far-field transmittance through an aperture.
 *
 * For small nonlinear phase shift (|Dphi0| < 0.3):
 *   T_closed(x) ~ 1 + 4*Dphi0*x / [(x^2 + 9)(x^2 + 1)]
 *
 * where x = z/z_R (normalized position relative to focus)
 *       Dphi0 = (2*pi/lambda)*n2*I0*L_eff (peak on-axis phase shift)
 *
 * The curve has a characteristic peak-valley shape:
 * pre-focal peak then post-focal valley for n2 > 0,
 * pre-focal valley then post-focal peak for n2 < 0.
 *
 * Peak-to-valley transmittance difference: Delta T_pv ~ 0.406 * |Dphi0|
 *
 * This allows precise measurement of n2 from the Z-scan trace.
 *
 * IEEE J. Quantum Electron. 26, 760 (1990)
 */
double nlo_zscan_closed_aperture_T(double z_over_zR, double Dphi0) {
    double x = z_over_zR;
    double denom = (x * x + 9.0) * (x * x + 1.0);
    if (fabs(denom) < 1e-30) return 1.0;
    return 1.0 + 4.0 * Dphi0 * x / denom;
}

/*
 * Z-scan Open-Aperture Transmittance (for TPA measurement)
 *
 * T_open(x) = sum_{m=0}^{3} [-q0(x)]^m / (m+1)^(3/2) / sum_{m=0}^{3} [...] at q0=0
 *
 * Simplified first-order approximation:
 *   T_open(x) ~ 1 - q0(x) / 2^(3/2) + q0(x)^2 / 3^(3/2)
 *
 * where q0(x) = beta * I0 * L_eff / (1 + x^2)
 *
 * The open-aperture scan measures two-photon absorption.
 * The curve is symmetric about focus with a minimum at x=0.
 */
double nlo_zscan_open_aperture_T(double z_over_zR, double q0_peak) {
    double x = z_over_zR;
    double q = q0_peak / (1.0 + x * x);
    /* Sum first 4 terms of the series for adequate accuracy */
    double sum = 0.0;
    double q_pow = 1.0;
    double sign = 1.0;
    int m;
    for (m = 0; m < 4; m++) {
        double term = sign * q_pow / pow(m + 1.0, 1.5);
        sum += term;
        q_pow *= q;
        sign = -sign;
    }
    /* Normalize to T=1 at q=0 (first term is 1) */
    return sum;
}

/*
 * Z-scan q0 parameter: q0 = beta * I0 * L_eff / (1 + x^2)
 */
double nlo_zscan_q0(double z_over_zR, double beta_cm_GW, double I0_wcm2,
                     double L_eff_m) {
    double beta_SI = beta_cm_GW * 1e-2;   /* cm/GW -> m/W */
    double I0_SI = I0_wcm2 * 1e4;          /* W/cm^2 -> W/m^2 */
    double x = z_over_zR;
    return beta_SI * I0_SI * L_eff_m / (1.0 + x * x);
}

/*
 * L2: Two-Photon Absorption (TPA) Transmittance
 *
 * When simultaneous absorption of two photons occurs,
 * the intensity attenuation follows:
 *   dI/dz = -alpha * I - beta * I^2
 *
 * For negligible linear absorption (alpha ~ 0):
 *   I(L) = I0 / (1 + beta * I0 * L)
 *
 * Hence transmittance: T = 1 / (1 + beta * I0 * L_eff)
 *
 * TPA is proportional to Im{chi^(3)} and becomes
 * significant at high intensities (> GW/cm^2).
 *
 * Applications: optical limiting, 3D microfabrication,
 * two-photon microscopy.
 */
double nlo_tpa_transmittance(double beta_cm_GW, double I0_wcm2,
                              double L_eff_cm) {
    double beta = beta_cm_GW * 1e-9;    /* cm/GW -> cm/(W/cm^2) */
    double denom = 1.0 + beta * I0_wcm2 * L_eff_cm;
    if (denom <= 0.0) return 0.0;
    return 1.0 / denom;
}

/*
 * Optical limiting output intensity
 *
 * For an ideal optical limiter: output clamps at
 * I_out ~ 1/(beta*L_eff) regardless of input.
 *
 * Used for laser eye protection and sensor protection.
 */
double nlo_optical_limiting_output(double I_in_wcm2, double beta_cm_GW,
                                    double L_eff_cm) {
    double beta = beta_cm_GW * 1e-9;
    double denom = 1.0 + beta * I_in_wcm2 * L_eff_cm;
    if (denom <= 0.0) return 1.0 / (beta * L_eff_cm);
    return I_in_wcm2 / denom;
}

/*
 * L8: Stimulated Raman Scattering (SRS) Threshold Power
 *
 * SRS is an inelastic scattering process where a pump photon
 * is converted to a Stokes photon plus an optical phonon.
 *
 * The threshold for significant SRS in a single-mode fiber:
 *   P_th ~ 16 * A_eff / (g_R * L_eff)
 *
 * where g_R is the Raman gain coefficient [m/W].
 * For silica: g_R ~ 1e-13 m/W (peak) at 1550 nm.
 *
 * Smith, Appl. Opt. 11, 2489 (1972)
 */
double nlo_srs_threshold_power(double A_eff_m2, double g_R_m_W,
                                double L_eff_m) {
    if (g_R_m_W <= 0.0 || L_eff_m <= 0.0) return 1e100;
    return 16.0 * A_eff_m2 / (g_R_m_W * L_eff_m);
}

/*
 * L8: Stimulated Brillouin Scattering (SBS) Threshold Power
 *
 * SBS involves pump scattering from acoustic phonons.
 * The threshold is typically lower than SRS for narrowband pumps
 * but increases for broadband pumps.
 *
 *   P_th ~ 21 * A_eff / (g_B * L_eff) * (1 + Dnu_p/Dnu_B)
 *
 * where Dnu_p is the pump linewidth and Dnu_B is the
 * Brillouin gain bandwidth (~50 MHz for silica).
 *
 * SBS is important in fiber lasers, fiber sensors,
 * and can be used for slow light generation.
 */
double nlo_sbs_threshold_power(double A_eff_m2, double g_B_m_W,
                                double L_eff_m, double Dnu_B_MHz,
                                double Dnu_p_MHz) {
    if (g_B_m_W <= 0.0 || L_eff_m <= 0.0) return 1e100;
    double linewidth_factor = 1.0 + Dnu_p_MHz / Dnu_B_MHz;
    return 21.0 * A_eff_m2 / (g_B_m_W * L_eff_m) * linewidth_factor;
}