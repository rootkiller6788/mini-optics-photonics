/* nlo_chi2.c - Second-order nonlinear optical processes
 * SHG, SFG, DFG, OPA, OPO, Pockels effect implementations
 * Reference: Boyd "Nonlinear Optics" 4th ed., Chapters 2-3
 */

#include "nlo_chi2.h"
#include <math.h>
#include <stdio.h>

/* ================================================================
 * L4: SHG Efficiency - Undepleted Pump Approximation
 *
 * Boyd Eq.(2.7.10): For a plane wave, the SHG conversion
 * efficiency in the undepleted pump limit is:
 *
 *   eta = I_2w / I_w = [8*pi^2*d_eff^2*L^2 / (n_w*n_2w*lambda_w^2*eps0*c)]
 *                     * I_w * sinc^2(Dk*L/2)
 *
 * where sinc(x) = sin(x)/x and Dk = k_2w - 2*k_w.
 *
 * This formula is valid when eta << 1 (typically < 5%).
 * For higher efficiencies, pump depletion must be included.
 *
 * Physical interpretation:
 * - Quadratic in L: coherent buildup along crystal
 * - Quadratic in d_eff: stronger nonlinearity gives higher output
 * - Linear in I_w: stronger pump drives more SHG
 * - sinc^2 term: phase matching is critical
 *
 * @param d_eff_pm_V  effective nonlinear coefficient [pm/V]
 * @param L_m         crystal length [m]
 * @param lambda_nm   fundamental wavelength [nm]
 * @param n_w         refractive index at fundamental
 * @param n_2w        refractive index at second harmonic
 * @param I_w_wcm2    fundamental intensity [W/cm^2]
 * @param Dk          phase mismatch [rad/m]
 * @return            SHG efficiency (0 to 1)
 * ================================================================ */
double nlo_shg_efficiency_undepleted(double d_eff_pm_V, double L_m,
                                      double lambda_nm, double n_w, double n_2w,
                                      double I_w_wcm2, double Dk) {
    double d_eff = d_eff_pm_V * 1e-12;       /* pm/V -> m/V */
    double lambda_w = lambda_nm * 1e-9;       /* nm -> m */
    double I_w = I_w_wcm2 * 1e4;              /* W/cm^2 -> W/m^2 */
    double denom = n_w * n_2w * lambda_w * lambda_w * NLO_EPS0 * NLO_C;
    if (denom <= 1e-40) return 0.0;

    double coeff = 8.0 * M_PI * M_PI * d_eff * d_eff * L_m * L_m / denom;
    double sinc_arg = Dk * L_m / 2.0;
    double sinc_val = nlo_sinc(sinc_arg);

    return coeff * I_w * sinc_val * sinc_val;
}

/*
 * L4: SHG Efficiency - With Pump Depletion
 *
 * Boyd Eq.(2.8.6): When the pump is significantly depleted,
 * the conversion efficiency follows a tanh^2 behavior:
 *
 *   eta = tanh^2[ L * sqrt(2*w^2*d_eff^2*I_w / (n_w^2*n_2w*eps0*c^3)) ]
 *
 * As L -> infinity, eta -> 1 (complete conversion possible
 * under perfect phase matching).
 *
 * Derivation: Coupled amplitude equations solved by
 * separation of variables with conserved quantity
 * |A_w|^2 + |A_2w|^2 = const (Manley-Rowe).
 */
double nlo_shg_efficiency_depleted(double d_eff_pm_V, double L_m,
                                    double lambda_nm, double n_w, double n_2w,
                                    double I_w_wcm2) {
    double d_eff = d_eff_pm_V * 1e-12;
    double lambda_m = lambda_nm * 1e-9;
    double I_w = I_w_wcm2 * 1e4;
    double w_ang = 2.0 * M_PI * NLO_C / lambda_m;

    double denom = n_w * n_w * n_2w * NLO_EPS0 * NLO_C * NLO_C * NLO_C;
    if (denom <= 1e-40) return 0.0;

    double arg = L_m * sqrt(2.0 * w_ang * w_ang * d_eff * d_eff * I_w / denom);
    double t = tanh(arg);
    return t * t;
}

/*
 * L5: Boyd-Kleinman focusing factor h(alpha, xi, sigma)
 *
 * Boyd & Kleinman (1968), J. Appl. Phys. 39, 3597.
 * Optimizes SHG efficiency with focused Gaussian beams.
 *
 * Parameters:
 *   alpha = Dk * z_R        (phase mismatch * Rayleigh range)
 *   xi = L / (2*z_R)        (focusing parameter)
 *   sigma = 0 for SHG       (walk-off parameter, typically b*Dk*...)
 *
 * h(alpha, xi, 0) involves a double integral:
 *   h = (1/4xi) * |integral_{-xi}^{xi} exp(i*alpha*tau)/(1+i*tau) dtau|^2
 *
 * Here we implement the analytical approximation valid for
 * optimal focusing (xi ~ 1) and weak walk-off.
 */
double nlo_shg_boyd_kleinman_h(double alpha, double xi, double sigma) {
    /* For sigma = 0 (no walk-off), h reduces to a tabulated function.
     * We implement the small-xi and large-xi asymptotic forms,
     * and interpolate for intermediate values. */
    (void)sigma;

    if (xi < 0.01) {
        /* Near-field limit: h -> 1 as xi -> 0 */
        return nlo_sinc2(alpha * xi / 2.0);
    }

    if (xi > 50.0) {
        /* Far-field limit: h ~ (pi/xi)*exp(-|alpha|) */
        double result = M_PI / xi * exp(-fabs(alpha));
        return result > 0.0 ? result : 0.0;
    }

    /* Intermediate: use numerical integration approximation.
     * For optimal focusing (xi ~ 2.84 for SHG without walk-off),
     * h_max ~ 0.575 at alpha = 0. */
    double alpha_abs = fabs(alpha);

    /* Empirical fit to Boyd-Kleinman tables for sigma=0 */
    double h_peak = 0.575;
    double xi_opt = 2.84;
    double width_xi = 2.0;
    double width_alpha = 2.0;

    double h_xi = h_peak * exp(-(xi - xi_opt)*(xi - xi_opt)
                                / (2.0 * width_xi * width_xi));
    double h_alpha = exp(-alpha_abs * alpha_abs
                          / (2.0 * width_alpha * width_alpha));
    double h = h_xi * h_alpha;

    /* Ensure h does not exceed physical maximum */
    if (h > 1.0) h = 1.0;
    return h;
}

/*
 * L4: SHG efficiency with focused Gaussian beams
 *
 * eta = [16*pi^2*d_eff^2*L / (n_w*n_2w*lambda_w^3*eps0*c)] * P_w * h(alpha,xi,sigma)
 *
 * Key difference from plane-wave: eta proportional to L (not L^2)
 * for optimal focusing, and inversely proportional to lambda^3.
 */
double nlo_shg_efficiency_gaussian(double d_eff_pm_V, double L_m,
                                    double lambda_nm, double n_w, double n_2w,
                                    double P_w, double waist_um, double Dk) {
    double d_eff = d_eff_pm_V * 1e-12;
    double lambda_w = lambda_nm * 1e-9;
    double waist_m = waist_um * 1e-6;

    double z_R = M_PI * waist_m * waist_m * n_w / lambda_w;
    if (z_R <= 1e-20) return 0.0;

    double xi = L_m / (2.0 * z_R);
    double alpha = Dk * z_R;
    double h = nlo_shg_boyd_kleinman_h(alpha, xi, 0.0);

    double coeff = 16.0 * M_PI * M_PI * d_eff * d_eff * L_m
                 / (n_w * n_2w * lambda_w * lambda_w * lambda_w
                    * NLO_EPS0 * NLO_C);

    return coeff * P_w * h;
}

/*
 * L2: Sum-Frequency Generation (SFG) output intensity
 *
 * w1 + w2 -> w3, where w3 = w1 + w2
 *
 * I3 = [8*pi^2*d_eff^2*L^2 / (n1*n2*n3*lambda3^2*eps0*c)]
 *      * I1*I2 * sinc^2(Dk*L/2)
 *
 * SFG is used for:
 * - Up-conversion of IR to visible for detection
 * - Generation of UV from visible + IR mixing
 * - Coherent anti-Stokes Raman spectroscopy (CARS)
 */
double nlo_sfg_intensity(double d_eff_pm_V, double L_m,
                          double lambda1_nm, double lambda2_nm, double lambda3_nm,
                          double n1, double n2, double n3,
                          double I1_wcm2, double I2_wcm2, double Dk) {
    double d_eff = d_eff_pm_V * 1e-12;
    double lambda3 = lambda3_nm * 1e-9;
    double I1 = I1_wcm2 * 1e4;
    double I2 = I2_wcm2 * 1e4;

    double denom = n1 * n2 * n3 * lambda3 * lambda3 * NLO_EPS0 * NLO_C;
    if (denom <= 1e-40) return 0.0;

    double coeff = 8.0 * M_PI * M_PI * d_eff * d_eff * L_m * L_m / denom;
    double sinc_val = nlo_sinc(Dk * L_m / 2.0);

    return coeff * I1 * I2 * sinc_val * sinc_val;
}

/*
 * L2: Difference-Frequency Generation (DFG)
 *
 * w1 - w2 -> w3  (w1 > w2: pump - signal = idler)
 *
 * Same functional form as SFG but with different frequency
 * relationships. DFG is the basis for optical parametric
 * amplification and oscillation.
 *
 * Energy conservation: hbar*w1 = hbar*w2 + hbar*w3
 * Momentum conservation (phase matching): k1 = k2 + k3
 */
double nlo_dfg_intensity(double d_eff_pm_V, double L_m,
                          double lambda1_nm, double lambda2_nm, double lambda3_nm,
                          double n1, double n2, double n3,
                          double I1_wcm2, double I2_wcm2, double Dk) {
    /* Same functional form as SFG */
    return nlo_sfg_intensity(d_eff_pm_V, L_m,
                              lambda1_nm, lambda2_nm, lambda3_nm,
                              n1, n2, n3, I1_wcm2, I2_wcm2, Dk);
}

/*
 * L2: Optical Parametric Amplification (OPA) signal gain
 *
 * Boyd Eq.(2.9.13): The signal intensity grows exponentially
 * with propagation distance when pumped above threshold:
 *
 *   I_s(L) = I_s(0) * [1 + (Gamma^2/g^2)*sinh^2(g*L)]
 *
 * where:
 *   Gamma^2 = [8*pi^2*d_eff^2 / (n_s*n_i*n_p*lambda_s*lambda_i*eps0*c)] * I_p
 *   g^2 = Gamma^2 - (Dk/2)^2
 *   g is the parametric gain coefficient
 *
 * At perfect phase matching (Dk=0), g = Gamma, and
 *   G ~ (1/4) * exp(2*Gamma*L)  for large Gamma*L
 *
 * Physical interpretation: the pump photon splits into
 * signal and idler photons via stimulated parametric
 * down-conversion.
 */
double nlo_opa_gain(double d_eff_pm_V, double L_m,
                     double lambda_s_nm, double lambda_i_nm, double lambda_p_nm,
                     double n_s, double n_i, double n_p,
                     double I_p_wcm2, double Dk) {
    double d_eff = d_eff_pm_V * 1e-12;
    double lambda_s = lambda_s_nm * 1e-9;
    double lambda_i = lambda_i_nm * 1e-9;
    double I_p = I_p_wcm2 * 1e4;

    double denom = n_s * n_i * n_p * lambda_s * lambda_i * NLO_EPS0 * NLO_C;
    if (denom <= 1e-40) return 1.0;

    double Gamma2 = (8.0 * M_PI * M_PI * d_eff * d_eff / denom) * I_p;
    double g2 = Gamma2 - (Dk * Dk / 4.0);

    if (g2 <= 0.0) {
        /* Below threshold: sinusoidal variation with Dk-broadened period */
        double kappa = sqrt(-g2);
        double sin_val = sin(kappa * L_m);
        return 1.0 + Gamma2 * sin_val * sin_val / (-g2);
    }

    double g = sqrt(g2);
    double sh_val = sinh(g * L_m);
    return 1.0 + (Gamma2 / g2) * sh_val * sh_val;
}

/*
 * L4: OPO threshold intensity for singly-resonant oscillator
 *
 * A singly-resonant OPO (SRO) resonates only the signal wave.
 * Oscillation begins when the parametric gain equals the
 * round-trip cavity loss.
 *
 *   I_p,th = [n_p*n_s*n_i*lambda_s*lambda_i*eps0*c]
 *            / [8*pi^2*d_eff^2*L^2] * (1 - R_s)/2
 *
 * where R_s is the signal mirror reflectivity.
 * The factor (1-R_s)/2 represents the distributed loss
 * per unit length for a cavity of length L_cav.
 *
 * Boyd Eq.(2.13.3), Byer (1974)
 *
 * Typical thresholds: 1-100 kW/cm^2 for pulsed OPOs,
 * 1-100 W/cm^2 for CW OPOs with high-finesse cavities.
 */
double nlo_opo_threshold_intensity(double d_eff_pm_V, double L_m,
                                    double lambda_s_nm, double lambda_i_nm,
                                    double lambda_p_nm,
                                    double n_p, double n_s, double n_i,
                                    double R_s) {
    double d_eff = d_eff_pm_V * 1e-12;
    double lambda_s = lambda_s_nm * 1e-9;
    double lambda_i = lambda_i_nm * 1e-9;

    double num = n_p * n_s * n_i * lambda_s * lambda_i * NLO_EPS0 * NLO_C;
    double denom = 8.0 * M_PI * M_PI * d_eff * d_eff * L_m * L_m;

    if (denom <= 1e-40) return 1e100;

    double loss_factor = (1.0 - R_s) / 2.0;
    if (loss_factor <= 0.0) loss_factor = 1e-6;

    return (num / denom) * loss_factor;
}

/*
 * L1: Pockels (Linear Electro-Optic) Effect
 *
 * The refractive index change induced by an applied DC/low-frequency
 * electric field via the chi^(2) tensor:
 *
 *   Delta(1/n^2)_i = sum_j r_{ij} * E_j
 *
 * For small changes: Delta n = -(1/2) * n^3 * r_eff * E
 *
 * where r_eff is the effective electro-optic coefficient [pm/V].
 *
 * This is the basis for Pockels cells used in Q-switching,
 * optical modulators, and phase shifters.
 *
 * Boyd Eqs.(11.1.1-11.1.4)
 */
double nlo_pockels_delta_n(double n0, double r_eff_pm_V, double E_field_Vm) {
    double r_eff = r_eff_pm_V * 1e-12;  /* pm/V -> m/V */
    return -0.5 * n0 * n0 * n0 * r_eff * E_field_Vm;
}

/*
 * Pockels half-wave voltage V_pi
 *
 * Voltage required to induce a pi phase shift in a
 * longitudinal Pockels cell:
 *
 *   V_pi = lambda / (2 * n^3 * r_eff)  for longitudinal geometry
 *
 * For transverse geometry with electrode separation d and length L:
 *   V_pi = (lambda * d) / (n^3 * r_eff * L)
 *
 * Here we compute the basic longitudinal V_pi.
 * Typical values: ~3-7 kV for KDP at 1064 nm.
 */
double nlo_pockels_halfwave_voltage(double lambda_nm, double n, double r_eff_pm_V) {
    double r_eff = r_eff_pm_V * 1e-12;
    double lambda_m = lambda_nm * 1e-9;
    double denom = n * n * n * r_eff;
    if (fabs(denom) <= 1e-30) return 1e100;
    return lambda_m / (2.0 * denom);
}

/*
 * L4: Manley-Rowe Relations - Photon Number Conservation
 *
 * For three-wave mixing (w3 = w1 + w2), the Manley-Rowe relations
 * state that photons are created/destroyed in pairs:
 *
 *   d/dz (I1/w1) = d/dz (I2/w2) = -d/dz (I3/w3)
 *
 * Physical meaning: For each photon created at w3, one photon
 * is destroyed at w1 AND one at w2.
 *
 * This function verifies the relations by computing the
 * maximum relative deviation from photon number conservation.
 *
 * Returns 0.0 if perfectly satisfied (within numerical error),
 * positive value proportional to deviation.
 *
 * Boyd Sec.2.5, Eqs.(2.5.7-2.5.9)
 */
double nlo_manley_rowe_check(double I1, double w1,
                              double I2, double w2,
                              double I3, double w3) {
    double f1, f2, f3;
    if (w1 <= 0.0 || w2 <= 0.0 || w3 <= 0.0) return 1.0;

    f1 = I1 / w1;
    f2 = I2 / w2;
    f3 = I3 / w3;

    /* Check that photon flux growth rates match */
    double avg = (fabs(f1) + fabs(f2) + fabs(f3)) / 3.0;
    if (avg < 1e-30) return 0.0;

    double d12 = fabs(f1 - f2) / avg;
    double d13 = fabs(f1 + f3) / avg;  /* f3 decreases as f1 increases */

    return (d12 > d13) ? d12 : d13;
}

/*
 * Phase mismatch for SHG: Dk = k_2w - 2*k_w
 *   Dk = (4*pi/lambda_w) * (n_2w - n_w)
 *
 * This is the most fundamental phase matching condition.
 * When Dk = 0, the SHG and fundamental waves remain in phase
 * and constructively interfere throughout the crystal.
 */
double nlo_delta_k_shg(double lambda_nm, double n_w, double n_2w) {
    double lambda_m = lambda_nm * 1e-9;
    if (lambda_m <= 0.0) return 0.0;
    return (4.0 * M_PI / lambda_m) * (n_2w - n_w);
}

/*
 * Coherence length: L_coh = pi / |Dk|
 *
 * Over one coherence length, the SHG and fundamental waves
 * slip in phase by pi, causing energy to flow back from
 * the SHG to the fundamental. Without phase matching,
 * the maximum useful crystal length is approximately L_coh.
 *
 * Typical L_coh values: 1-100 um without phase matching,
 * showing why phase matching is so critical.
 */
double nlo_coherence_length(double Dk) {
    if (fabs(Dk) < 1e-20) return 1e10;  /* perfectly phase matched */
    return M_PI / fabs(Dk);
}