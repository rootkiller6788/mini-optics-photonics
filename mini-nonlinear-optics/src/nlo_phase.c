/* nlo_phase.c - Phase matching techniques for nonlinear optics
 * Birefringent phase matching, quasi-phase matching, acceptance bandwidths
 * Reference: Boyd Ch.2, Sutherland "Handbook of Nonlinear Optics" Ch.2
 */

#include "nlo_phase.h"
#include <math.h>
#include <stdio.h>

/*
 * Phase mismatch for SHG: Dk = k(2w) - 2*k(w)
 *
 * Dk = (4*pi/lambda_w) * (n_2w - n_w)
 *
 * Perfect phase matching requires n_2w = n_w.
 * In normal dispersion (n_2w > n_w), this is impossible
 * in isotropic media. Birefringent crystals use the
 * polarization dependence of the refractive index
 * to satisfy this condition.
 */
double nlo_phase_mismatch_shg(double lambda_nm, double n_fund, double n_shg) {
    double lambda_m = lambda_nm * 1e-9;
    if (lambda_m <= 0.0) return 0.0;
    return (4.0 * M_PI / lambda_m) * (n_shg - n_fund);
}

/*
 * Phase mismatch for SFG: Dk = k3 - k1 - k2
 *
 * k_i = 2*pi*n_i / lambda_i
 * Dk = 2*pi * (n3/lambda3 - n1/lambda1 - n2/lambda2)
 */
double nlo_phase_mismatch_sfg(double lambda1_nm, double lambda2_nm, double lambda3_nm,
                               double n1, double n2, double n3) {
    double l1 = lambda1_nm * 1e-9;
    double l2 = lambda2_nm * 1e-9;
    double l3 = lambda3_nm * 1e-9;
    if (l1 <= 0.0 || l2 <= 0.0 || l3 <= 0.0) return 0.0;
    double k1 = 2.0 * M_PI * n1 / l1;
    double k2 = 2.0 * M_PI * n2 / l2;
    double k3 = 2.0 * M_PI * n3 / l3;
    return k3 - k1 - k2;
}

/* General 3-wave phase mismatch */
double nlo_phase_mismatch_3wave(double k_out, double k_in1, double k_in2) {
    return k_out - k_in1 - k_in2;
}

/*
 * Check if phase matching is achieved
 * Phase matching is "close enough" if |Dk*L| < tolerance*pi
 * Typically tolerance ~ 0.5 (within a coherence length)
 */
int nlo_is_phase_matched(double Dk, double L_m, double tolerance) {
    return (fabs(Dk * L_m) < tolerance * M_PI) ? 1 : 0;
}

/*
 * L3: Phase Matching Angle -- Type I, Negative Uniaxial
 *
 * For Type I SHG in negative uniaxial crystal:
 *   o + o -> e(2w)
 *
 * Condition: n_o(w) = n_e(2w, theta_pm)
 *
 * Using index ellipsoid: 1/n_e^2(theta) = cos^2(theta)/n_o^2 + sin^2(theta)/n_e^2
 *
 * Solving for theta_pm:
 *   sin^2(theta_pm) = [(n_o(w))^{-2} - (n_o(2w))^{-2}]
 *                    / [(n_e(2w))^{-2} - (n_o(2w))^{-2}]
 *
 * Returns theta_pm in radians, or -1 if no solution exists
 * (indicating the birefringence is insufficient for PM).
 *
 * Boyd Eq.(2.4.5), Dmitriev et al. (1999)
 */
double nlo_pm_angle_typeI_neg_uniaxial(double n_o_w, double n_o_2w,
                                        double n_e_2w) {
    double inv_2_o_w  = 1.0 / (n_o_w  * n_o_w);
    double inv_2_o_2w = 1.0 / (n_o_2w * n_o_2w);
    double inv_2_e_2w = 1.0 / (n_e_2w * n_e_2w);

    double num = inv_2_o_w - inv_2_o_2w;
    double denom = inv_2_e_2w - inv_2_o_2w;

    if (fabs(denom) < 1e-20) return -1.0;

    double sin2_theta = num / denom;

    if (sin2_theta < 0.0 || sin2_theta > 1.0) return -1.0;

    return asin(sqrt(sin2_theta));
}

/*
 * Type II Phase Matching Angle, Negative Uniaxial
 *
 * Type II: o + e -> e(2w)  or  e + o -> e(2w)
 *
 * Condition: [n_o(w) + n_e(w, theta_pm)] / 2 = n_e(2w, theta_pm)
 *
 * This requires a more complex solution. The average of
 * ordinary and extraordinary indices at the fundamental
 * must match the extraordinary index at the second harmonic.
 *
 * For the simplified case where we assume:
 *   0.5*[n_o(w) + n_e(w,theta)] = n_e(2w, theta)
 *
 * Returns theta_pm in radians, or -1 if no solution.
 */
double nlo_pm_angle_typeII_neg_uniaxial(double n_o_w, double n_e_w,
                                         double n_o_2w, double n_e_2w) {
    /* For an exact solution, we need to solve:
     * [n_o_w + n_e_w(theta)] / 2 = n_e(2w, theta)
     * This is a transcendental equation in theta.
     * We use a simple bisection method. */

    double theta_lo = 0.0;
    double theta_hi = M_PI / 2.0;
    double f_lo, f_mid;

    /* n_e(theta) for fundamental at theta=0: n_o_w */
    /* n_e(theta) for fundamental at theta=pi/2: n_e_w */

    /* n_e(2w,theta) ranges from n_o_2w at theta=0 to n_e_2w at theta=pi/2 */

    /* f(theta) = n_e(2w,theta) - 0.5*(n_o_w + n_e(w,theta))
     * We want f(theta) = 0 */

    double inv_2_o_w  = 1.0 / (n_o_w  * n_o_w);
    double inv_2_e_w  = 1.0 / (n_e_w  * n_e_w);
    double inv_2_o_2w = 1.0 / (n_o_2w * n_o_2w);
    double inv_2_e_2w = 1.0 / (n_e_2w * n_e_2w);

    /* Check if solution exists by sign change */
    /* f(0) = n_o_2w - 0.5*(n_o_w + n_o_w) = n_o_2w - n_o_w */
    f_lo = n_o_2w - n_o_w;

    double f_hi;
    /* f(pi/2) = n_e_2w - 0.5*(n_o_w + n_e_w) */
    f_hi = n_e_2w - 0.5 * (n_o_w + n_e_w);

    if (f_lo * f_hi > 0.0) return -1.0;

    /* Bisection */
    int iter;
    for (iter = 0; iter < 50; iter++) {
        double theta_mid = (theta_lo + theta_hi) / 2.0;
        double ct = cos(theta_mid), st = sin(theta_mid);

        /* n_e(w,theta_mid) */
        double inv_n2_w = ct*ct * inv_2_o_w + st*st * inv_2_e_w;
        double n_e_w_theta = (inv_n2_w > 0.0) ? 1.0/sqrt(inv_n2_w) : n_o_w;

        /* n_e(2w,theta_mid) */
        double inv_n2_2w = ct*ct * inv_2_o_2w + st*st * inv_2_e_2w;
        double n_e_2w_theta = (inv_n2_2w > 0.0) ? 1.0/sqrt(inv_n2_2w) : n_o_2w;

        f_mid = n_e_2w_theta - 0.5 * (n_o_w + n_e_w_theta);

        if (f_mid * f_lo > 0.0) {
            theta_lo = theta_mid;
        } else {
            theta_hi = theta_mid;
        }

        if (fabs(theta_hi - theta_lo) < 1e-8) break;
    }

    return (theta_lo + theta_hi) / 2.0;
}

/*
 * General phase matching angle for SHG
 */
double nlo_pm_angle_shg(double n_fast_fund, double n_slow_fund,
                         double n_fast_shg, double n_slow_shg,
                         int pm_type, int uniaxial_sign) {
    if (pm_type == 0) {
        if (uniaxial_sign < 0) {
            return nlo_pm_angle_typeI_neg_uniaxial(n_fast_fund, n_fast_shg, n_slow_shg);
        } else {
            /* Positive uniaxial: Type I requires e+e->o, swap indices */
            return nlo_pm_angle_typeI_neg_uniaxial(n_fast_shg, n_fast_fund, n_slow_fund);
        }
    } else {
        if (uniaxial_sign < 0) {
            return nlo_pm_angle_typeII_neg_uniaxial(n_fast_fund, n_slow_fund,
                                                     n_fast_shg, n_slow_shg);
        } else {
            return nlo_pm_angle_typeII_neg_uniaxial(n_fast_shg, n_slow_shg,
                                                     n_fast_fund, n_slow_fund);
        }
    }
    return -1.0;
}

/*
 * Walk-off angle (Poynting vector walk-off)
 *
 * For the extraordinary beam, the Poynting vector (energy flow)
 * direction differs from the k-vector direction by angle rho:
 *
 *   tan(rho) = -(1/n_e) * d(n_e)/d(theta)
 *
 * For uniaxial crystals:
 *   tan(rho) = [(n_e^2 - n_o^2) / (2*n_o^2*n_e^2)] * sin(2*theta) * n_e^2(theta)
 *
 * Or simplified:
 *   rho = arctan( (n_e^2/n_o^2 - 1) * tan(theta) / (1 + n_e^2/n_o^2 * tan^2(theta)) )
 *
 * Walk-off limits the effective interaction length for
 * extraordinary beams. For BBO at 1064 nm type I:
 *   rho ~ 3 deg (~50 mrad), limiting L_eff for tightly focused beams.
 *
 * Boyd Eq.(2.4.11)
 */
double nlo_walkoff_angle(double n_o, double n_e, double theta_pm) {
    double st = sin(theta_pm);
    double ct = cos(theta_pm);
    double ratio = n_e / n_o;
    double ratio2 = ratio * ratio;

    double denom = ct * ct + ratio2 * st * st;
    if (fabs(denom) < 1e-20) return 0.0;

    double num = (ratio2 - 1.0) * sin(2.0 * theta_pm) / 2.0;
    return atan(num / denom);
}

/*
 * L4: Spectral Acceptance Bandwidth for SHG
 *
 * The phase mismatch varies with wavelength, limiting the
 * range of wavelengths that can be efficiently converted.
 *
 * FWHM spectral bandwidth:
 *   Dlambda_FWHM = 0.4429 * lambda / [L * |dn_fund/dlambda - dn_shg/dlambda|]
 *
 * This assumes a crystal of length L and Taylor expands
 * Dk around the phase matching wavelength.
 *
 * Typical values: Dlambda ~ 0.1-1 nm for a 1 cm crystal.
 *
 * Boyd Eq.(2.6.3-2.6.4)
 */
double nlo_spectral_acceptance_shg(double lambda_nm, double L_mm,
                                    double dndl_fund, double dndl_shg) {
    double lambda_um = lambda_nm * 1e-3;  /* nm -> um */
    double L_cm = L_mm / 10.0;             /* mm -> cm */
    double delta_dndl = fabs(dndl_fund - dndl_shg);  /* 1/um */
    if (L_cm <= 0.0 || delta_dndl <= 1e-30) return 1e10;
    return 0.4429 * lambda_um / (L_cm * delta_dndl) * 1000.0;  /* um -> nm */
}

/*
 * L4: Angular Acceptance Bandwidth for SHG
 *
 * Away from the phase matching angle, the efficiency drops.
 * The FWHM angular bandwidth (internal angle):
 *
 *   Dtheta_FWHM ~ 2*pi / [L * |d(Dk)/d(theta)|]
 *
 * For Type I SHG in negative uniaxial:
 *   d(Dk)/d(theta) = (4*pi/lambda_w)*n_o(w)^3*(n_e(2w)^{-2} - n_o(2w)^{-2})
 *                    * sin(2*theta_pm)
 *
 * Returns angular acceptance in radians (internal).
 *
 * Boyd Eq.(2.6.5)
 */
double nlo_angular_acceptance_shg(double lambda_nm, double L_mm,
                                   double n_o_w, double n_e_w,
                                   double n_o_2w, double n_e_2w,
                                   double theta_pm, int pm_type) {
    double lambda_um = lambda_nm * 1e-3;
    double L_um = L_mm * 1000.0;

    double inv_2_o_2w = 1.0 / (n_o_2w * n_o_2w);
    double inv_2_e_2w = 1.0 / (n_e_2w * n_e_2w);

    double dDk_dtheta;
    if (pm_type == 0) {
        /* Type I: dDk/dtheta */
        dDk_dtheta = (4.0 * M_PI / lambda_um)
                    * n_o_w * n_o_w * n_o_w
                    * (inv_2_e_2w - inv_2_o_2w)
                    * fabs(sin(2.0 * theta_pm));
    } else {
        /* Type II: more complex, approximate */
        dDk_dtheta = (4.0 * M_PI / lambda_um)
                    * n_o_w * n_o_w * n_o_w
                    * fabs(inv_2_e_2w - inv_2_o_2w)
                    * fabs(sin(2.0 * theta_pm));
    }

    if (L_um <= 0.0 || dDk_dtheta <= 1e-30) return 1e10;
    return 2.0 * M_PI / (L_um * dDk_dtheta);  /* radians */
}

/*
 * Thermal acceptance bandwidth
 *
 * Temperature changes shift the refractive indices and hence Dk.
 *
 * Dk(T) = Dk(T0) + d(Dk)/dT * (T - T0)
 *
 * When Dk*L ~ 2*pi, the efficiency drops to zero.
 * The FWHM thermal bandwidth is:
 *   DT_FWHM ~ 2*pi / [L * |d(Dk)/dT|]
 *
 * where d(Dk)/dT depends on the thermo-optic coefficients dn/dT.
 *
 * Typical values: 5-20 K*cm for common NLO crystals.
 */
double nlo_thermal_acceptance_shg(double L_mm, double dk_dT) {
    double L_m = L_mm * 1e-3;
    double abs_dk_dT = fabs(dk_dT);
    if (L_m <= 0.0 || abs_dk_dT <= 1e-30) return 1e10;
    return 2.0 * M_PI / (L_m * abs_dk_dT);
}

/*
 * L4: Quasi-Phase Matching (QPM) Period
 *
 * QPM uses periodic reversal of the nonlinear coefficient
 * sign to compensate for phase mismatch.
 *
 * For m-th order QPM:
 *   Lambda = m * 2*pi / Dk = m * lambda_w / [2*(n_2w - n_w)]
 *
 * The grating period Lambda is typically 5-30 um for
 * visible/IR SHG in PPLN.
 *
 * First-order (m=1) QPM uses the largest domain period
 * and gives the highest efficiency.
 *
 * Boyd Sec.2.4.3, Fejer et al. (1992)
 */
double nlo_qpm_period(double Dk, int order) {
    if (order <= 0) order = 1;
    double abs_dk = fabs(Dk);
    if (abs_dk < 1e-20) return 1e10;
    return order * 2.0 * M_PI / abs_dk;
}

/*
 * QPM effective nonlinear coefficient
 *
 * For m-th order QPM with a 50% duty cycle square grating:
 *   d_Q = (2/(m*pi)) * d_eff
 *
 * First-order QPM: d_Q = (2/pi)*d_eff ~ 0.637*d_eff
 * Third-order QPM: d_Q = (2/(3*pi))*d_eff ~ 0.212*d_eff
 *
 * Higher orders reduce the effective nonlinearity but allow
 * using longer grating periods which are easier to fabricate.
 */
double nlo_qpm_deff(double d_eff_pm_V, int order) {
    if (order <= 0) order = 1;
    double odd_order = 2 * (order / 2) + 1;  /* enforce odd order */
    if (odd_order > 1 && order % 2 == 0) order = order + 1;
    if (order % 2 == 0) order = 1;
    return d_eff_pm_V * 2.0 / (order * M_PI);
}

/*
 * Optimal QPM period for SHG at given temperature
 *
 * Lambda = lambda_fund / [2*(n_2w(T) - n_w(T))]
 *
 * Temperature tuning is the primary method for achieving
 * phase matching in QPM devices. By heating/cooling the
 * crystal, the refractive indices shift, changing the
 * required grating period.
 *
 * @param crystal         crystal with Sellmeier + dn/dT data
 * @param lambda_fund_nm  fundamental wavelength [nm]
 * @param T_C             temperature [degrees Celsius]
 * @param order           QPM order (1=first, 3=third, etc.)
 * @return                grating period [um]
 */
double nlo_qpm_period_for_shg(const NLOCrystal *crystal,
                               double lambda_fund_nm, double T_C, int order) {
    double lambda_um = lambda_fund_nm * 1e-3;
    double lambda_shg_um = lambda_um / 2.0;

    /* Refractive indices at fundamental and SHG wavelengths */
    double n_w = nlo_sellmeier_no(crystal, lambda_um);
    double n_2w = nlo_sellmeier_no(crystal, lambda_shg_um);

    /* Temperature correction: n(T) = n(T0) + dn/dT * (T - 20) */
    double dT = T_C - 20.0;
    n_w += crystal->dn_dT_o * 1e-6 * dT;
    n_2w += crystal->dn_dT_o * 1e-6 * dT;

    double Dn = n_2w - n_w;
    if (fabs(Dn) < 1e-20) return 1e10;

    if (order <= 0) order = 1;
    return order * lambda_um / (2.0 * Dn);
}

/*
 * Temperature tuning rate for QPM period
 *
 * dLambda/dT describes how much the optimal grating period
 * changes with temperature. This is used to design
 * fanned grating structures for broad temperature tuning.
 */
double nlo_qpm_temperature_tuning(const NLOCrystal *crystal,
                                   double lambda_fund_nm, double T_C) {
    double dT = 0.1;  /* small temperature step */
    double L1 = nlo_qpm_period_for_shg(crystal, lambda_fund_nm, T_C - dT, 1);
    double L2 = nlo_qpm_period_for_shg(crystal, lambda_fund_nm, T_C + dT, 1);
    return (L2 - L1) / (2.0 * dT);
}

/*
 * Maximum conversion efficiency for m-th order QPM
 *
 * eta_max = [2/(m*pi)]^2  (relative to perfect BPM with same d_eff)
 *
 * First-order QPM: eta_max ~ 0.405 (41% of perfect BPM)
 * This efficiency penalty is compensated by the ability to
 * use d_33 in LiNbO3 (which is ~7x larger than d_31 for BPM).
 */
double nlo_qpm_max_efficiency(int order) {
    if (order <= 0) order = 1;
    double factor = 2.0 / (order * M_PI);
    return factor * factor;
}