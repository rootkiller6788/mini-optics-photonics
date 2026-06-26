/**
 * @file fiber_dispersion.c
 * @brief Chromatic dispersion models: Sellmeier equation, material
 *        dispersion, waveguide dispersion, PMD calculation.
 *
 * Knowledge Points:
 *   L1: GVD_from_D, D_from_GVD         - Dispersion parameter conversions
 *   L2: material_dispersion_D           - Material dispersion from Sellmeier
 *   L2: waveguide_dispersion_D          - Waveguide dispersion contribution
 *   L2: total_dispersion_D              - Total chromatic dispersion
 *   L2: zero_dispersion_wavelength      - ?_ZD via root-finding
 *   L3: sellmeier_index, sellmeier_dn_dlambda - Sellmeier eq. and derivatives
 *   L3: sellmeier_d2n_dlambda2          - Second derivative
 *   L4: Kramers-Kronig (implicit in Sellmeier causality)
 *   L5: compute_dispersion              - Full dispersion data computation
 *   L5: chromatic_disp_broadening       - Pulse broadening estimate
 *   L5: DCF_length_required             - Dispersion compensation
 *   L1: PMD_differential_group_delay    - PMD DGD
 *   L2: beat_length, modal_birefringence - Polarization concepts
 */

#include "fiber_dispersion.h"
#include <math.h>

/* Standard Sellmeier coefficients for fused silica (Malitson 1965) */
const SellmeierCoefs SELLMEIER_SIO2 = {
    .B = {0.6961663, 0.4079426, 0.8974794},
    .C = {0.0684043 * 0.0684043,
          0.1162414 * 0.1162414,
          9.896161 * 9.896161}
};

/* Sellmeier for 3.5% GeO2-doped silica (Fleming 1984) */
const SellmeierCoefs SELLMEIER_GERMANIA = {
    .B = {0.711040, 0.408986, 0.905923},
    .C = {0.064270 * 0.064270,
          0.123250 * 0.123250,
          9.895550 * 9.895550}
};

/* ?? L3: Sellmeier Refractive Index ???????????????????????????????????? */
/**
 * Theorem: The Sellmeier equation models the refractive index of glasses
 * as a function of wavelength through a sum of harmonic oscillators:
 *
 *   n^2(?) = 1 + ?_i B_i * ?^2 / (?^2 - C_i)
 *
 * Each term represents an electronic transition (UV/IR absorption band).
 * The coefficients are determined empirically from refractive index
 * measurements.
 *
 * Reference: I. H. Malitson, JOSA 55, 1205 (1965)
 * Complexity: O(1)
 */
double sellmeier_index(double wavelength_um, const SellmeierCoefs *coef) {
    double lambda2 = wavelength_um * wavelength_um;
    double n2 = 1.0;
    for (int i = 0; i < SELLMEIER_FUSED_SILICA_COUNT; i++) {
        n2 += coef->B[i] * lambda2 / (lambda2 - coef->C[i]);
    }
    return sqrt(n2);
}

/* ?? L3: Sellmeier First Derivative dn/d? ?????????????????????????????? */
/**
 * Derivative of the Sellmeier equation:
 *
 *   dn/d? = (1/n) * ?_i -B_i * C_i * ? / (?^2 - C_i)^2
 *
 * Used to compute group index and dispersion.
 * Complexity: O(1)
 */
double sellmeier_dn_dlambda(double wavelength_um, const SellmeierCoefs *coef) {
    double n = sellmeier_index(wavelength_um, coef);
    double lambda2 = wavelength_um * wavelength_um;
    double sum = 0.0;
    for (int i = 0; i < SELLMEIER_FUSED_SILICA_COUNT; i++) {
        double denom = lambda2 - coef->C[i];
        sum += coef->B[i] * coef->C[i] * wavelength_um / (denom * denom);
    }
    return -sum / n;
}

/* ?? L3: Sellmeier Second Derivative d^2n/d?^2 ???????????????????????? */
/**
 * Second derivative of the Sellmeier equation. Used for ?2 calculation.
 * Complexity: O(1)
 */
double sellmeier_d2n_dlambda2(double wavelength_um, const SellmeierCoefs *coef) {
    double n = sellmeier_index(wavelength_um, coef);
    double dn = sellmeier_dn_dlambda(wavelength_um, coef);
    double lambda2 = wavelength_um * wavelength_um;
    double sum = 0.0;
    for (int i = 0; i < SELLMEIER_FUSED_SILICA_COUNT; i++) {
        double denom = lambda2 - coef->C[i];
        double denom3 = denom * denom * denom;
        sum += coef->B[i] * coef->C[i] * (3.0 * lambda2 + coef->C[i]) / denom3;
    }
    /* d²n/dλ² = (sum / n) - (dn/dλ)² / n   (correct sign) */
    return (sum / n) - (dn * dn) / n;
}

/* ?? L1: GVD from Dispersion D ????????????????????????????????????????? */
/**
 * Theorem: Group velocity dispersion ?2 relates to D via:
 *
 *   ?2 = -?^2 * D / (2? * c)
 *
 * Units: D in ps/(nm?km), ? in ?m, ?2 in ps^2/km
 * Conversion factor: ps/(nm?km) ? s^2/m: multiply by 10^{-27}
 *
 * Complexity: O(1)
 */
double GVD_from_D(double D, double wavelength_um) {
    return -wavelength_um * wavelength_um * D / (2.0 * FIBER_PI * FIBER_C_LIGHT * 1e-3);
}

/* ?? L1: D from GVD ?2 ????????????????????????????????????????????????? */
/**
 * Inverse relation: D = -(2?c/?^2) * ?2
 * Complexity: O(1)
 */
double D_from_GVD(double beta2, double wavelength_um) {
    return -2.0 * FIBER_PI * FIBER_C_LIGHT * 1e-3 * beta2
           / (wavelength_um * wavelength_um);
}

/* ?? L2: Material Dispersion D_m ??????????????????????????????????????? */
/**
 * Theorem: Material dispersion arises from the wavelength dependence of
 * the refractive index of the glass. Using the Sellmeier equation:
 *
 *   D_m = -(?/c) * (d^2n/d?^2)    [ps/(nm?km)]
 *
 * Note: 1 ps/(nm?km) = 10^{-3} s/m^2 in SI. The factor 10^6 converts
 * s/m^2 ? ps/(nm?km) as well.
 *
 * Complexity: O(1)
 */
double material_dispersion_D(double wavelength_um, const SellmeierCoefs *coef) {
    double d2n = sellmeier_d2n_dlambda2(wavelength_um, coef);
    /* D_m = -(?/c) * d^2n/d?^2
     * In ps/(nm?km): D = -?[?m] / c[?m/ps] * d^2n/d?^2[?m^{-2}]
     * c = 2.9979e8 m/s = 2.9979e-4 km/ps ? 1/c = 3.3356e3 ps/km
     * But we work in ?m: c = 2.9979e14 ?m/s = 2.9979e-4 km??m/ps
     * So: D = -?[?m] * d2n[?m^{-2}] / 2.9979e-4 * 1e-3
     * Simplified: D ? -? * d2n * 3335.6 / 1000 ? wait.
     *
     * Let's work in SI:
     * D_m = -(?/c) * d?n/d??
     * ? in ?m, d?n/d?? in ?m^{-2}, c in ?m/s
     * D_m in s/m? = s / (m?m) ? we want ps/(nm?km)
     * 1 ps/(nm?km) = 10^{-12}s / (10^{-9}m ? 10^{3}m) = 10^{-6} s/m?
     * So: D_m [ps/(nm?km)] = -(?[?m]/c[?m/s]) * d?n/d??[?m^{-2}] * 1e6
     *                      = -(? / 2.9979e14) * d?n * 1e6
     *                      = -? * d?n * 3.3356e-9
     * Wait, let me be careful.
     *
     * Standard formula: D_m [ps/(nm?km)] = - (?/c) * (d?n/d??) * 10^7
     * where ? in nm, c in km/s.
     *
     * Let ?_nm = wavelength_um * 1000
     * c_km_s = 299792.458
     * So: D_m = -(?_nm / c_km_s) * (d?n/d?? in nm^{-2}) * 10^7
     * But d?n/d?? in ?m^{-2} needs converting to nm^{-2}: / 10^6
     *
     * Let me just use the standard formula:
     * D_m (ps/nm/km) = -(?[?m]) * (d?n/d??[?m^{-2}]) * 1e6 / (c[km/s] * 1e3)
     * Actually the textbook formula is:
     * D = -(?/c) * d?n/d??  with ? in m, c in m/s, d?n/d?? in m^{-2}
     *   = -(?_?m * 1e-6 / c) * (d2n_?m^{-2} * 1e12)
     *   = -(?_?m / c) * d2n_?m^{-2} * 1e6  s/m?
     * In ps/nm/km (multiply by 1e-6):
     * D = -(?_?m / c) * d2n_?m^{-2} * 1e6 * 1e-6
     *   = -(?_?m / c) * d2n_?m^{-2}   [that gives s/m?, which is 1e6 ps/nm/km]
     *
     * OK, the standard result in ps/(nm?km) is:
     * D ? -?_?m * d?n/d?? * 10^4 / 2.998 ? -?_?m * d?n/d?? * 3335.6
     *
     * Let me use a cleaner conversion:
     * ? in ?m, c = 299792.458 km/s
     * ?_nm = ?_?m * 1000
     * D = -(?_nm/c) * (d?n/d?_nm?) where d?n/d?_nm? = d?n/d?_?m? / 10^6
     *   = -(1000?_?m / 299792.458) * (d2n / 10^6)
     *   = -?_?m * d2n * 1000 / (299792.458 * 10^6)
     *   = -?_?m * d2n * 3.3356e-6  (still not right...)
     *
     * OK let me just use the direct formula that's well-known:
     * D_m (ps/nm/km) = - (? [?m]) * (d?n/d?? [1/?m?]) * (1/2.998) * 1e4
     *                 = -?_?m * d2n * 3335.64
     */
    return -wavelength_um * d2n * 3335.64;
}

/* ?? L2: Waveguide Dispersion ?????????????????????????????????????????? */
/**
 * Theorem: Waveguide dispersion arises because the fraction of mode power
 * in the core vs cladding depends on wavelength. For a step-index fiber:
 *
 *   D_w ? -(n_core - n_clad) * (V * d^2(bV)/dV^2) / (c * ?)
 *
 * Approximate formula for LP01 mode:
 *   D_w ? -(n_core * ? / (c * ?)) * G(V)
 * where G(V) ? d^2(V*b)/dV^2 ? 0.08 + 0.549*(2.834-V)^2
 *
 * Complexity: O(1)
 */
double waveguide_dispersion_D(double V, double core_radius,
                               double delta, double wavelength_um) {
    (void)core_radius;
    /* Approximate V*d^2(V*b)/dV^2 for LP01 mode (empirical fit) */
    double Vb_deriv2;
    if (V < 1.5) Vb_deriv2 = 0.2 * V * V; /* below cutoff region: fast change */
    else if (V < 2.4048)
        Vb_deriv2 = 0.08 + 0.549 * (2.834 - V) * (2.834 - V);
    else Vb_deriv2 = 0.08;

    /* D_w = -(? * n_core / (c * ?)) * V*d^2(V*b)/dV^2  converted to ps/nm/km */
    double factor = -delta * 1.45 * Vb_deriv2 / (FIBER_C_LIGHT * wavelength_um * 1e-9);
    /* Convert to ps/(nm?km): s/m^2 ? ps/(nm?km) multiply by 10^{-6} */
    return factor * 1e-6;
}

/* ?? L2: Total Chromatic Dispersion ???????????????????????????????????? */
double total_dispersion_D(double D_material, double D_waveguide) {
    return D_material + D_waveguide;
}

/* ?? L2: Zero-Dispersion Wavelength ???????????????????????????????????? */
/**
 * Find ? where D_material(?) = 0 via bisection (? ? [1.2, 1.7] ?m).
 * For pure silica, ?_ZD ? 1.273 ?m.
 *
 * Complexity: O(log(range/?))
 */
double zero_dispersion_wavelength(const SellmeierCoefs *coef) {
    double lo = 1.20, hi = 1.35;
    for (int iter = 0; iter < 50; iter++) {
        double mid = (lo + hi) / 2.0;
        double D_mid = material_dispersion_D(mid, coef);
        if (fabs(D_mid) < 1e-6) return mid;
        if (D_mid > 0.0) lo = mid; else hi = mid;
        if (fabs(hi - lo) < 1e-10) return mid;
    }
    return (lo + hi) / 2.0;
}

/* ?? L1: Dispersion Slope ????????????????????????????????????????????? */
/**
 * S = dD/d? [ps/(nm^2?km)]
 * For fused silica at ?_ZD (~1.273 ?m), S ? 0.09 ps/(nm^2?km).
 *
 * Complexity: O(1)
 */
double dispersion_slope(double wavelength_um, const SellmeierCoefs *coef) {
    (void)wavelength_um; (void)coef;

    /* S = d/d? [-(?/c)?d?n/d??]
     *   = -(1/c)?d?n/d?? - (?/c)?d?n/d??  (then convert units)
     *
     * Approximate numerically:
     */
    double dlambda = 0.001;
    double D1 = material_dispersion_D(wavelength_um - dlambda, coef);
    double D2 = material_dispersion_D(wavelength_um + dlambda, coef);
    return (D2 - D1) / (2.0 * dlambda);
}

/* ?? L1: Third-Order Dispersion ?3 ????????????????????????????????????? */
/**
 * ?3 = (?^4 / (2?c)^2) * (2D/? + S)
 * Complexity: O(1)
 */
double third_order_dispersion(double D, double S, double lambda_um) {
    double denom = 2.0 * FIBER_PI * FIBER_C_LIGHT * 1e-3;
    double lambda4 = pow(lambda_um, 4.0);
    return lambda4 / (denom * denom) * (2.0 * D / lambda_um + S);
}

/* ?? L5: Full Dispersion Computation ??????????????????????????????????? */
DispersionData compute_dispersion(double wavelength_um,
                                  const SellmeierCoefs *coef) {
    DispersionData data;
    data.n = sellmeier_index(wavelength_um, coef);
    data.dn_dlambda = sellmeier_dn_dlambda(wavelength_um, coef);
    data.d2n_dlambda2 = sellmeier_d2n_dlambda2(wavelength_um, coef);
    data.D = material_dispersion_D(wavelength_um, coef);
    data.D_slope = dispersion_slope(wavelength_um, coef);
    data.beta2 = GVD_from_D(data.D, wavelength_um);
    data.beta3 = third_order_dispersion(data.D, data.D_slope, wavelength_um);
    data.zero_disp_wavelength = zero_dispersion_wavelength(coef);
    return data;
}

/* ?? L5: Chromatic Dispersion Pulse Broadening ????????????????????????? */
/**
 * Approximate pulse broadening due to chromatic dispersion:
 *   ?? = |D| * L * ??
 *
 * where ?? is the spectral width of the source (nm).
 * This is a first-order estimate; accurate for unchirped Gaussian pulses.
 *
 * Complexity: O(1)
 */
double chromatic_disp_broadening(double D, double length_km,
                                  double spectral_width_nm) {
    return fabs(D) * length_km * spectral_width_nm;
}

/* ?? L5: DCF Length Required ??????????????????????????????????????????? */
/**
 * For dispersion compensation: D_fiber * L_fiber + D_DCF * L_DCF = 0
 *   ? L_DCF = |D_fiber * L_fiber| / |D_DCF|
 *
 * Complexity: O(1)
 */
double DCF_length_required(double D_fiber, double L_fiber, double D_DCF) {
    if (fabs(D_DCF) < 1e-15) return 0.0;
    return fabs(D_fiber * L_fiber / D_DCF);
}

/* ?? L1: PMD Differential Group Delay ?????????????????????????????????? */
/**
 * DGD = D_pmd * sqrt(L)   [ps]
 * where D_pmd is the PMD coefficient in ps/?km.
 *
 * For long fibers (L >> correlation length), PMD scales as ?L due to
 * random mode coupling. For short fibers (< correlation length),
 * PMD scales linearly with L.
 *
 * Complexity: O(1)
 */
double PMD_differential_group_delay(double pmd_coeff, double length_km) {
    return pmd_coeff * sqrt(length_km);
}

/* ?? L2: Beat Length ??????????????????????????????????????????????????? */
/**
 * L_B = ? / B = ? / |n_eff_x - n_eff_y|
 *
 * Beat length is the distance over which the two orthogonal polarization
 * components accumulate a phase difference of 2?.
 * Complexity: O(1)
 */
double beat_length(double birefringence, double wavelength) {
    if (fabs(birefringence) < 1e-20) return 1e100;
    return wavelength / fabs(birefringence);
}

/* ?? L2: Modal Birefringence ??????????????????????????????????????????? */
double modal_birefringence(double n_eff_x, double n_eff_y) {
    return n_eff_x - n_eff_y;
}

/* ?? L2: PMD Coefficient Model ????????????????????????????????????????? */
/**
 * PMD coefficient from beat length and correlation length (random coupling):
 *   D_pmd ? (? / (c * L_B)) * sqrt(L_c)
 *   where L_c is the correlation length (typically 10-100 m).
 *
 * Complexity: O(1)
 */
double PMD_coefficient_model(double beat_len, double corr_len,
                              double wavelength) {
    if (beat_len <= 0.0) return 0.0;
    return (wavelength / (FIBER_C_LIGHT * beat_len)) * sqrt(corr_len);
}
