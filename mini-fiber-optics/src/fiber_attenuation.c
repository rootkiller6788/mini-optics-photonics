/**
 * @file fiber_attenuation.c
 * @brief Fiber loss mechanisms: Rayleigh scattering, IR absorption,
 *        OH^- peaks, bend loss, splice loss, return loss.
 *
 * Knowledge Points:
 *   L1: attenuation_coeff           - ? = -(10/L)*log10(P_out/P_in) [dB/km]
 *   L1: rayleigh_scattering_loss    - ?^{-4} dependence
 *   L2: infrared_absorption_loss    - Urbach tail
 *   L2: OH_absorption_peak          - Gaussian absorption lines
 *   L2: OH_absorption_spectrum      - Multi-peak OH model
 *   L4: Beer-Lambert law            - P(z) = P_0 * e^{-?z}
 *   L5: macrobend_loss_marcuse      - Marcuse bend loss formula
 *   L5: macrobend_loss_simple       - Simplified bend loss
 *   L2: microbend_loss              - Microbend loss model
 *   L2: splice_loss_MFD             - MFD mismatch splice loss
 *   L2: splice_loss_offset          - Lateral offset splice loss
 *   L2: splice_loss_angular         - Angular misalignment splice loss
 *   L2: return_loss_fresnel          - Fresnel reflection return loss
 *   L5: compute_attenuation         - Full attenuation spectrum
 *   L6: itu_g652_attenuation        - ITU-T G.652 standard fiber loss
 *   L2: fiber_figure_of_merit       - ?/? quality metric
 *   L5: power_after_length           - Beer-Lambert power evolution
 */

#include "fiber_attenuation.h"
#include <math.h>

/* ?? L1: Attenuation Coefficient from Power Measurements ??????????????? */
/**
 * ? [dB/km] = -(10/L[km]) * log10(P_out / P_in)
 *
 * The negative sign accounts for P_out < P_in (loss).
 * This is the standard telecommunications definition.
 *
 * Complexity: O(1)
 */
double attenuation_coeff(double P_in, double P_out, double L_km) {
    if (L_km <= 0.0 || P_in <= 0.0) return 0.0;
    if (P_out <= 0.0) return 1e9; /* total loss */
    return -10.0 / L_km * log10(P_out / P_in);
}

/* ?? L1: Rayleigh Scattering Loss ?????????????????????????????????????? */
/**
 * ?_R [dB/km] = A / ?^4
 *
 * Rayleigh scattering from density fluctuations frozen into the glass
 * during manufacturing. The A coefficient for pure silica is ~0.8 dB/km??m^4.
 *
 * At ? = 1.55 ?m: ?_R ? 0.8 / (1.55^4) ? 0.14 dB/km
 * At ? = 1.31 ?m: ?_R ? 0.8 / (1.31^4) ? 0.27 dB/km
 *
 * Rayleigh scattering sets the fundamental lower limit for fiber loss
 * in the near-IR.
 *
 * Reference: Lord Rayleigh, Phil. Mag. 47, 375 (1899)
 * Complexity: O(1)
 */
double rayleigh_scattering_loss(double A, double wavelength_um) {
    if (wavelength_um <= 0.0) return 1e9;
    return A / pow(wavelength_um, 4.0);
}

/* ?? L1: Infrared Absorption (Urbach Tail) ????????????????????????????? */
/**
 * ?_IR [dB/km] = C_IR * exp(-E_IR / (k_B * T)) ? C_IR * exp(-a / ?)
 *
 * Infrared absorption from Si-O bond vibrations becomes significant
 * beyond ~1.6 ?m. For silica: C_IR ? 7.81e11 dB/km, a ? 48.48 ?m.
 *
 * The empirical exponential form is approximately:
 *   ?_IR ? C * exp(-b / ?)
 *
 * Complexity: O(1)
 */
double infrared_absorption_loss(double C_ir, double wavelength_um) {
    if (wavelength_um <= 0.0) return 1e9;
    return C_ir * exp(-48.48 / wavelength_um);
}

/* ?? L1: OH^- Absorption Peak ?????????????????????????????????????????? */
/**
 * OH^- ions trapped in the glass cause narrow absorption peaks,
 * primarily at 1.39 ?m (first overtone), 1.24 ?m, and 0.95 ?m.
 * These are modeled as Gaussian lineshapes:
 *
 *   ?_OH = A * exp(-(? - ?_0)^2 / (2 * ?^2))
 *
 * Modern low-water-peak fibers (LWPF, ITU-T G.652.C/D) have OH^-
 * concentrations low enough to eliminate the 1.39 ?m peak.
 *
 * Complexity: O(1)
 */
double OH_absorption_peak(double amplitude, double center_um,
                           double width_um, double wavelength_um) {
    double diff = wavelength_um - center_um;
    return amplitude * exp(-diff * diff / (2.0 * width_um * width_um));
}

/* ?? L2: Multi-Peak OH Absorption Spectrum ????????????????????????????? */
double OH_absorption_spectrum(double wavelength_um) {
    /* Major OH peaks in silica fiber (dB/km for standard fiber) */
    double total = 0.0;
    total += OH_absorption_peak(1.0,  0.945, 0.03, wavelength_um);
    total += OH_absorption_peak(2.0,  1.130, 0.04, wavelength_um);
    total += OH_absorption_peak(3.5,  1.240, 0.03, wavelength_um);
    total += OH_absorption_peak(50.0, 1.385, 0.04, wavelength_um); /* water peak */
    return total;
}

/* ?? L5: Macrobend Loss - Marcuse Formula ?????????????????????????????? */
/**
 * Marcuse's formula for macrobend loss in a single-mode step-index fiber:
 *
 *   ?_bend = (?? * ?^2) / (2 * ?^{3/2} * V^2 * a * K_1^2(?a) * ?R)
 *          * exp(-2?^3 * R / (3 * ?^2))
 *
 * where R is the bend radius.
 *
 * Simplified for standard SMF: ?_bend ? exp(-c * R).
 *
 * Reference: D. Marcuse, JOSA 66, 216 (1976)
 * Complexity: O(1)
 */
double macrobend_loss_marcuse(double V, double core_radius,
                               double bend_radius, double wavelength,
                               double delta, double n_core) {
    (void)wavelength;
    (void)delta;
    if (bend_radius <= 0.0 || core_radius <= 0.0) return 1e9;

    double b = normalized_propagation_constant(V);
    double kappa = (V / core_radius) * sqrt(1.0 - b);
    double gamma_b = (V / core_radius) * sqrt(b);

    /* Simplified Marcuse: ?_bend ? A * R^{-1/2} * exp(-c*R) */
    double effective_delta = 0.0035; /* typical for SMF-28 */

    /* The exponential argument dominates */
    double c_factor = 2.0 * gamma_b * gamma_b * gamma_b * effective_delta
                      / (3.0 * n_core * n_core * core_radius);

    /* Approximate scaling */
    double A_factor = sqrt(FIBER_PI) * kappa * kappa
                      / (2.0 * pow(gamma_b, 1.5) * V * V * core_radius);

    /* Account for K_1(?a) dependence ? approximate */
    return A_factor / sqrt(bend_radius) * exp(-c_factor * bend_radius);
}

/* ?? L5: Simplified Macrobend Loss ???????????????????????????????????? */
double macrobend_loss_simple(double core_radius, double bend_radius,
                              double NA, double wavelength) {
    if (bend_radius <= 0.0 || NA <= 0.0) return 1e9;
    (void)core_radius; (void)wavelength;
    /* For standard SMF-28 at 1550 nm, the loss becomes significant (<0.1 dB)
     * for bend radii below ~30 mm. This simplified model captures the
     * exponential dependence. */
    double critical_radius = 0.025; /* ~25 mm for standard SMF */
    if (bend_radius > critical_radius) return 0.0;
    double factor = (critical_radius - bend_radius) / critical_radius;
    return 10.0 * factor * factor;
}

/* ?? L2: Microbend Loss ???????????????????????????????????????????????? */
double microbend_loss(double microbend_amplitude, double spatial_freq,
                       double core_radius, double NA) {
    (void)core_radius; (void)NA;
    /* Microbend loss scales as amplitude^2 * spatial_freq^2 */
    return microbend_amplitude * microbend_amplitude * spatial_freq * spatial_freq * 1e6;
}

/* ?? L2: Splice Loss from MFD Mismatch ????????????????????????????????? */
/**
 * Intrinsic splice loss from mode field diameter mismatch:
 *
 *   L_splice [dB] = -10 * log10( (2 * MFD1 * MFD2 / (MFD1^2 + MFD2^2))^2 )
 *
 * For identical fibers (MFD1 = MFD2), the intrinsic loss is 0 dB.
 *
 * Complexity: O(1)
 */
double splice_loss_MFD(double MFD1, double MFD2) {
    if (MFD1 <= 0.0 || MFD2 <= 0.0) return 0.0;
    double eta = 4.0 * MFD1 * MFD1 * MFD2 * MFD2
                 / ((MFD1 * MFD1 + MFD2 * MFD2) * (MFD1 * MFD1 + MFD2 * MFD2));
    if (eta <= 0.0) return 100.0;
    return -10.0 * log10(eta);
}

/* ?? L2: Splice Loss from Lateral Offset ??????????????????????????????? */
/**
 * L_offset [dB] ? 4.34 * (d / w_0)^2
 * where d is the lateral offset and w_0 is the spot radius.
 *
 * Complexity: O(1)
 */
double splice_loss_offset(double MFD, double offset) {
    double w_0 = MFD / 2.0;
    if (w_0 <= 0.0) return 0.0;
    return 4.34 * (offset / w_0) * (offset / w_0);
}

/* ?? L2: Splice Loss from Angular Misalignment ????????????????????????? */
/**
 * L_ang [dB] ? 4.34 * (n_core * angle / (2 * w_0 / ?))^2
 *           ? 4.34 * (? * n_core * w_0 * ? / ?)^2
 *
 * Complexity: O(1)
 */
double splice_loss_angular(double MFD, double angle_rad,
                            double wavelength, double n_core) {
    double w_0 = MFD / 2.0;
    double arg = FIBER_PI * n_core * w_0 * angle_rad / wavelength;
    return 4.34 * arg * arg;
}

/* ?? L2: Return Loss from Fresnel Reflection ??????????????????????????? */
/**
 * Return loss [dB] = -10 * log10(|r|^2)
 * where r = (n1 - n2)/(n1 + n2) for normal incidence.
 *
 * For glass-air interface: |r|^2 ? 0.035 ? RL ? 14.6 dB
 * For glass-glass with index-matching gel: RL can exceed 60 dB.
 *
 * Complexity: O(1)
 */
double return_loss_fresnel(double n1, double n2) {
    double r = (n1 - n2) / (n1 + n2);
    double R = r * r;
    if (R <= 0.0) return 100.0;
    return -10.0 * log10(R);
}

/* ?? L5: Full Attenuation Model ???????????????????????????????????????? */
AttenuationModel compute_attenuation(double wavelength_um,
                                      double A_rayleigh,
                                      double C_ir) {
    AttenuationModel model;
    model.rayleigh_coeff_A = A_rayleigh;
    model.rayleigh = rayleigh_scattering_loss(A_rayleigh, wavelength_um);
    model.infrared_abs = infrared_absorption_loss(C_ir, wavelength_um);
    model.oh_absorption = OH_absorption_spectrum(wavelength_um);
    model.bend_loss_macro = 0.0; /* set externally */
    model.bend_loss_micro = 0.0;
    model.total = model.rayleigh + model.infrared_abs + model.oh_absorption
                + model.bend_loss_macro + model.bend_loss_micro;
    return model;
}

/* ?? L6: ITU-T G.652 Standard Fiber Attenuation ???????????????????????? */
/**
 * Approximate attenuation curve for ITU-T G.652 standard single-mode fiber:
 * Uses Rayleigh coefficient A = 0.86 dB/km??m^4, IR coefficient C = 5e11.
 *
 * Typical values:
 *   ?=1310 nm: ~0.32-0.35 dB/km
 *   ?=1550 nm: ~0.19-0.22 dB/km (low-water-peak variant)
 *
 * Complexity: O(1)
 */
double itu_g652_attenuation(double wavelength_um) {
    AttenuationModel model = compute_attenuation(wavelength_um, 0.86, 5.0e11);
    return model.total;
}

/* ?? L2: Fiber Figure of Merit ????????????????????????????????????????? */
/**
 * FOM = ? / ?  ? ratio of nonlinear coefficient to loss.
 *
 * Higher FOM means stronger nonlinear effects for a given loss.
 * For standard SMF: FOM ? 1.1 W^{-1}km^{-1} / 0.046 km^{-1} ? 24 W^{-1}
 * For highly nonlinear fiber (HNLF): FOM >> 100 W^{-1}
 *
 * Complexity: O(1)
 */
double fiber_figure_of_merit(double gamma, double alpha) {
    if (alpha <= 0.0) return 1e300;
    return gamma / alpha;
}

/* ?? L5: Power Evolution (Beer-Lambert Law) ???????????????????????????? */
/**
 * P(z) = P_0 * exp(-? * z)
 *
 * ? is in natural units (1/m): ?_1/m = ?_dB/km * ln(10) / (10 * 1000)
 *                                      = ?_dB/km * 2.3026e-4
 *
 * Complexity: O(1)
 */
double power_after_length(double P_0, double alpha, double L) {
    return P_0 * exp(-alpha * L);
}
