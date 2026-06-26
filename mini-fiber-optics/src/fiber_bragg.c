/**
 * @file fiber_bragg.c
 * @brief Fiber Bragg gratings (FBG): uniform, chirped, apodized designs
 *        using coupled-mode theory and transfer matrix method.
 *
 * Knowledge Points:
 *   L1: bragg_wavelength              - ?_B = 2*n_eff*?
 *   L1: coupling_coefficient_AC       - AC coupling ?
 *   L1: coupling_coefficient_DC       - DC coupling ?
 *   L2: grating_detuning              - ? = 2?*n_eff*(1/? - 1/?_B)
 *   L2: effective_coupling            - ? = ? + ?_DC
 *   L2: FBG_uniform_reflectivity      - Analytical R(?)
 *   L2: FBG_peak_reflectivity         - R_max = tanh^2(?*L)
 *   L2: FBG_bandwidth_3dB             - ??_3dB
 *   L2: FBG_group_delay_uniform       - ?_g(?)
 *   L3: grating_transfer_matrix       - Single section T-matrix
 *   L3: FBG_transfer_matrix_spectrum  - Multi-section TMM
 *   L5: apodization_profile           - Gaussian, raised-cosine, Hamming
 *   L6: CFBG_dispersion_at_center     - Chirped grating dispersion
 *   L7: FBG_temperature_sensitivity   - Sensing: T ? ??_B
 *   L7: FBG_strain_sensitivity        - Sensing: ? ? ??_B
 *   L7: FBG_is_in_stopband            - WDM filter utility
 *
 * Reference: T. Erdogan, J. Lightwave Technol. 15, 1277 (1997)
 *            R. Kashyap, "Fiber Bragg Gratings", 2nd ed. (2010)
 */

#include "fiber_bragg.h"
#include <math.h>
#include <stdio.h>
#include <complex.h>

/* ?? L1: Bragg Wavelength ?????????????????????????????????????????? */
/**
 * Theorem: ?_B = 2 * n_eff * ?
 *
 * This is the phase-matching condition for contra-directional coupling:
 *   ?_forward - ?_backward = 2?/?
 *
 * At ? = ?_B, the forward and backward propagating modes are resonantly
 * coupled, leading to maximum reflectivity.
 *
 * Complexity: O(1)
 */
double bragg_wavelength(double n_eff, double period) {
    return 2.0 * n_eff * period;
}

/* ?? L1: AC Coupling Coefficient ??????????????????????????????????? */
/**
 * For a sinusoidal index modulation: ?n(z) = ?n * cos(2?z/? + ?)
 *
 *   ?_AC = (? * ?n * ?) / ?_B
 *
 * where ? is the fraction of mode power in the core (~1 for strong guidance,
 * ~0.8 for SMF-28).
 *
 * Complexity: O(1)
 */
double coupling_coefficient_AC(double delta_n, double eta, double lambda_B) {
    /* ? accounts for the overlap integral between the mode and the grating */
    return FIBER_PI * delta_n * eta / lambda_B;
}

/* ?? L1: DC Coupling Coefficient ??????????????????????????????????? */
/**
 * The DC (average) index change shifts the effective index:
 *
 *   ?_DC = (2? / ?_B) * ?n_dc
 *
 * where ?n_dc is the average index increase over one grating period.
 * For a purely sinusoidal grating, ?n_dc = 0 (no net DC shift).
 *
 * Complexity: O(1)
 */
double coupling_coefficient_DC(double delta_n, double eta, double lambda_B) {
    /* The DC component for a symmetric sinusoidal grating is half the AC amplitude */
    return 2.0 * FIBER_PI * delta_n * eta / lambda_B;
}

/* ?? L2: Grating Detuning ?????????????????????????????????????????? */
/**
 * ? = 2? * n_eff * (1/? - 1/?_B)
 *
 * ? = 0 at the Bragg wavelength. Detuning determines the phase mismatch
 * and hence the shape of the reflection spectrum.
 *
 * Complexity: O(1)
 */
double grating_detuning(double n_eff, double wavelength, double lambda_B) {
    return 2.0 * FIBER_PI * n_eff * (1.0 / wavelength - 1.0 / lambda_B);
}

/* ?? L2: Effective Coupling ???????????????????????????????????????? */
double effective_coupling(double detuning, double kappa_DC) {
    return detuning + kappa_DC;
}

/* ?? L2: Uniform FBG Reflectivity ?????????????????????????????????? */
/**
 * Analytical solution for a uniform (unapodized) FBG:
 *
 *   ? = -?*sinh(?*L) / (?*sinh(?*L) + i*?*cosh(?*L))
 *   R = |?|^2
 *
 * where ? = sqrt(?^2 - ?^2) for ? > ?, or
 *       ? = i * sqrt(?^2 - ?^2) for ? > ? (band edge)
 *
 * At the Bragg wavelength (? = 0): R_max = tanh^2(?*L)
 *
 * Reference: T. Erdogan, Eq. (32)-(33)
 * Complexity: O(1)
 */
double FBG_uniform_reflectivity(double kappa_AC, double kappa_DC,
                                 double L) {
    (void)kappa_DC; /* at ? = ?_B, ? = ?_DC */
    double kL = kappa_AC * L;
    double tanh_kL = tanh(kL);
    return tanh_kL * tanh_kL;
}

/* ?? L2: FBG Peak Reflectivity ????????????????????????????????????? */
/**
 * R_max = tanh^2(?_AC * L)
 *
 * At the Bragg wavelength, the peak reflectivity depends only on the
 * coupling coefficient-length product:
 *   ?L = 1  ? R_max ? 0.58 (58%)
 *   ?L = 2  ? R_max ? 0.93 (93%)
 *   ?L = 3  ? R_max ? 0.99 (99%)
 *
 * Complexity: O(1)
 */
double FBG_peak_reflectivity(double kappa_AC, double L) {
    double kL = kappa_AC * L;
    double tanh_kL = tanh(kL);
    return tanh_kL * tanh_kL;
}

/* ?? L2: FBG 3-dB Bandwidth ???????????????????????????????????????? */
/**
 * For a uniform grating (weak to moderate coupling):
 *
 *   ??_3dB ? ?_B^2 * ?_AC / (? * n_eff)   (weak: ?L << 1)
 *   ??_3dB ? ?_B^2 / (n_eff * L)          (strong: ?L >> 1, approximate)
 *
 * More accurate formula:
 *   ??_3dB ? (?_B^2 / (?*n_eff)) * sqrt(?^2 + (?/L)^2)
 *
 * Reference: Erdogan, Eq. (44)
 * Complexity: O(1)
 */
double FBG_bandwidth_3dB(double kappa_AC, double L, double n_eff,
                          double lambda_B) {
    double factor = sqrt(kappa_AC * kappa_AC + (FIBER_PI / L) * (FIBER_PI / L));
    return lambda_B * lambda_B * factor / (FIBER_PI * n_eff);
}

/* ?? L5: Apodization Profile ??????????????????????????????????????? */
/**
 * Apodization suppresses side lobes in the FBG reflection spectrum by
 * gradually tapering the index modulation amplitude:
 *
 *   Type 0 (uniform):   g(z) = 1
 *   Type 1 (Gaussian):  g(z) = exp(-4*ln(2)*(z/L - 0.5)^2 / (FWHM^2))
 *   Type 2 (raised-cos): g(z) = 0.5 * (1 + cos(2?*(z/L - 0.5)))
 *   Type 3 (Hamming):    g(z) = 0.54 + 0.46*cos(2?*(z/L - 0.5))
 *
 * where z ? [0, L] and g(z) ? [0, 1].
 *
 * Complexity: O(1)
 */
double apodization_profile(int apod_type, double z, double L) {
    double z_norm = z / L - 0.5; /* center at z = L/2 */
    switch (apod_type) {
        case 0: /* uniform */
            return 1.0;
        case 1: /* Gaussian */
            return exp(-4.0 * log(2.0) * z_norm * z_norm / (0.5 * 0.5));
        case 2: /* raised cosine */
            return 0.5 * (1.0 + cos(2.0 * FIBER_PI * z_norm));
        case 3: /* Hamming */
            return 0.54 + 0.46 * cos(2.0 * FIBER_PI * z_norm);
        default:
            return 1.0;
    }
}

/* ?? L3: Single Transfer Matrix ???????????????????????????????????? */
/**
 * The transfer matrix for a uniform grating section of length dz:
 *
 *   [A_f(z+dz)] = [T11  T12] [A_f(z)]
 *   [A_b(z+dz)]   [T21  T22] [A_b(z)]
 *
 * where:
 *   T11 = cosh(?*dz) + i*?/? * sinh(?*dz)
 *   T12 = i*?/? * sinh(?*dz)
 *   T21 = -i*?/? * sinh(?*dz)
 *   T22 = cosh(?*dz) - i*?/? * sinh(?*dz)
 *
 * ? = sqrt(?^2 - ?^2)
 *
 * Complexity: O(1)
 */
void grating_transfer_matrix(double kappa_AC, double sigma,
                              double dz, double complex *T11,
                              double complex *T12, double complex *T21,
                              double complex *T22) {
    double gamma_sq = kappa_AC * kappa_AC - sigma * sigma;
    double complex gamma_I;
    double gamma_real;

    if (gamma_sq >= 0.0) {
        gamma_real = sqrt(gamma_sq);
        gamma_I = gamma_real;
    } else {
        gamma_real = sqrt(-gamma_sq);
        gamma_I = gamma_real * I;
    }

    double complex sinh_gamma_dz = csinh(gamma_I * dz);
    double complex cosh_gamma_dz = ccosh(gamma_I * dz);

    double complex ratio = (gamma_I != 0.0)
        ? sinh_gamma_dz / gamma_I
        : dz;

    *T11 = cosh_gamma_dz + I * sigma * ratio;
    *T12 = I * kappa_AC * ratio;
    *T21 = -I * kappa_AC * ratio;
    *T22 = cosh_gamma_dz - I * sigma * ratio;
}

/* ?? L3: FBG Transfer Matrix Spectrum ?????????????????????????????? */
/**
 * Divides the grating into M sections (typically M = 50-200), computes
 * the transfer matrix for each section (with apodization), multiplies
 * all matrices, and extracts the reflection coefficient:
 *
 *   ?(?) = -T21(?) / T22(?)
 *   R(?) = |?(?)|^2
 *
 * Complexity: O(M * N_points) where M = number of sections
 */
void FBG_transfer_matrix_spectrum(const FBGParams *params,
                                   double lambda_start, double lambda_end,
                                   int N_points,
                                   FBGResponse *responses) {
    int M = params->N_periods; /* one section per period if M small, or sub-sample */
    if (M > 200) M = 200; /* limit sections for speed */
    if (M < 10) M = 10;

    double dz = params->length / M;
    double lambda_B = bragg_wavelength(params->n_eff, params->period);
    double dlambda = (N_points > 1) ? (lambda_end - lambda_start) / (N_points - 1) : 0.0;

    for (int ip = 0; ip < N_points; ip++) {
        double lambda = lambda_start + ip * dlambda;
        FBGResponse *resp = &responses[ip];
        resp->wavelength = lambda;

        /* Total transfer matrix (identity) */
        double complex T11 = 1.0, T12 = 0.0;
        double complex T21 = 0.0, T22 = 1.0;

        for (int m = 0; m < M; m++) {
            double z = (m + 0.5) * dz;
            double apod = apodization_profile(params->apodization_type, z,
                                               params->length);
            double kappa = params->delta_n * FIBER_PI * apod
                           / lambda_B; /* ? ? 1 simplified */

            /* Chirp: local period ?(z) = ?_0 + chirp_rate * (z - L/2) */
            double local_period = params->period;
            if (params->chirp != 0.0) {
                local_period += params->chirp * (z - params->length / 2.0);
            }
            double lambda_B_local = 2.0 * params->n_eff * local_period;

            double delta = grating_detuning(params->n_eff, lambda, lambda_B_local);

            double complex Tm11, Tm12, Tm21, Tm22;
            grating_transfer_matrix(kappa, delta, dz,
                                     &Tm11, &Tm12, &Tm21, &Tm22);

            /* Multiply: T = T * T_m */
            double complex n11 = T11 * Tm11 + T12 * Tm21;
            double complex n12 = T11 * Tm12 + T12 * Tm22;
            double complex n21 = T21 * Tm11 + T22 * Tm21;
            double complex n22 = T21 * Tm12 + T22 * Tm22;
            T11 = n11; T12 = n12; T21 = n21; T22 = n22;
        }

        /* Reflection coefficient: ? = -T21 / T22 */
        double complex rho;
        if (cabs(T22) > 1e-30) {
            rho = -T21 / T22;
        } else {
            rho = 1.0; /* total reflection limit */
        }

        resp->reflectivity = cabs(rho) * cabs(rho);
        resp->transmission = 1.0 - resp->reflectivity;
        resp->phase_reflection = carg(rho);

        /* Detuning */
        resp->detuning = lambda - lambda_B;

        /* Estimate bandwidth (populate in first entry only) */
        if (ip == 0) {
            resp->bandwidth_3dB = FBG_bandwidth_3dB(
                params->delta_n * FIBER_PI / lambda_B,
                params->length, params->n_eff, lambda_B);
        } else {
            resp->bandwidth_3dB = responses[0].bandwidth_3dB;
        }

        /* Group delay: ? = d?/d? = -(?^2/(2?c)) * d?/d? (numerical later) */
        resp->group_delay = 0.0;
        resp->dispersion_ps_nm = 0.0;
    }

    /* Compute group delay and dispersion via finite differences */
    for (int ip = 1; ip < N_points - 1; ip++) {
        double dphi = responses[ip+1].phase_reflection
                     - responses[ip-1].phase_reflection;
        double dlambda_val = 2.0 * dlambda;
        double lambda = responses[ip].wavelength;

        /* d?/d? = -(?^2 / (2?c)) * d?/d? */
        responses[ip].group_delay = -(lambda * lambda
            / (2.0 * FIBER_PI * FIBER_C_LIGHT)) * (dphi / dlambda_val);

        /* Dispersion [ps/nm] = d?/d? ? ??/?? */
        double dtau = responses[ip+1].group_delay
                     - responses[ip-1].group_delay;
        responses[ip].dispersion_ps_nm = dtau / dlambda_val;
    }
    if (N_points > 0) {
        responses[0].group_delay = responses[1].group_delay;
        responses[0].dispersion_ps_nm = responses[1].dispersion_ps_nm;
        if (N_points > 1) {
            responses[N_points-1].group_delay = responses[N_points-2].group_delay;
            responses[N_points-1].dispersion_ps_nm = responses[N_points-2].dispersion_ps_nm;
        }
    }
}

/* ?? L6: Chirped FBG Dispersion ??????????????????????????????????? */
/**
 * For a linearly chirped FBG, the dispersion at the center wavelength is:
 *
 *   D_CFBG ? (2 * n_eff) / (c * chirp_rate)
 *
 * where chirp_rate = d?/dz (dimensionless, in m/m).
 *
 * This makes CFBGs excellent dispersion compensators: a 10-cm grating
 * can compensate for hundreds of km of standard fiber dispersion.
 *
 * Complexity: O(1)
 */
double CFBG_dispersion_at_center(double n_eff, double chirp_rate,
                                  double c_light) {
    if (fabs(chirp_rate) < 1e-30) return 0.0;
    return 2.0 * n_eff / (c_light * fabs(chirp_rate));
}

/* ?? L7: FBG Temperature Sensitivity ??????????????????????????????? */
/**
 * ??_B / ?_B = (? + ?) * ?T
 *
 * where ? ? 0.55e-6 /K is the thermal expansion coefficient of silica,
 * and ? ? 6.7e-6 /K is the thermo-optic coefficient (dn/dT).
 *
 * At 1550 nm: sensitivity ? 11.2 pm/K (typical FBG strain sensor).
 *
 * Complexity: O(1)
 */
double FBG_temperature_sensitivity(double lambda_B,
                                    double thermo_optic_coeff,
                                    double thermal_expansion) {
    return lambda_B * (thermo_optic_coeff + thermal_expansion);
}

/* ?? L7: FBG Strain Sensitivity ???????????????????????????????????? */
/**
 * ??_B / ?_B = (1 - p_e) * ?
 *
 * where p_e ? 0.22 is the effective photoelastic coefficient for silica:
 *   p_e = n_eff^2/2 * [p_12 - ?*(p_11 + p_12)]
 *
 * At 1550 nm: sensitivity ? 1.21 pm/?? (microstrain).
 *
 * Complexity: O(1)
 */
double FBG_strain_sensitivity(double lambda_B, double photoelastic_coeff) {
    return lambda_B * (1.0 - photoelastic_coeff);
}

/* ?? L7: FBG WDM Stopband Test ???????????????????????????????????? */
int FBG_is_in_stopband(double wavelength, double lambda_B,
                        double bandwidth) {
    double half_bw = bandwidth / 2.0;
    return (fabs(wavelength - lambda_B) < half_bw) ? 1 : 0;
}

/* ?? L2: Group Delay of Uniform FBG ???????????????????????????????? */
/**
 * For a uniform grating at the Bragg wavelength:
 *
 *   ?_g ? (n_eff * L / c) * (tanh(?L) / ?L)
 *
 * The group delay peaks at the band edges and is minimum at the center.
 * For strong gratings, the delay can be substantial (> 100 ps).
 *
 * Complexity: O(1)
 */
double FBG_group_delay_uniform(double kappa_AC, double L,
                                double n_eff, double c_light) {
    double kL = kappa_AC * L;
    if (kL < 1e-10) return n_eff * L / c_light;
    return (n_eff * L / c_light) * tanh(kL) / kL;
}
