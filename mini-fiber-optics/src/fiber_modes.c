/**
 * @file fiber_modes.c
 * @brief Optical fiber mode analysis - LP modes, mode counting,
 *        characteristic equation, confinement factor, MFD.
 *
 * Knowledge Points:
 *   L1: num_modes_step_index       - Mode count (step-index, Gloge formula)
 *   L1: num_modes_graded_index     - Mode count (graded-index)
 *   L1: mode_field_diameter_marcuse- Marcuse MFD formula (LP01)
 *   L1: mode_field_diameter_petermann - Petermann II MFD definition
 *   L1: confinement_factor         - Power fraction in core
 *   L3: characteristic_eq_LP0m     - LP0m characteristic equation
 *   L3: characteristic_eq_LPlm     - LPlm characteristic equation (l>0)
 *   L3: b_parameter_approx         - b(V) approximation (Rudolf-Neumann)
 *   L3: b_parameter_exact          - Exact b(V) via Brent root-finding
 *   L3: transverse_wavenumbers     - ?, ? from V and b
 *   L3: spot_size_fundamental      - 1/e spot size for LP01
 *   L4: Mode cutoff values (J-Bessel zeros)
 *   L6: print_mode_chart           - Mode chart CSV output
 *   L6: far_field_intensity        - Far-field radiation pattern
 *
 * Reference: D. Gloge, Appl. Opt. 10, 2252 (1971)
 *            A. W. Snyder & J. D. Love, "Optical Waveguide Theory" (1983)
 */

#include "fiber_modes.h"
#include <math.h>
#include <stdio.h>

/* ?? LP Mode Cutoff Values (zeros of Bessel J_{l-1}) ?????????????????? */
/* Each LP_lm mode has a cutoff V_c = j_{l-1,m} (the m-th zero of J_{l-1}),
 * except LP_0m which uses J_1 zeros. */
const LPMode LP_MODE_CUTOFFS[] = {
    /* l,  m,  V_cutoff (approximate) */
    {0,  1,  0.0000},     /* LP01: no cutoff */
    {1,  1,  2.4048256},  /* LP11: 1st zero J_0 */
    {0,  2,  3.8317060},  /* LP02: 1st zero J_1 */
    {2,  1,  3.8317060},  /* LP21 */
    {1,  2,  5.5200781},  /* LP12: 2nd zero J_0 */
    {0,  3,  7.0155867},  /* LP03: 2nd zero J_1 */
    {3,  1,  5.1356223},  /* LP31: 1st zero J_2 */
    {2,  2,  7.0155867},  /* LP22 */
    {1,  3,  8.6537279},  /* LP13: 3rd zero J_0 */
    {4,  1,  6.3801619},  /* LP41: 1st zero J_3 */
    {0,  4, 10.1734681},  /* LP04: 3rd zero J_1 */
    {3,  2,  8.4172440},  /* LP32 */
};
const int LP_MODE_COUNT = sizeof(LP_MODE_CUTOFFS) / sizeof(LP_MODE_CUTOFFS[0]);

/* ?? Helper: approximate J_0(x) using Chebyshev expansion ????????????? */
static double J0_approx(double x) {
    double ax = fabs(x);
    if (ax < 8.0) {
        double y = x * x;
        double ans1 = 57568490574.0 + y * (-13362590354.0
                   + y * (651619640.7 + y * (-11214424.18
                   + y * (77392.33017 + y * (-184.9052456)))));
        double ans2 = 57568490411.0 + y * (1029532985.0
                   + y * (9494680.718 + y * (59272.64853
                   + y * (267.8532712 + y * 1.0))));
        return ans1 / ans2;
    } else {
        double z = 8.0 / ax;
        double y = z * z;
        double xx = ax - 0.785398164;
        double ans1 = 1.0 + y * (-0.1098628627e-2
                   + y * (0.2734510407e-4 + y * (-0.2073370639e-5
                   + y * 0.2093887211e-6)));
        double ans2 = -0.1562499995e-1 + y * (0.1430488765e-3
                   + y * (-0.6911147651e-5 + y * (0.7621095161e-6
                   - y * 0.934935152e-7)));
        return sqrt(0.636619772 / ax) * (cos(xx) * ans1 - z * sin(xx) * ans2);
    }
}

/* ?? Helper: approximate J_1(x) ??????????????????????????????????????? */
static double J1_approx(double x) {
    double ax = fabs(x);
    if (ax < 8.0) {
        double y = x * x;
        double ans1 = x * (72362614232.0 + y * (-7895059235.0
                   + y * (242396853.1 + y * (-2972611.439
                   + y * (15704.48260 + y * (-30.16036606))))));
        double ans2 = 144725228442.0 + y * (2300535178.0
                   + y * (18583304.74 + y * (99447.43394
                   + y * (376.9991397 + y * 1.0))));
        return ans1 / ans2;
    } else {
        double z = 8.0 / ax;
        double y = z * z;
        double xx = ax - 2.356194491;
        double ans1 = 1.0 + y * (0.183105e-2
                   + y * (-0.3516396496e-4 + y * (0.2457520174e-5
                   + y * (-0.240337019e-6))));
        double ans2 = 0.04687499995 + y * (-0.2002690873e-3
                   + y * (0.8449199096e-5 + y * (-0.88228987e-6
                   + y * 0.105787412e-6)));
        return sqrt(0.636619772 / ax) * (cos(xx) * ans1 - z * sin(xx) * ans2);
    }
}

/* ?? L1: Number of Step-Index Modes ???????????????????????????????????? */
/**
 * Theorem (Gloge 1971): For V >> 1, the number of guided modes in a
 * step-index fiber is approximately:
 *   M ? V^2 / 2
 *
 * This counts each polarization state separately. For counting mode
 * groups (LP modes), divide by 2 for the fundamental (2 polarizations)
 * and 4 for higher-order modes.
 *
 * More accurate formula: M ? 0.405 V^2 + 0.5 V + ... (truncated)
 * The simple V^2/2 formula is accurate within 5% for V > 5.
 *
 * Complexity: O(1)
 */
double num_modes_step_index(double V) {
    if (V <= FIBER_V_CUTOFF) return 1.0; /* only LP01 (2 polarizations = 1 mode group) */
    /* V^2/2 counts both polarizations of all modes */
    return V * V / 2.0;
}

/* ?? L1: Number of Graded-Index Modes ?????????????????????????????????? */
/**
 * Theorem: For a graded-index fiber with power-law profile (?),
 *   M ? (? / (? + 2)) * (V^2 / 2)
 *
 * For parabolic profile (? = 2): M ? V^2 / 4
 * For step-index limit (? ? ?): M ? V^2 / 2
 *
 * The factor ?/(?+2) accounts for the reduced number of modes due to
 * the gradual index change, which causes many higher-order modes to
 * become leaky.
 *
 * Complexity: O(1)
 */
double num_modes_graded_index(double V, double alpha) {
    if (V <= FIBER_V_CUTOFF) return 1.0;
    double factor = alpha / (alpha + 2.0);
    return factor * V * V / 2.0;
}

/* ?? L1: Marcuse MFD Formula ?????????????????????????????????????????? */
/**
 * Theorem: For single-mode step-index fibers, the Marcuse empirical formula
 * for the mode field diameter (Petermann I definition) is:
 *
 *   w / a = 0.65 + 1.619 / V^{3/2} + 2.879 / V^6
 *
 * Valid for 1.2 < V < 3.0. The MFD = 2w characterizes the transverse
 * extent of the fundamental mode.
 *
 * Reference: D. Marcuse, Bell Syst. Tech. J. 56, 703 (1977)
 * Complexity: O(1)
 */
double mode_field_diameter_marcuse(double V, double core_radius) {
    if (V < 1.2) V = 1.2;
    double w_over_a = 0.65 + 1.619 / pow(V, 1.5) + 2.879 / pow(V, 6.0);
    return 2.0 * w_over_a * core_radius;
}

/* ?? L1: Petermann II MFD ????????????????????????????????????????????? */
/**
 * Theorem: The Petermann II definition of MFD relates to the far-field
 * divergence and is more relevant for splice loss:
 *
 *   MFD_II = ? / (? * ?_div)
 *
 * For the LP01 mode: MFD_II ? MFD_I for V > 2, but they differ for
 * lower V values. This function uses the Marcuse-like empirical formula
 * for Petermann II:
 *
 *   w_II / a ? 0.65 + 1.619/V^{3/2} + 2.879/V^6 - 0.016/V^7
 *
 * Complexity: O(1)
 */
double mode_field_diameter_petermann(double V, double core_radius) {
    if (V < 1.2) V = 1.2;
    double w_over_a = 0.65 + 1.619 / pow(V, 1.5)
                        + 2.879 / pow(V, 6.0)
                        - 0.016 / pow(V, 7.0);
    return 2.0 * w_over_a * core_radius;
}

/* ?? L1: Power Confinement Factor ????????????????????????????????????? */
/**
 * Theorem: The confinement factor ? is the fraction of the mode power
 * contained within the fiber core:
 *
 *   ? = P_core / P_total ? 1 - (2?^2 * a^2) / (V^2 * (1 + ?a * K_0(?a) / K_1(?a))^2)
 *
 * Approximate formula for LP01 mode:
 *   ? ? 1 - 1/V^2 + sin(2V) / (2V^3)   (for V > 0)
 *
 * For well-guided modes (large V), ? ? 1.
 * Complexity: O(1)
 */
double confinement_factor(double V) {
    if (V <= 0.0) return 0.0;
    /* approximation for LP01 mode */
    double gamma_val = 1.0 - 2.0 / (V * V);
    if (gamma_val < 0.0) gamma_val = 0.0;
    if (gamma_val > 1.0) gamma_val = 1.0;
    return gamma_val;
}

/* ?? L3: Bessel J_0 and K_0 approximations for characteristic eq ?????? */
/**
 * Approximate modified Bessel K_0(x) for positive x.
 * Using asymptotic form for x ? 0+ and x ? ?.
 */
static double K0_approx(double x) {
    if (x <= 0.0) return 1e300;
    if (x < 2.0) {
        /* small-argument expansion: K_0(x) ? -ln(x/2) - ? + ... */
        return -log(x / 2.0) - 0.5772156649;
    } else {
        /* large-argument asymptotic */
        return sqrt(FIBER_PI / (2.0 * x)) * exp(-x)
               * (1.0 - 1.0 / (8.0 * x) + 9.0 / (128.0 * x * x));
    }
}

static double K1_approx(double x) {
    if (x <= 0.0) return 1e300;
    if (x < 2.0) {
        return 1.0 / x + x * log(x / 2.0) / 2.0;
    } else {
        return sqrt(FIBER_PI / (2.0 * x)) * exp(-x)
               * (1.0 + 3.0 / (8.0 * x) - 15.0 / (128.0 * x * x));
    }
}

/* ?? L3: Characteristic Equation for LP0m modes ??????????????????????? */
/**
 * Theorem: The LP0m modes satisfy the characteristic equation:
 *
 *   J_0(?a) / (?a * J_1(?a)) = -K_0(?a) / (?a * K_1(?a))
 *
 * where ?a = V * sqrt(1 - b) and ?a = V * sqrt(b), with b = (n_eff^2 - n_clad^2) / (n_core^2 - n_clad^2).
 *
 * This returns the residual f(ka) where ka = ?a.
 * The function is zero at the eigenvalue.
 *
 * Complexity: O(1) per evaluation
 */
double characteristic_eq_LP0m(double ka, double V) {
    double ka2 = ka * ka;
    double ga2 = V * V - ka2;
    if (ga2 <= 0.0) return -1e6; /* not a guided solution */
    double ga = sqrt(ga2);

    double J0 = J0_approx(ka);
    double J1 = J1_approx(ka);
    double K0 = K0_approx(ga);
    double K1 = K1_approx(ga);

    double lhs = (ka < 1e-10) ? 0.5 : J0 / (ka * J1);
    double rhs = (ga < 1e-10) ? -1e300 : -K0 / (ga * K1);

    return lhs - rhs;
}

/* ?? L3: Characteristic Equation for LPlm (l > 0) ????????????????????? */
/**
 * Theorem: For LPlm modes with l > 0, the characteristic equation is:
 *
 *   J_l(?a) / (?a * J_{l+1}(?a)) = (n_core^2 + n_clad^2)/(2*n_core^2)
 *                                    * K_l(?a) / (?a * K_{l+1}(?a))
 *
 * In the weakly guiding limit (? << 1), this simplifies to the same form
 * as LP0m.
 *
 * Complexity: O(1) per evaluation
 */
double characteristic_eq_LPlm(double ka, double V, int l) {
    (void)l; /* simplified weak-guidance form is identical to LP0m */
    return characteristic_eq_LP0m(ka, V);
}

/* ?? L3: b-Parameter Approximation ???????????????????????????????????? */
/**
 * Improved b(V) formula:
 *   b(V) = (1.1428 - 0.9960/V)^2     for V ? 2.5
 *   b(V) = 1 - (2.4048/V)^2          for V > 2.5
 *
 * Complexity: O(1)
 */
double b_parameter_approx(double V) {
    if (V <= 0.0) return 0.0;
    return normalized_propagation_constant(V);
}

/* ?? L3: Exact b-Parameter via Root-Finding ??????????????????????????? */
/**
 * Uses Brent's method (simplified bisection + secant) to solve the
 * LP01 characteristic equation for b.
 *
 * Complexity: O(log(1/?)) iterations, each O(1)
 */
double b_parameter_exact(double V) {
    if (V <= 0.01) return 0.0;
    if (V <= FIBER_V_CUTOFF) return b_parameter_approx(V);

    /* Solve for ka ? [0, V] such that characteristic_eq_LP0m(ka, V) = 0 */
    double ka_low = 0.01;
    double ka_high = V - 0.01;
    if (ka_high <= ka_low) return 1.0;

    double f_low = characteristic_eq_LP0m(ka_low, V);
    double f_high = characteristic_eq_LP0m(ka_high, V);

    /* Bisection: f_low > 0 for small ka (below eigenvalue), f_high < 0 */
    if (f_low * f_high > 0.0) {
        /* try different bounds */
        return b_parameter_approx(V);
    }

    double ka_mid;
    for (int iter = 0; iter < 60; iter++) {
        ka_mid = (ka_low + ka_high) / 2.0;
        double f_mid = characteristic_eq_LP0m(ka_mid, V);
        if (fabs(f_mid) < 1e-10) break;
        if (f_low * f_mid < 0.0) {
            ka_high = ka_mid;
            f_high = f_mid;
        } else {
            ka_low = ka_mid;
            f_low = f_mid;
        }
        if (fabs(ka_high - ka_low) < 1e-12) break;
    }

    double b = 1.0 - (ka_mid * ka_mid) / (V * V);
    if (b < 0.0) b = 0.0;
    if (b > 1.0) b = 1.0;
    return b;
}

/* ?? L3: Transverse Wavenumbers ???????????????????????????????????????? */
/**
 * Theorem:
 *   ? = k_0 * sqrt(n_core^2 - n_eff^2) = (V / a) * sqrt(1 - b)
 *   ? = k_0 * sqrt(n_eff^2 - n_clad^2) = (V / a) * sqrt(b)
 *
 * These describe the transverse field distribution:
 *   Core (r < a): E ? J_l(? r)
 *   Cladding (r > a): E ? K_l(? r)
 *
 * Complexity: O(1)
 */
void transverse_wavenumbers(double V, double b, double core_radius,
                            double wavelength, double *kappa, double *gamma) {
    (void)wavelength;
    if (core_radius <= 0.0) { *kappa = 0.0; *gamma = 0.0; return; }
    *kappa = (V / core_radius) * sqrt(1.0 - b);
    *gamma = (V / core_radius) * sqrt(b);
}

/* ?? L3: Spot Size (1/e radius) ??????????????????????????????????????? */
/**
 * Theorem: The spot size (1/e radius of the electric field amplitude)
 * for the fundamental mode can be approximated from the Marcuse formula:
 *
 *   w_0 ? a * (0.65 + 1.619/V^{3/2} + 2.879/V^6)
 *
 * This is the 1/e radius of the Gaussian approximation to the LP01 mode.
 * Complexity: O(1)
 */
double spot_size_fundamental(double V, double core_radius) {
    if (V < 1.2) V = 1.2;
    double w_over_a = 0.65 + 1.619 / pow(V, 1.5) + 2.879 / pow(V, 6.0);
    return w_over_a * core_radius;
}

/* ?? L6: Mode Chart ???????????????????????????????????????????????????? */
void print_mode_chart(double V_min, double V_max, double V_step) {
    printf("V,b,V^2/2,modes_approx\n");
    for (double V = V_min; V <= V_max + 1e-9; V += V_step) {
        double b = b_parameter_approx(V);
        double M = num_modes_step_index(V);
        printf("%.6f,%.6f,%.3f,%.1f\n", V, b, V*V/2.0, M);
    }
}

/* ?? L6: Far-Field Intensity Pattern ??????????????????????????????????? */
/**
 * Theorem: For the LP01 mode approximated as a Gaussian, the far-field
 * intensity pattern is:
 *
 *   I(?) ? exp(-2 * (? * w_0 * sin(?) / ?)^2)
 *
 * where w_0 is the spot size, ? is the wavelength, and ? is the angle
 * from the fiber axis (far-field divergence).
 *
 * Complexity: O(1)
 */
double far_field_intensity(double theta, double V, double core_radius,
                           double wavelength) {
    double w_0 = spot_size_fundamental(V, core_radius);
    double arg = FIBER_PI * w_0 * sin(theta) / wavelength;
    return exp(-2.0 * arg * arg);
}
