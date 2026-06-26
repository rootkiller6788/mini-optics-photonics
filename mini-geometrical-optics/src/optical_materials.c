/**
 * optical_materials.c -- Optical Material Models and Dispersion
 * L2: Core Concepts -- Refractive index and dispersion
 * L8: Advanced Topics -- Material characterization
 * Ref: Schott Optical Glass Catalog | Sellmeier (1871)
 *      Cauchy (1836) | Tropf et al. "Optical Materials" (1995)
 *
 * Knowledge points:
 *   go_sellmeier_index         -- Sellmeier dispersion
 *   go_cauchy_index            -- Cauchy dispersion
 *   go_abbe_number             -- Abbe number
 *   go_partial_dispersion      -- Relative partial dispersion
 *   go_refractive_index_air    -- Index of air (T,P)
 *   go_glass_map_classification -- Glass map crown/flint
 *   go_thermal_dn_dt           -- Thermo-optic coefficient
 *   go_stress_birefringence    -- Stress-optic effect
 *   go_glass_bk7_index         -- BK7 reference data
 *   go_glass_f2_index          -- F2 flint reference
 *   go_glass_sf11_index        -- SF11 dense flint
 *   go_glass_fused_silica_index-- Fused silica
 *   go_glass_caf2_index        -- CaF2 UV material
 *   go_glass_sapphire_index    -- Sapphire IR material
 */

#include <math.h>
#include "geometrical_optics.h"

/**
 * Sellmeier dispersion: n^2 = 1 + sum(B_i*lambda^2/(lambda^2-C_i))
 * Standard model for optical glasses. lambda in um.
 * Ref: Sellmeier (1871), Schott TIE-29
 */
double go_sellmeier_index(const double B[], const double C[],
                          int n_terms, double lambda_um)
{
    double lambda2, n2;
    int i;
    if (!B || !C || n_terms < 1 || lambda_um <= 0.0) return -1.0;
    lambda2 = lambda_um * lambda_um;
    n2 = 1.0;
    for (i = 0; i < n_terms; i++) {
        double denom = lambda2 - C[i];
        if (fabs(denom) < 1e-30) return -1.0;
        n2 += B[i] * lambda2 / denom;
    }
    if (n2 < 1.0) return 1.0;
    return sqrt(n2);
}

/**
 * Cauchy dispersion: n = A + B/lambda^2 + C/lambda^4.
 * Simpler alternative, valid in visible away from absorption.
 * Ref: Cauchy (1836), Born & Wolf S2.3
 */
double go_cauchy_index(double A, double B, double C, double lambda_um)
{
    double lambda2;
    if (lambda_um <= 0.0) return -1.0;
    lambda2 = lambda_um * lambda_um;
    return A + B / lambda2 + C / (lambda2 * lambda2);
}

/**
 * Abbe number: v_d = (n_d-1)/(n_F-n_C).
 * Crown: v_d>50 (low disp). Flint: v_d<50 (high disp).
 * Ref: Abbe (1873)
 */
double go_abbe_number(double n_d, double n_F, double n_C)
{
    double denom = n_F - n_C;
    if (fabs(denom) < 1e-15) return HUGE_VAL;
    return (n_d - 1.0) / denom;
}

/**
 * Relative partial dispersion: P_{x,y} = (n_x-n_y)/(n_F-n_C).
 * Important for apochromatic lens design.
 */
double go_partial_dispersion(double n_x, double n_y,
                             double n_F, double n_C)
{
    double denom = n_F - n_C;
    if (fabs(denom) < 1e-15) return HUGE_VAL;
    return (n_x - n_y) / denom;
}

/**
 * Refractive index of air (simplified Edlen formula).
 * n_air = 1 + (n_std-1)*(P/101325)*(288.15/(T+273.15))
 * At 550nm, STP: n_air = 1.000277.
 * Ref: Edlen (1966) Metrologia 2, 71
 */
double go_refractive_index_air(double lambda_um, double T_C,
                               double P_Pa)
{
    double n_std, sigma2;
    if (lambda_um <= 0.0) return -1.0;
    sigma2 = 1.0 / (lambda_um * lambda_um);
    n_std = 1.0 + 1e-6 * (64.328 + 29498.1 / (146.0 - sigma2)
                          + 255.4 / (41.0 - sigma2));
    return 1.0 + (n_std - 1.0) * (P_Pa / 101325.0)
                 * (288.15 / (T_C + 273.15));
}

/**
 * Glass map classification.
 * 0=Crown (high v_d), 1=Flint (low v_d), 2=Special.
 */
int go_glass_map_classification(double n_d, double v_d)
{
    if (n_d < 1.4 || n_d > 2.2 || v_d < 15.0 || v_d > 100.0)
        return 2;
    return (v_d >= 50.0) ? 0 : 1;
}

/**
 * Thermo-optic coefficient dn/dT.
 * For BK7: ~2.5e-6/K at 20C.
 * Delta_f = f*(n-1)/n*(CTE - dn/dT/(n-1))*Delta_T.
 * Ref: Schott TIE-19
 */
double go_thermal_dn_dt(double n, double v_d, double T_C)
{
    double base;
    if (n < 1.0 || v_d <= 0.0) return 0.0;
    base = 2.5e-6;
    return base * (n / 1.5) * (60.0 / v_d)
           * (1.0 + 0.005 * (T_C - 20.0));
}

/**
 * Stress-optic birefringence: Delta_n = K * sigma.
 * K in Brewsters (1e-12 / Pa), sigma in Pa.
 * BK7: K~2.7. Fused silica: K~3.4.
 * Ref: Born & Wolf S14.5
 */
double go_stress_birefringence(double stress_pa, double K_brewsters)
{
    return K_brewsters * 1e-12 * stress_pa;
}

/* ================================================================
 * Standard Glass Reference Data
 * Each function returns n at specified wavelength using pre-fitted
 * 3-term Sellmeier coefficients from Schott and other catalogs.
 * ================================================================ */

/* N-BK7 (Schott): Crown glass, v_d=64.17, most common optical glass */
double go_glass_bk7_index(double lambda_um)
{
    double B[3] = {1.03961212, 0.231792344, 1.01046945};
    double C[3] = {0.00600069867, 0.0200179144, 103.560653};
    return go_sellmeier_index(B, C, 3, lambda_um);
}

/* N-F2 (Schott): Flint glass, v_d=36.37, moderate dispersion */
double go_glass_f2_index(double lambda_um)
{
    double B[3] = {1.34533359, 0.209073176, 0.937357162};
    double C[3] = {0.00997743871, 0.047045381, 111.886764};
    return go_sellmeier_index(B, C, 3, lambda_um);
}

/* N-SF11 (Schott): Dense flint, v_d=25.76, high dispersion */
double go_glass_sf11_index(double lambda_um)
{
    double B[3] = {1.73759695, 0.313747346, 1.89878101};
    double C[3] = {0.013188707, 0.0623068142, 155.236290};
    return go_sellmeier_index(B, C, 3, lambda_um);
}

/* Corning 7980 Fused Silica: Lowest dn/dT, used in high-power optics */
double go_glass_fused_silica_index(double lambda_um)
{
    double B[3] = {0.696166300, 0.407942600, 0.897479400};
    double C[3] = {0.00467914826, 0.0135120631, 97.9340025};
    return go_sellmeier_index(B, C, 3, lambda_um);
}

/* CaF2 (Calcium Fluoride): Low dispersion, deep UV transmission */
double go_glass_caf2_index(double lambda_um)
{
    double B[3] = {0.5675888, 0.4710914, 3.8484723};
    double C[3] = {0.00252643, 0.010078333, 1200.555973};
    return go_sellmeier_index(B, C, 3, lambda_um);
}

/* Sapphire (Al2O3): Hard, high index, IR transmission to 5um */
double go_glass_sapphire_index(double lambda_um)
{
    double B[3] = {1.43134930, 0.65054713, 5.3414021};
    double C[3] = {0.0052799261, 0.0142382647, 325.017834};
    return go_sellmeier_index(B, C, 3, lambda_um);
}

/* ZnSe (Zinc Selenide): IR material, transmission 0.6-20um */
double go_glass_znse_index(double lambda_um)
{
    double B[3] = {4.45813734, 0.467216334, 2.89566290};
    double C[3] = {0.017905, 0.1625, 1800.0};
    return go_sellmeier_index(B, C, 3, lambda_um);
}

/* Ge (Germanium): IR material, n~4.0, used in thermal imaging */
double go_glass_germanium_index(double lambda_um)
{
    double B[3] = {9.28156, 6.72880, 0.21307};
    double C[3] = {0.0, 0.6641159, 3870.0};
    return go_sellmeier_index(B, C, 3, lambda_um);
}
