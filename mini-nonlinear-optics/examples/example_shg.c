/* example_shg.c - Second-Harmonic Generation efficiency calculation
 * Demonstrates SHG in KDP crystal for Nd:YAG laser (1064 -> 532 nm)
 *
 * This is a complete end-to-end example solving a canonical problem:
 * "What SHG power can I get from a 1W Nd:YAG laser using a 1cm KDP crystal?"
 *
 * Course: MIT 8.07, Boyd Ch.2
 */

#include <stdio.h>
#include <math.h>
#include "nlo_chi2.h"
#include "nlo_phase.h"
#include "nlo_materials.h"

int main(void) {
    printf("=====================================================\n");
    printf(" Example: SHG in KDP — Nd:YAG 1064 nm -> 532 nm\n");
    printf("=====================================================\n\n");

    /* Initialize material database */
    nlo_materials_init();
    const NLOCrystal *kdp = nlo_material_get("KDP");
    if (!kdp) {
        printf("ERROR: KDP not found in material database\n");
        return 1;
    }

    /* Parameters */
    double lambda_fund_nm = 1064.0;
    double lambda_shg_nm = 532.0;
    double lambda_fund_um = 1.064;
    double lambda_shg_um = 0.532;
    double P_fund_W = 1.0;       /* 1 W fundamental power */
    double waist_um = 100.0;     /* 100 um beam waist */
    double L_mm = 10.0;          /* 10 mm crystal length */
    double L_m = L_mm / 1000.0;

    /* 1. Get refractive indices at fundamental and SHG */
    double n_o_w = nlo_sellmeier_no(kdp, lambda_fund_um);
    double n_o_2w = nlo_sellmeier_no(kdp, lambda_shg_um);
    double n_e_2w = nlo_sellmeier_ne(kdp, lambda_shg_um);

    printf("Refractive indices:\n");
    printf("  n_o(%.0f nm) = %.6f\n", lambda_fund_nm, n_o_w);
    printf("  n_o(%.0f nm) = %.6f\n", lambda_shg_nm, n_o_2w);
    printf("  n_e(%.0f nm) = %.6f\n", lambda_shg_nm, n_e_2w);

    /* 2. Phase matching angle for Type I (o+o->e) */
    double theta_pm = nlo_pm_angle_typeI_neg_uniaxial(n_o_w, n_o_2w, n_e_2w);
    printf("\nPhase matching angle: %.2f deg\n",
           theta_pm >= 0 ? theta_pm * 180.0 / M_PI : -1.0);

    /* 3. d_eff for Type I */
    NLODMatrix dmat;
    dmat.d[0][0] = 0.0; dmat.d[0][1] = 0.0; dmat.d[0][2] = 0.0;
    dmat.d[0][3] = 0.39; dmat.d[0][4] = 0.0; dmat.d[0][5] = 0.0;
    dmat.d[1][0] = 0.0; dmat.d[1][1] = 0.0; dmat.d[1][2] = 0.0;
    dmat.d[1][3] = 0.39; dmat.d[1][4] = 0.0; dmat.d[1][5] = 0.0;
    dmat.d[2][0] = 0.0; dmat.d[2][1] = 0.0; dmat.d[2][2] = 0.0;
    dmat.d[2][3] = 0.0;  dmat.d[2][4] = 0.0; dmat.d[2][5] = 0.0;

    double d_eff = nlo_deff_calc(&dmat, theta_pm, 0.0, 0);
    printf("d_eff = %.4f pm/V\n", d_eff);

    /* 4. Beam intensity */
    double waist_m = waist_um * 1e-6;
    double area_m2 = M_PI * waist_m * waist_m;
    double I_fund = 2.0 * P_fund_W / area_m2;  /* peak intensity, Gaussian */
    double I_fund_wcm2 = I_fund / 1e4;
    printf("\nFundamental beam:\n");
    printf("  Power = %.2f W\n", P_fund_W);
    printf("  Waist = %.0f um\n", waist_um);
    printf("  Peak intensity = %.2e W/cm^2\n", I_fund_wcm2);

    /* 5. Phase mismatch with and without angle tuning */
    double Dk_perfect = 0.0;
    double Dk_not_tuned = nlo_delta_k_shg(lambda_fund_nm, n_o_w, n_o_2w);
    double L_coh_not_tuned = nlo_coherence_length(Dk_not_tuned);

    printf("\nPhase matching analysis:\n");
    printf("  Dk (not tuned) = %.2e rad/m\n", Dk_not_tuned);
    printf("  L_coh (not tuned) = %.2f um\n", L_coh_not_tuned * 1e6);
    printf("  Crystal length = %.2f mm = %d L_coh\n",
           L_mm, (int)(L_m / L_coh_not_tuned));

    /* 6. SHG efficiency — perfect phase matching */
    double eta_perfect = nlo_shg_efficiency_undepleted(
        d_eff, L_m, lambda_fund_nm, n_o_w, n_o_2w, I_fund_wcm2, 0.0);

    /* 7. SHG efficiency — with depletion */
    double eta_depleted = nlo_shg_efficiency_depleted(
        d_eff, L_m, lambda_fund_nm, n_o_w, n_o_2w, I_fund_wcm2);

    /* 8. SHG efficiency — without phase matching */
    double eta_no_pm = nlo_shg_efficiency_undepleted(
        d_eff, L_m / 1000.0,  /* only 1 L_coh */
        lambda_fund_nm, n_o_w, n_o_2w, I_fund_wcm2, Dk_not_tuned);

    printf("\n========================================\n");
    printf(" RESULTS\n");
    printf("========================================\n");
    printf("  SHG efficiency (undepleted, PM):  %.4f %%\n",
           eta_perfect * 100.0);
    printf("  SHG efficiency (depleted, PM):    %.4f %%\n",
           eta_depleted * 100.0);
    printf("  SHG efficiency (no PM, single L_coh): %.6f %%\n",
           eta_no_pm * 100.0);
    printf("  SHG output power (PM): %.4f W\n",
           eta_depleted * P_fund_W);
    printf("\n");
    printf("  Phase matching increases efficiency by factor: %.0f\n",
           eta_perfect / (eta_no_pm + 1e-30));

    /* 9. Temperature sensitivity */
    double dk_dT = 4.0 * M_PI / (lambda_fund_nm * 1e-9)
                 * (kdp->dn_dT_o * 1e-6 - kdp->dn_dT_e * 1e-6) * fabs(n_o_2w - n_o_w);
    double DT_FWHM = nlo_thermal_acceptance_shg(L_mm, dk_dT);

    printf("\nTemperature acceptance: DT_FWHM = %.2f K\n", DT_FWHM);
    printf("\nDone.\n");

    return 0;
}