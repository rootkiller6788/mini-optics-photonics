#ifndef NLO_MATERIALS_H
#define NLO_MATERIALS_H

#include "nlo_defs.h"

/*
 * nlo_materials.h - Nonlinear optical materials database
 * Real Sellmeier coefficients and nonlinear parameters
 * Course: MIT 8.07, Boyd App.B, Nikogosyan "NLO Crystals"
 *
 * Sources:
 *   KDP: Zernike (1964), Kirby-Dement'ev (1994)
 *   KTP: Fan et al. (1987), Kato-Takaoka (2002)
 *   BBO: Kato (1986), Eimerl et al. (1987)
 *   LiNbO3: Jundt (1997) for congruent, Schlarb-Betzler (1993)
 *   LBO: Kato (1990, 1994)
 *   Silica: Malitson (1965), Fleming (1984)
 */

/* Number of materials in database */
#define NLO_NUM_MATERIALS 8

/* Initialize material database with real Sellmeier coefficients */
void nlo_materials_init(void);

/* Get crystal by name, returns NULL if not found */
const NLOCrystal *nlo_material_get(const char *name);

/* Get crystal by index */
const NLOCrystal *nlo_material_get_index(int idx);

/* Print all available materials */
void nlo_materials_list(void);

/* ============ Specific material initialization functions ============ */

/*
 * KDP (Potassium Dihydrogen Phosphate) - KH2PO4
 * Point group: 42m, negative uniaxial
 * d_36 = 0.39 pm/V  at 1064 nm
 * Transparency: 180 nm - 1500 nm
 */
void nlo_init_KDP(NLOCrystal *c);

/*
 * KTP (Potassium Titanyl Phosphate) - KTiOPO4
 * Point group: mm2, biaxial
 * d_eff ~ 3.2 pm/V (Type II) at 1064 nm
 * Transparency: 350 nm - 4500 nm
 */
void nlo_init_KTP(NLOCrystal *c);

/*
 * BBO (Beta Barium Borate) - BaB2O4
 * Point group: 3m, negative uniaxial
 * d_22 = 2.2 pm/V, d_31 = 0.08 pm/V at 1064 nm
 * Transparency: 189 nm - 3500 nm
 * Wide phase matching range, UV to IR
 */
void nlo_init_BBO(NLOCrystal *c);

/*
 * LiNbO3 (Lithium Niobate) - LiNbO3
 * Point group: 3m, negative uniaxial
 * d_33 = -27.2 pm/V, d_31 = -4.3 pm/V at 1064 nm
 * Transparency: 400 nm - 5000 nm
 * Large nonlinear coefficient, QPM via periodic poling (PPLN)
 */
void nlo_init_LiNbO3(NLOCrystal *c);

/*
 * LBO (Lithium Triborate) - LiB3O5
 * Point group: mm2, biaxial
 * d_eff ~ 0.85 pm/V at 1064 nm
 * Transparency: 160 nm - 2600 nm
 * High damage threshold, UV applications
 */
void nlo_init_LBO(NLOCrystal *c);

/*
 * Fused Silica (SiO2 glass)
 * Isotropic, no chi^(2), chi^(3) dominant
 * n2 = 2.6e-16 cm^2/W at 1064 nm
 * Transparency: 160 nm - 3000 nm
 * Standard optical fiber material
 */
void nlo_init_Silica(NLOCrystal *c);

/*
 * ZnSe (Zinc Selenide) - ZnSe
 * Point group: 43m, isotropic but noncentrosymmetric
 * d_14 = 78 pm/V at 10.6 um
 * Transparency: 500 nm - 20000 nm
 * Important for IR nonlinear optics (CO2 laser SHG)
 */
void nlo_init_ZnSe(NLOCrystal *c);

/*
 * GaAs (Gallium Arsenide) - GaAs
 * Point group: 43m
 * d_14 = 90 pm/V at 10.6 um
 * n2 = 1.6e-13 cm^2/W
 * Transparency: 900 nm - 17000 nm
 * Semiconductor NLO, orientation-patterned GaAs for QPM
 */
void nlo_init_GaAs(NLOCrystal *c);

/* ============ Utility: compare Sellmeier values at key wavelengths ============ */

/* Print refractive indices of a material at Nd:YAG harmonics */
void nlo_material_print_ndyag_harmonics(const NLOCrystal *c);

/* Get birefringence: Dn = ne - no at given wavelength */
double nlo_birefringence(const NLOCrystal *c, double lambda_um);

/* Check if crystal is uniaxial positive or negative */
int nlo_uniaxial_sign(const NLOCrystal *c, double lambda_um);

#endif /* NLO_MATERIALS_H */
