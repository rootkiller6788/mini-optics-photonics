/**
 * @file fiber_modes.h
 * @brief Optical fiber mode analysis: LP modes, mode counting, mode field
 *        diameter, confinement factor, Bessel function roots.
 *
 * Reference: D. Gloge, "Weakly Guiding Fibers", Appl. Opt. 10, 2252-2258 (1971)
 *            A. W. Snyder & J. D. Love, "Optical Waveguide Theory" (1983)
 *
 * Level Coverage:
 *   L1: LP mode designations, mode field diameter, confinement factor
 *   L2: Wave optics modes vs geometric optics rays
 *   L3: Bessel functions, Helmholtz equation in cylindrical coordinates
 *   L4: Characteristic equation, cutoff conditions
 *   L5: Root-finding for mode condition
 *   L6: Step-index mode chart, graded-index modes
 */

#ifndef FIBER_MODES_H
#define FIBER_MODES_H

#include "fiber_core.h"

/* Bessel function roots for LP modes (first 10 zeros of J_n) */
#define FIBER_MAX_LP_ROOTS 10

/* LP Mode designation */
typedef struct {
    int l;           /* azimuthal mode number (0 = TE/TM/HE hybrid) */
    int m;           /* radial mode number */
    double V_cutoff; /* cutoff V-value */
} LPMode;

/* LP mode cutoff values for common modes */
extern const LPMode LP_MODE_CUTOFFS[];
extern const int LP_MODE_COUNT;

/* Mode solver result for a single LP mode */
typedef struct {
    LPMode mode_designation;
    double n_eff;            /* effective index */
    double propagation_const;/* ? = k0 * n_eff */
    double kappa;            /* transverse wavenumber in core */
    double gamma;            /* transverse decay in cladding */
    double confinement;      /* power confinement factor in core */
} ModeResult;

/* L1: Number of guided modes in step-index fiber (Gloge formula) */
double num_modes_step_index(double V);

/* L1: Number of guided modes in graded-index fiber (?-profile) */
double num_modes_graded_index(double V, double alpha);

/* L1: Mode field diameter (Petermann II definition for LP01) */
double mode_field_diameter_petermann(double V, double core_radius);

/* L1: Marcuse MFD formula for step-index single-mode fiber */
double mode_field_diameter_marcuse(double V, double core_radius);

/* L1: Power confinement factor in the core */
double confinement_factor(double V);

/* L3: Characteristic equation residual for LP0m modes
 *   f(?a) = J_0(?a)/(?a*J_1(?a)) - K_0(?a)/(?a*K_1(?a)) = 0 */
double characteristic_eq_LP0m(double ka, double V);

/* L3: Characteristic equation for LPlm modes (l > 0) */
double characteristic_eq_LPlm(double ka, double V, int l);

/* L3: Normalized propagation constant b from V (LP01, approximation) */
double b_parameter_approx(double V);

/* L3: Exact b-parameter via root-finding for LP01 mode */
double b_parameter_exact(double V);

/* L3: Transverse wave numbers from V and b */
void transverse_wavenumbers(double V, double b, double core_radius,
                            double wavelength, double *kappa, double *gamma);

/* L3: Spot size (1/e field radius) for the fundamental mode */
double spot_size_fundamental(double V, double core_radius);

/* L6: Print mode chart for a given V range (CSV format to stdout) */
void print_mode_chart(double V_min, double V_max, double V_step);

/* L6: Far-field intensity pattern (Gaussian approximation) */
double far_field_intensity(double theta, double V, double core_radius,
                           double wavelength);

#endif /* FIBER_MODES_H */
