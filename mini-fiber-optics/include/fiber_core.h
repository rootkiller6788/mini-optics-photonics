/**
 * @file fiber_core.h
 * @brief Core definitions for fiber optics: numerical aperture, V-parameter,
 *        effective index, group velocity, cutoff conditions.
 *
 * Reference: G. P. Agrawal, "Fiber-Optic Communication Systems", 5th ed. (2021)
 *            MIT 8.07 Electromagnetism II - waveguides & optical fibers
 *
 * Level Coverage:
 *   L1 (Definitions): NA, V-parameter, effective index, group index, fiber types
 *   L2 (Core Concepts): total internal reflection criterion, single-mode condition
 *   L4 (Fundamental Laws): Snell's law, waveguide condition
 */

#ifndef FIBER_CORE_H
#define FIBER_CORE_H

#include <math.h>
#include <stddef.h>

/* Physical Constants (CODATA 2018) */
#define FIBER_C_LIGHT     299792458.0
#define FIBER_PI           3.14159265358979323846
#define FIBER_V_CUTOFF      2.4048255576957728   /* first zero of J0(x) */

/* Fiber Type Enumeration */
typedef enum {
    FIBER_STEP_INDEX = 0,
    FIBER_GRADED_INDEX,
    FIBER_PHOTONIC_CRYSTAL,
    FIBER_DOUBLE_CLAD,
    FIBER_POLARIZATION_MAINTAINING
} FiberType;

/* Primary Fiber Parameters */
typedef struct {
    double core_index;
    double cladding_index;
    double core_radius;
    double wavelength;
    double length;
    FiberType fiber_type;
    double alpha_profile;
} FiberParams;

/* L1: Numerical Aperture */
double NA_fiber(double n_core, double n_cladding);

/* L1: Relative refractive index difference */
double relative_index_delta(double n_core, double n_cladding);

/* L1, L2: V-Parameter (Normalized Frequency) */
double V_parameter(double core_radius, double wavelength, double NA);

/* L1, L2: Single-mode condition */
int single_mode_cond(double V);

/* L1, L4: Cutoff wavelength */
double cutoff_wavelength(double core_radius, double NA);

/* L1: Effective refractive index approximation */
double effective_index_approx(double n_core, double n_cladding, double V);

/* L1: Normalized propagation constant */
double normalized_propagation_constant(double V);

/* L1: Group index */
double group_index(double n_eff, double wavelength, double dn_eff_dlambda);

/* L1: Group velocity in fiber */
double group_velocity(double n_g);

/* L1: Maximum acceptance angle */
double acceptance_angle(double NA, double external_index);

/* L2, L4: Critical angle for total internal reflection */
double critical_angle(double n_core, double n_cladding);

/* L2: Check if ray satisfies TIR condition */
int is_guided_ray(double ray_angle, double n_core, double n_cladding);

#endif /* FIBER_CORE_H */
