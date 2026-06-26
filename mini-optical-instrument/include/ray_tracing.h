/**
 * @file ray_tracing.h
 * @brief Paraxial ray tracing: ABCD matrices, cardinal points, Gaussian beams.
 *
 * Covers:
 * L1: Ray, ABCD matrix, cardinal points
 * L3: ABCD matrix algebra (symplectic group Sp(2,R))
 * L4: Lens equation, mirror equation
 * L6: Thin/thick lens, telescope, microscope
 *
 * Reference: Hecht Ch.5-6, Born & Wolf Ch.4-5, Siegman "Lasers".
 * Course: MIT 8.07, Stanford PHYSICS 230, Oxford CMT.
 */

#ifndef RAY_TRACING_H
#define RAY_TRACING_H

#include <math.h>
#include <complex.h>
#include "optical_instrument.h"

/* Cardinal points of an optical system */
typedef struct {
    double front_focal;       /* Front focal point position [m] */
    double back_focal;        /* Back focal point position [m] */
    double front_principal;   /* Front principal plane [m] */
    double back_principal;    /* Back principal plane [m] */
    double front_nodal;       /* Front nodal point [m] */
    double back_nodal;        /* Back nodal point [m] */
    double effective_focal;   /* Effective focal length [m] */
} OICardinalPoints;

/* ABCD matrix sources */
OIABCDMatrix oi_abcd_identity(void);
OIABCDMatrix oi_abcd_free_space(double distance, double n);
OIABCDMatrix oi_abcd_thin_lens(double focal_length);
OIABCDMatrix oi_abcd_thick_lens(double n_lens, double r1, double r2, double thickness, double n_medium);
OIABCDMatrix oi_abcd_spherical_mirror(double radius_curvature);
OIABCDMatrix oi_abcd_dielectric_interface(double n1, double n2, double r_curvature);
OIABCDMatrix oi_abcd_compose(OIABCDMatrix m1, OIABCDMatrix m2);
OIABCDMatrix oi_abcd_inverse(OIABCDMatrix m);
void oi_abcd_apply(OIABCDMatrix m, double *y, double *theta);

/* Gaussian beam parameters */
typedef struct {
    double wavelength;     /* Vacuum wavelength [m] */
    double w0;            /* Beam waist radius [m] */
    double z;             /* Position relative to waist [m] */
    double n;             /* Refractive index of medium */
    double zr;            /* Rayleigh range [m] */
    double w_z;           /* Beam radius at z [m] */
    double r_curvature;   /* Wavefront curvature radius [m] */
    double gouy_phase;    /* Gouy phase [rad] */
    double divergence;    /* Far-field divergence half-angle [rad] */
} OIGaussianBeam;

/* Complex q-parameter for Gaussian beam propagation */
typedef struct {
    double complex q;    /* 1/q = 1/R - i*lambda/(pi*n*w^2) */
    double n;            /* Refractive index */
} OIBeamQParam;

/* Gaussian beam analysis */
OIGaussianBeam oi_gaussian_beam_create(double wavelength, double w0, double z, double n);
double oi_gaussian_beam_radius(double w0, double z, double wavelength, double n);
double oi_gaussian_beam_curvature(double w0, double z, double wavelength, double n);
double oi_gaussian_beam_rayleigh_range(double w0, double wavelength, double n);
double oi_gaussian_beam_divergence(double w0, double wavelength, double n);
double oi_gaussian_beam_gouy_phase(double z, double zr);

/* q-parameter propagation through ABCD system */
OIBeamQParam oi_qparam_create(OIGaussianBeam beam);
OIGaussianBeam oi_qparam_to_beam(OIBeamQParam qp, double wavelength);
OIBeamQParam oi_qparam_transform(OIBeamQParam q_in, OIABCDMatrix abcd);

/* Cardinal points extraction from ABCD matrix */
OICardinalPoints oi_abcd_cardinal_points(OIABCDMatrix abcd, double n_in, double n_out);

/* Lens system analysis */
double oi_lens_makers_formula(double n_lens, double r1, double r2, double thickness, double n_medium);
double oi_thin_lens_equation(double s_obj, double f);
double oi_lens_power(double focal_length);
double oi_two_lens_separation(double f1, double f2);
double oi_two_lens_effective_focal(double f1, double f2, double separation);

/* Ray bundle properties */
double oi_lagrange_invariant(double n, double y, double u);
double oi_stop_shift_ratio(double y_marginal, double y_chief);

#endif /* RAY_TRACING_H */
