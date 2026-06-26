/**
 * gaussian_beam.c - Gaussian beam propagation
 *
 * L1 Definitions: Beam waist w0, Rayleigh range z_R, beam radius w(z),
 *   radius of curvature R(z), Gouy phase eta(z), divergence angle theta,
 *   beam quality factor M^2, complex q-parameter
 * L2 Core Concepts: Paraxial wave equation, fundamental Gaussian mode
 *   (TEM_00), ABCD law, focusing by lenses
 * L6 Canonical Systems: Laser beam propagation, beam expanders,
 *   focusing to a tight spot
 * L7 Applications: Laser beam characterization (M^2 measurement),
 *   mode-matching in cavities, fiber coupling
 *
 * Reference:
 *   Siegman "Lasers" Ch.16-21
 *   Saleh & Teich "Fundamentals of Photonics" 3rd ed., sec3.1-3.3
 *   Kogelnik & Li, Proc. IEEE 54, 1312-1329 (1966)
 *   Yariv "Quantum Electronics" 3rd ed., Ch.6
 */

#include "wave_optics.h"
#include <math.h>
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================
 * gaussian_beam_init - Initialize Gaussian beam at waist (z = 0)
 *
 * At z = 0:
 *   w(0) = w0
 *   R(0) = infinity (planar wavefront at waist)
 *   eta(0) = 0
 *   z_R = pi w0^2 / (lambda M^2)
 *   theta = lambda M^2 / (pi w0)
 *
 * The M^2 factor accounts for non-ideal beam quality.
 * M^2 = 1 for a perfect TEM_00 Gaussian.
 * M^2 > 1 for higher-order modes or multimode beams.
 *
 * Reference: Siegman sec17.2
 *
 * @complexity O(1)
 * ============================================================ */
void gaussian_beam_init(WO_GaussianBeam *beam, double w0,
                         double lambda, double M2)
{
    if (!beam) return;
    if (w0 <= 0.0 || lambda <= 0.0 || M2 < 1.0) return;

    beam->w0         = w0;
    beam->wavelength = lambda;
    beam->M2         = M2;
    beam->z_R        = M_PI * w0 * w0 / (lambda * M2);
    beam->divergence = lambda * M2 / (M_PI * w0);
    beam->z_position = 0.0;
    beam->w_z        = w0;
    beam->R_z        = INFINITY;
    beam->gouy_phase = 0.0;
}

/* ============================================================
 * gaussian_beam_propagate - Propagate beam by distance dz
 *
 * Advances z by dz and recomputes all position-dependent parameters.
 *
 * @complexity O(1)
 * ============================================================ */
void gaussian_beam_propagate(WO_GaussianBeam *beam, double dz)
{
    gaussian_beam_set_position(beam, beam->z_position + dz);
}

/* ============================================================
 * gaussian_beam_set_position - Set beam to a specific z position
 *
 * w(z)   = w0 sqrt[1 + (z/z_R)^2]
 * R(z)   = z [1 + (z_R/z)^2]                                    (z != 0)
 * eta(z) = arctan(z/z_R)                                          Gouy phase
 *
 * The Gouy phase is an extra pi phase shift that a Gaussian beam
 * accumulates as it passes through a focus (from z = -inf to +inf).
 * This is a manifestation of the transverse spatial confinement.
 *
 * @complexity O(1)
 * ============================================================ */
void gaussian_beam_set_position(WO_GaussianBeam *beam, double z)
{
    if (!beam) return;

    beam->z_position = z;
    double z_ratio = z / beam->z_R;

    beam->w_z = beam->w0 * sqrt(1.0 + z_ratio * z_ratio);

    if (fabs(z) > 1e-15) {
        beam->R_z = z * (1.0 + 1.0 / (z_ratio * z_ratio));
    } else {
        beam->R_z = INFINITY;  /* Planar wavefront at waist */
    }

    beam->gouy_phase = atan(z_ratio);
}

/* ============================================================
 * gaussian_beam_intensity_axial - On-axis intensity (normalized)
 *
 * @math I(z) / I0 = 1 / [1 + (z/z_R)^2]
 *
 * At z = z_R, the on-axis intensity has dropped to half of the
 * peak value (at the waist).
 *
 * @complexity O(1)
 * ============================================================ */
double gaussian_beam_intensity_axial(const WO_GaussianBeam *beam, double z)
{
    if (!beam) return 0.0;
    double z_ratio = z / beam->z_R;
    return 1.0 / (1.0 + z_ratio * z_ratio);
}

/* ============================================================
 * gaussian_beam_intensity_radial - Radial intensity profile
 *
 * @math I(r, z) = I0 (w0/w(z))^2 exp[-2 r^2 / w^2(z)]
 *
 * The 1/e^2 intensity radius at position z is w(z).
 * At r = w(z), the intensity drops to 1/e^2 ~ 13.5% of the on-axis value.
 * At r = w(z)/sqrt(2), the intensity drops to 1/e ~ 36.8%.
 *
 * The factor (w0/w(z))^2 = 1 / [1 + (z/z_R)^2] accounts for the
 * decrease in on-axis intensity due to beam expansion.
 *
 * @complexity O(1)
 * ============================================================ */
double gaussian_beam_intensity_radial(const WO_GaussianBeam *beam,
                                       double r, double z)
{
    if (!beam) return 0.0;
    double z_ratio = z / beam->z_R;
    double w_sq = beam->w0 * beam->w0 * (1.0 + z_ratio * z_ratio);
    double axial_factor = beam->w0 * beam->w0 / w_sq;
    double radial_factor = exp(-2.0 * r * r / w_sq);
    return axial_factor * radial_factor;
}

/* ============================================================
 * gaussian_beam_focus - Focus a collimated Gaussian beam by a lens
 *
 * For a beam with waist w_in at the lens, focused by a lens of focal
 * length f, the new waist (assuming the lens is at the input waist):
 *
 * @math w_out = (lambda f) / (pi w_in)
 *
 * with the waist located approximately at distance f after the lens
 * (for the case where the Rayleigh range of the input beam >> f).
 *
 * More generally, for input beam with waist w_01 at distance d1 before
 * the lens: the output waist w_02 and its position d2 are given by
 * the ABCD law.
 *
 * This simplified version assumes the input waist is at the lens.
 *
 * Reference: Siegman sec17.1, Saleh & Teich sec3.2
 *
 * @complexity O(1)
 * ============================================================ */
void gaussian_beam_focus(const WO_GaussianBeam *beam_in, double f,
                          WO_GaussianBeam *beam_out)
{
    if (!beam_in || !beam_out || f <= 0.0) return;

    /* For beam at the lens (waist at lens), the output waist is at
     * approximately one focal length after the lens */
    double w_out = beam_in->wavelength * f / (M_PI * beam_in->w0);

    gaussian_beam_init(beam_out, w_out, beam_in->wavelength, beam_in->M2);
    /* The output waist is located approximately at z = f from the lens */
    beam_out->z_position = f;
    gaussian_beam_set_position(beam_out, 0.0);  /* Reset to new waist */
}

/* ============================================================
 * gaussian_beam_abcd_transform - Transform beam through ABCD system
 *
 * @math q2 = (A q1 + B) / (C q1 + D)
 *
 * where the complex q-parameter is:
 * @math 1/q(z) = 1/R(z) - i lambda / (pi w^2(z) n)
 *
 * This is the ABCD law for Gaussian beams. It allows computing the
 * output beam parameters after an arbitrary paraxial optical system.
 *
 * Reference: Kogelnik & Li (1966), Siegman sec20.1
 *
 * @complexity O(1)
 * ============================================================ */
void gaussian_beam_abcd_transform(WO_GaussianBeam *beam,
                                   const WO_ABCDMatrix *abcd)
{
    if (!beam || !abcd) return;

    double complex qi;
    /* Construct input q-parameter */
    if (isinf(beam->R_z)) {
        /* At waist: 1/R = 0, purely imaginary */
        qi = -I * (beam->w0 * beam->w0 * M_PI) / (beam->wavelength * beam->M2);
    } else {
        qi = 1.0 / (1.0 / beam->R_z
                    - I * beam->wavelength * beam->M2
                      / (M_PI * beam->w_z * beam->w_z));
    }

    /* ABCD transform: q2 = (A q1 + B) / (C q1 + D) */
    double complex qo = (abcd->A * qi + abcd->B) / (abcd->C * qi + abcd->D);

    /* Extract new beam parameters from output q */
    double complex inv_qo = 1.0 / qo;
    double new_R = 1.0 / creal(inv_qo);
    double new_w = sqrt(-beam->wavelength * beam->M2
                        / (M_PI * cimag(inv_qo)));

    beam->R_z = (fabs(new_R) > 1e-15) ? new_R : INFINITY;
    beam->w_z = new_w;
}

/* ============================================================
 * gaussian_beam_m2 - Beam quality factor from measurements
 *
 * @math M^2 = pi w0 theta / lambda
 *
 * Measures how many times the beam divergence exceeds the
 * diffraction-limited value.
 *
 * M^2 = 1: ideal TEM_00 Gaussian (diffraction-limited)
 * M^2 > 1: real laser beam (multimode, aberrated, etc.)
 *
 * Measured by finding the beam waist w0 and far-field divergence theta.
 *
 * @complexity O(1)
 * ============================================================ */
double gaussian_beam_m2(double w0, double theta_div, double lambda)
{
    if (lambda <= 0.0 || w0 <= 0.0) return 1.0;
    double m2 = M_PI * w0 * theta_div / lambda;
    return (m2 < 1.0) ? 1.0 : m2;
}
