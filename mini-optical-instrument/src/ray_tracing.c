/**
 * @file ray_tracing.c
 * @brief Paraxial ray tracing: ABCD matrices, cardinal points, Gaussian beams.
 * Covers L1, L3, L4, L6.
 * Reference: Hecht Ch.5-6, Born & Wolf Ch.4-5, Siegman "Lasers".
 * Course: MIT 8.07, Stanford PHYSICS 230.
 */

#include "ray_tracing.h"
#include <stdlib.h>
#include <float.h>
#include <string.h>
#include <complex.h>

/* ================================================================
 * L1/L3: ABCD Matrix Operations
 * ================================================================ */

OIABCDMatrix oi_abcd_identity(void)
{
    OIABCDMatrix m;
    m.a = 1.0; m.b = 0.0; m.c = 0.0; m.d = 1.0;
    m.det = 1.0;
    return m;
}

OIABCDMatrix oi_abcd_free_space(double distance, double n)
{
    /* Free-space propagation: [y'] = [1  d/n] [y]
     *                          [u']   [0   1 ] [u]
     * where u = n*theta is the reduced angle.
     * Determinant = 1 (symplectic: AD-BC = n_in/n_out). */
    OIABCDMatrix m;
    m.a = 1.0;  m.b = distance / n;
    m.c = 0.0;  m.d = 1.0;
    m.det = 1.0;
    return m;
}

OIABCDMatrix oi_abcd_thin_lens(double focal_length)
{
    /* Thin lens: [y'] = [  1    0] [y]
     *            [u']   [-1/f  1] [u]
     * Converging lens: f > 0. Diverging lens: f < 0. */
    OIABCDMatrix m;
    m.a = 1.0;       m.b = 0.0;
    m.c = -1.0 / focal_length;  m.d = 1.0;
    m.det = 1.0;
    return m;
}

OIABCDMatrix oi_abcd_thick_lens(double n_lens, double r1, double r2,
                                  double thickness, double n_medium)
{
    /* Thick lens as three cascaded elements:
     * 1. Refraction at first surface (r1)
     * 2. Translation through lens material (thickness/n_lens)
     * 3. Refraction at second surface (r2)
     *
     * Lens maker's formula: 1/f = (n_lens/n_medium - 1)*(1/r1 - 1/r2)
     *                        + (n_lens/n_medium - 1)^2 * thickness/(n_lens*r1*r2)
     *
     * Sign convention: r > 0 for convex (center of curvature to the right),
     *                  r < 0 for concave (center of curvature to the left). */
    if (n_lens <= 0.0 || n_medium <= 0.0) return oi_abcd_identity();

    OIABCDMatrix refr1, trans, refr2;

    /* Refraction at first surface */
    double power1 = (n_lens - n_medium) / r1;
    refr1.a = 1.0;       refr1.b = 0.0;
    refr1.c = -power1;   refr1.d = 1.0;

    /* Translation through lens */
    trans.a = 1.0;       trans.b = thickness / n_lens;
    trans.c = 0.0;       trans.d = 1.0;

    /* Refraction at second surface (exit) */
    double power2 = (n_medium - n_lens) / r2;
    refr2.a = 1.0;       refr2.b = 0.0;
    refr2.c = -power2;   refr2.d = 1.0;

    OIABCDMatrix m = oi_abcd_compose(refr2, oi_abcd_compose(trans, refr1));
    return m;
}

OIABCDMatrix oi_abcd_spherical_mirror(double R)
{
    /* Spherical mirror: [y'] = [  1    0] [y]
     *                   [u']   [-2/R  1] [u]
     * Focal length: f = R/2.
     * R > 0 for concave (center of curvature on same side as incident light),
     * R < 0 for convex. */
    OIABCDMatrix m;
    m.a = 1.0;       m.b = 0.0;
    m.c = -2.0 / R;  m.d = 1.0;
    m.det = 1.0;
    return m;
}

OIABCDMatrix oi_abcd_dielectric_interface(double n1, double n2, double Rc)
{
    /* Refraction at a curved dielectric interface.
     * [y'] = [  1            0] [y]
     * [u']   [(n1-n2)/Rc    1] [u]
     * The determinant is n1/n2 (ABCD law for reduced angles). */
    OIABCDMatrix m;
    m.a = 1.0;  m.b = 0.0;
    m.c = (n1 - n2) / Rc;  m.d = 1.0;
    m.det = n1 / n2;
    return m;
}

OIABCDMatrix oi_abcd_compose(OIABCDMatrix m1, OIABCDMatrix m2)
{
    /* Compose: M = M1 * M2 (M1 applied after M2).
     * The determinant multiplies: det(M) = det(M1)*det(M2).
     * For lossless systems between same media: det = 1. */
    OIABCDMatrix m;
    m.a = m1.a * m2.a + m1.b * m2.c;
    m.b = m1.a * m2.b + m1.b * m2.d;
    m.c = m1.c * m2.a + m1.d * m2.c;
    m.d = m1.c * m2.b + m1.d * m2.d;
    m.det = m1.det * m2.det;
    return m;
}

OIABCDMatrix oi_abcd_inverse(OIABCDMatrix m)
{
    /* Inverse ABCD matrix: M^-1 = (1/det)*[[d, -b], [-c, a]].
     * For a system with det = n_in/n_out, the inverse represents
     * backward propagation. */
    OIABCDMatrix inv;
    if (fabs(m.det) < DBL_EPSILON) return oi_abcd_identity();
    inv.a = m.d / m.det;
    inv.b = -m.b / m.det;
    inv.c = -m.c / m.det;
    inv.d = m.a / m.det;
    inv.det = 1.0 / m.det;
    return inv;
}

void oi_abcd_apply(OIABCDMatrix m, double *y, double *theta)
{
    if (!y || !theta) return;
    double y_in = *y;
    double t_in = *theta;
    *y = m.a * y_in + m.b * t_in;
    *theta = m.c * y_in + m.d * t_in;
}

/* ================================================================
 * L6: Gaussian Beam Analysis (Siegman, Boyd & Gordon)
 * ================================================================ */

double oi_gaussian_beam_rayleigh_range(double w0, double wavelength, double n)
{
    /* Rayleigh range: z_R = pi * n * w0^2 / lambda.
     * Half the confocal parameter b = 2*z_R.
     * Within |z| < z_R, the beam remains approximately collimated. */
    if (wavelength <= 0.0 || w0 <= 0.0 || n <= 0.0) return -1.0;
    return M_PI * n * w0 * w0 / wavelength;
}

double oi_gaussian_beam_radius(double w0, double z, double wavelength, double n)
{
    /* Beam radius: w(z) = w0 * sqrt(1 + (z/z_R)^2).
     * Hyperbolic expansion away from the waist. */
    if (w0 <= 0.0) return -1.0;
    double zr = oi_gaussian_beam_rayleigh_range(w0, wavelength, n);
    if (zr <= 0.0) return -1.0;
    return w0 * sqrt(1.0 + (z / zr) * (z / zr));
}

double oi_gaussian_beam_curvature(double w0, double z, double wavelength, double n)
{
    /* Wavefront radius of curvature: R(z) = z * (1 + (z_R/z)^2).
     * R = infinity at the waist (z = 0): plane wavefront.
     * |R| is minimum at z = +/-z_R (most curved wavefront). */
    if (w0 <= 0.0 || wavelength <= 0.0 || n <= 0.0) return nan("");
    double zr = oi_gaussian_beam_rayleigh_range(w0, wavelength, n);
    if (fabs(z) < DBL_EPSILON) return INFINITY;
    return z * (1.0 + (zr / z) * (zr / z));
}

double oi_gaussian_beam_divergence(double w0, double wavelength, double n)
{
    /* Far-field divergence half-angle: theta_div = lambda / (pi * n * w0).
     * This is the asymptotic cone angle for z >> z_R. */
    if (w0 <= 0.0 || wavelength <= 0.0 || n <= 0.0) return -1.0;
    return wavelength / (M_PI * n * w0);
}

double oi_gaussian_beam_gouy_phase(double z, double zr)
{
    /* Gouy phase shift: psi = arctan(z/z_R).
     * The fundamental Gaussian beam acquires a pi phase shift
     * relative to a plane wave when passing through the focus.
     * Higher-order modes: psi_pl = (2p+|l|+1) * arctan(z/z_R). */
    if (zr <= 0.0) return 0.0;
    return atan(z / zr);
}

OIGaussianBeam oi_gaussian_beam_create(double wavelength, double w0,
                                        double z, double n)
{
    OIGaussianBeam beam;
    beam.wavelength = wavelength;
    beam.w0 = w0;
    beam.z = z;
    beam.n = n;

    if (wavelength <= 0.0 || w0 <= 0.0 || n <= 0.0) {
        beam.zr = 0.0; beam.w_z = 0.0;
        beam.r_curvature = 0.0; beam.gouy_phase = 0.0;
        beam.divergence = 0.0;
        return beam;
    }

    beam.zr = oi_gaussian_beam_rayleigh_range(w0, wavelength, n);
    beam.w_z = oi_gaussian_beam_radius(w0, z, wavelength, n);
    beam.r_curvature = oi_gaussian_beam_curvature(w0, z, wavelength, n);
    beam.gouy_phase = oi_gaussian_beam_gouy_phase(z, beam.zr);
    beam.divergence = oi_gaussian_beam_divergence(w0, wavelength, n);
    return beam;
}

/* ================================================================
 * L6: Complex q-parameter (Kogelnik ABCD law)
 * ================================================================ */

OIBeamQParam oi_qparam_create(OIGaussianBeam beam)
{
    /* Complex q-parameter: 1/q = 1/R - i*lambda/(pi*n*w^2).
     * q = z + i*z_R at the beam waist (R=infinity). */
    OIBeamQParam qp;
    qp.n = beam.n;

    if (beam.w_z <= 0.0 || beam.wavelength <= 0.0 || beam.n <= 0.0) {
        qp.q = 0.0;
        return qp;
    }

    double inv_R = 0.0;
    if (isfinite(beam.r_curvature) && fabs(beam.r_curvature) > DBL_EPSILON)
        inv_R = 1.0 / beam.r_curvature;

    double imag_part = -beam.wavelength / (M_PI * beam.n * beam.w_z * beam.w_z);
    /* 1/q = inv_R + j*imag_part */
    double complex inv_q = inv_R + imag_part * I;
    qp.q = 1.0 / inv_q;
    return qp;
}

OIGaussianBeam oi_qparam_to_beam(OIBeamQParam qp, double wavelength)
{
    OIGaussianBeam beam;
    beam.wavelength = wavelength;
    beam.n = qp.n;

    if (cabs(qp.q) < DBL_EPSILON || wavelength <= 0.0) {
        beam.w0 = 0.0; beam.w_z = 0.0; beam.z = 0.0; beam.zr = 0.0;
        beam.r_curvature = 0.0; beam.gouy_phase = 0.0; beam.divergence = 0.0;
        return beam;
    }

    double complex inv_q = 1.0 / qp.q;
    double inv_R = creal(inv_q);
    double imag_inv = cimag(inv_q);

    beam.r_curvature = (fabs(inv_R) > DBL_EPSILON) ? 1.0 / inv_R : INFINITY;

    double factor = -wavelength / (M_PI * qp.n);
    if (imag_inv >= 0.0) imag_inv = -1e-6;
    beam.w_z = sqrt(factor / imag_inv);

    double zr = oi_gaussian_beam_rayleigh_range(beam.w_z, wavelength, qp.n);
    beam.z = 0.0;
    if (isnan(zr) || zr <= 0.0) zr = 1.0;

    beam.zr = zr;
    beam.w0 = beam.w_z / sqrt(1.0 + (beam.z / zr) * (beam.z / zr));
    beam.gouy_phase = oi_gaussian_beam_gouy_phase(beam.z, zr);
    beam.divergence = oi_gaussian_beam_divergence(beam.w0, wavelength, qp.n);

    return beam;
}

OIBeamQParam oi_qparam_transform(OIBeamQParam q_in, OIABCDMatrix abcd)
{
    /* Kogelnik ABCD law: q_out = (A*q_in + B) / (C*q_in + D).
     * This is the fundamental law of Gaussian beam propagation
     * through paraxial optical systems.
     * Theorem: The ABCD law follows directly from Huygens integral
     * applied to the paraxial wave equation (Siegman 1986). */
    OIBeamQParam q_out;
    q_out.n = q_in.n;

    double complex denom = abcd.c * q_in.q + abcd.d;
    if (cabs(denom) < DBL_EPSILON) {
        q_out.q = INFINITY;
        return q_out;
    }

    q_out.q = (abcd.a * q_in.q + abcd.b) / denom;
    return q_out;
}

/* ================================================================
 * L6: Cardinal Points
 * ================================================================ */

OICardinalPoints oi_abcd_cardinal_points(OIABCDMatrix abcd, double n_in,
                                           double n_out)
{
    /* Extract cardinal points from the system ABCD matrix.
     *
     * For a system from input plane P1 to output plane P2 with
     * refractive indices n_in, n_out:
     *
     * Effective focal length: EFL = -1/C (image-space) = n_out/(n_in*C) (object-space)
     * Front focal point: FFP = D/C (distance from P1)
     * Back focal point: BFP = -A/C (distance from P2)
     * Front principal plane: FHP = (D - n_out/n_in)/C
     * Back principal plane: BHP = (1 - A)/C
     *
     * For n_in = n_out (most common case):
     * EFL = -1/C, FFP = D/C, BFP = -A/C,
     * FHP = (D-1)/C, BHP = (1-A)/C.
     *
     * Nodal points coincide with principal points when n_in = n_out. */
    OICardinalPoints cp;
    memset(&cp, 0, sizeof(cp));

    if (fabs(abcd.c) < DBL_EPSILON) {
        /* Afocal system (telescope): C = 0.
         * Angular magnification = D (or 1/A for n_in != n_out).
         * Focal points and principal planes are at infinity. */
        cp.effective_focal = INFINITY;
        return cp;
    }

    cp.effective_focal = -1.0 / abcd.c;
    cp.back_focal = -abcd.a / abcd.c;
    cp.front_focal = abcd.d / abcd.c;
    cp.back_principal = (1.0 - abcd.a) / abcd.c;
    cp.front_principal = (abcd.d - 1.0) / abcd.c;

    if (fabs(n_in - n_out) > DBL_EPSILON) {
        cp.back_principal = (1.0 - abcd.a * n_out / n_in) / abcd.c;
        cp.front_principal = (abcd.d - n_out / n_in) / abcd.c;
        cp.back_nodal = cp.back_principal + cp.effective_focal * (1.0 - n_out/n_in);
        cp.front_nodal = cp.front_principal + cp.effective_focal * (1.0 - n_in/n_out);
    } else {
        cp.back_nodal = cp.back_principal;
        cp.front_nodal = cp.front_principal;
    }

    return cp;
}

/* ================================================================
 * L6: Lens System Analysis
 * ================================================================ */

double oi_lens_makers_formula(double n_lens, double r1, double r2,
                               double thickness, double n_medium)
{
    /* Lens maker's formula (thick lens):
     * 1/f = (n_lens/n_medium - 1) * [1/r1 - 1/r2
     *       + (n_lens/n_medium - 1)*thickness/(n_lens*r1*r2)]
     *
     * Thin lens limit (thickness -> 0):
     * 1/f = (n_lens/n_medium - 1) * (1/r1 - 1/r2).
     *
     * Power in diopters: P = n_medium / f (with f in meters). */
    if (n_lens <= 0.0 || n_medium <= 0.0) return nan("");
    double n_ratio = n_lens / n_medium;
    double factor = n_ratio - 1.0;

    if (fabs(r1) < DBL_EPSILON || fabs(r2) < DBL_EPSILON)
        return nan("");

    double inv_f = factor * (1.0/r1 - 1.0/r2
                    + factor * thickness / (n_lens * r1 * r2));
    return inv_f;
}

double oi_thin_lens_equation(double s_obj, double f)
{
    /* Thin lens equation: 1/s_obj + 1/s_img = 1/f.
     * Returns the image distance s_img.
     * s_obj > 0: real object (on incident side).
     * s_img > 0: real image (on exit side).
     * f > 0: converging lens. */
    if (fabs(s_obj) < DBL_EPSILON || fabs(f) < DBL_EPSILON)
        return nan("");
    double inv_s_img = 1.0/f - 1.0/s_obj;
    if (fabs(inv_s_img) < DBL_EPSILON) return INFINITY;
    return 1.0 / inv_s_img;
}

double oi_lens_power(double focal_length)
{
    /* Lens power in diopters: P = 1/f [m^-1].
     * Positive power: converging. Negative power: diverging.
     * Human eye: ~60 D (cornea ~43 D + lens ~17 D).
     * Typical eyeglass correction: +/- 0.25 to +/- 10 D. */
    if (fabs(focal_length) < DBL_EPSILON) return nan("");
    return 1.0 / focal_length;
}

double oi_two_lens_separation(double f1, double f2)
{
    /* Optimal separation for an afocal telescope:
     * d = f1 + f2 (Keplerian, inverting).
     * d = f1 - f2 (Galilean, erect). */
    if (f1 <= 0.0) return -1.0;
    return f1 + f2;
}

double oi_two_lens_effective_focal(double f1, double f2, double d)
{
    /* Effective focal length of two thin lenses separated by d:
     * 1/f_eff = 1/f1 + 1/f2 - d/(f1*f2).
     *
     * For d = 0: 1/f_eff = 1/f1 + 1/f2 (lenses in contact).
     * For d = f1 + f2: f_eff = infinity (afocal telescope).
     *
     * This formula is used in zoom lens design and
     * compound microscope objective + eyepiece analysis. */
    if (fabs(f1) < DBL_EPSILON || fabs(f2) < DBL_EPSILON)
        return nan("");
    double inv_f = 1.0/f1 + 1.0/f2 - d/(f1*f2);
    if (fabs(inv_f) < DBL_EPSILON) return INFINITY;
    return 1.0 / inv_f;
}

/* ================================================================
 * L6: Ray Bundle Properties
 * ================================================================ */

double oi_lagrange_invariant(double n, double y, double u)
{
    /* Optical Lagrange invariant (Helmholtz-Lagrange invariant):
     * H = n * (y_bar * u - y * u_bar).
     * For a single paraxial ray: H = n * y * u.
     *
     * H is conserved through any optical system (Snell's law consequence).
     * It relates object/ image heights and angles:
     * n_obj * y_obj * u_obj = n_img * y_img * u_img.
     *
     * This invariant is the paraxial limit of etendue conservation
     * and is fundamental to all optical system scaling laws:
     * - Higher magnification -> smaller field of view
     * - Larger aperture -> smaller depth of field */
    return n * y * u;
}

double oi_stop_shift_ratio(double y_marginal, double y_chief)
{
    /* Stop shift ratio: S = y_chief / y_marginal (at the stop).
     *
     * Used in aberration theory (e.g., Seidel sums):
     * Stop shift affects coma, astigmatism, and distortion.
     * S = 0: stop at the lens (no shift).
     *
     * In optical design, shifting the aperture stop is a primary
     * technique for balancing aberrations. The stop shift equations
     * (Wynne 1954) give the change in Seidel coefficients. */
    if (fabs(y_marginal) < DBL_EPSILON) return nan("");
    return y_chief / y_marginal;
}
