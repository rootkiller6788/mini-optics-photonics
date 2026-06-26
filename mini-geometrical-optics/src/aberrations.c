/**
 * aberrations.c -- Seidel Aberrations / Chromatic / Zernike Polynomials
 * L8: Advanced Topics in Lens Design
 * Ref: Welford "Aberrations of Optical Systems" Ch.7-8
 *      Born & Wolf "Principles of Optics" Ch.5, Ch.9
 *      Mahajan "Optical Imaging and Aberrations" Ch.3-4
 *      Noll (1976) "Zernike polynomials and atmospheric turbulence" JOSA 66
 *
 * Knowledge points (each function = one independent concept):
 *   go_spherical_aberration_longitudinal   -- Primary spherical (axial)
 *   go_spherical_aberration_transverse     -- Primary spherical (lateral)
 *   go_coma_tangential                     -- Tangential coma
 *   go_coma_sagittal                       -- Sagittal coma
 *   go_astigmatism                         -- Sagittal & tangential foci
 *   go_field_curvature_radius              -- Petzval field curvature
 *   go_distortion_relative                 -- Relative distortion
 *   go_chromatic_longitudinal              -- Axial color
 *   go_chromatic_lateral                   -- Lateral color
 *   go_achromatic_doublet                  -- Achromatic doublet design
 *   go_seidel_coefficients                 -- Full Seidel sum
 *   go_zernike                             -- Zernike polynomials (Noll)
 *   go_rms_wavefront_error                 -- RMS from Zernike coeffs
 *
 * Aberrations are deviations from ideal (paraxial) image formation.
 * The Seidel (primary) aberrations are the third-order terms in the
 * expansion of the wavefront error. They are:
 *   Spherical (W_040): Aperture-dependent, field-independent
 *   Coma (W_131):      Linear in field, quadratic in aperture
 *   Astigmatism (W_222): Quadratic in field and aperture
 *   Field Curvature (W_220): Quadratic in field, zero in aperture
 *   Distortion (W_311): Cubic in field, linear in aperture
 */

#include <math.h>
#include "geometrical_optics.h"

/* ================================================================
 * Spherical Aberration -- Longitudinal
 *
 * LA = a * h^2
 *
 * where a = spherical aberration coefficient,
 *       h = normalized aperture height (0 to 1).
 *
 * Longitudinal spherical aberration is the shift of the paraxial
 * focus along the axis. Marginal rays (h=1) focus closer to the
 * lens than paraxial rays (h->0) for positive spherical.
 *
 * This is the only Seidel aberration that appears on-axis.
 * It limits the resolution of high-NA lenses.
 *
 * Ref: Welford S7.2, Born & Wolf S5.3
 * ================================================================ */
double go_spherical_aberration_longitudinal(double a, double h, double f)
{
    if (h < 0.0 || h > 1.0) return 0.0;
    return a * h * h * f;
}

/* ================================================================
 * Spherical Aberration -- Transverse
 *
 * TA = a * h^3 * s_i / f
 *
 * The transverse (lateral) blur at the paraxial image plane.
 * For a lens at full aperture (h=1) with image distance s_i:
 *   TA = a * s_i / f
 *
 * The RMS spot radius for pure spherical is TA/4.
 * ================================================================ */
double go_spherical_aberration_transverse(double a, double h,
                                          double s_i, double f)
{
    if (h < 0.0 || h > 1.0) return 0.0;
    if (fabs(f) < 1e-30) return 0.0;
    return a * h * h * h * s_i / f;
}

/* ================================================================
 * Coma -- Tangential (Meridional)
 *
 * Coma_T = 3 * C * omega * h^2
 *
 * C = coma coefficient, omega = field angle, h = normalized aperture.
 *
 * Tangential coma is measured in the meridional plane (the plane
 * containing the optical axis and the off-axis object point).
 * It produces the characteristic "comet" shape with the tail
 * pointing toward (negative coma) or away from (positive coma)
 * the optical axis.
 *
 * Ref: Welford S7.3
 * ================================================================ */
double go_coma_tangential(double C, double omega, double h)
{
    if (h < 0.0 || h > 1.0) return 0.0;
    return 3.0 * C * omega * h * h;
}

/* ================================================================
 * Coma -- Sagittal
 *
 * Coma_S = C * omega * h^2
 *
 * Sagittal coma is 1/3 of the tangential coma.
 * The combined effect produces a blur spot that is roughly
 * comet-shaped, elongated in the meridional direction.
 * ================================================================ */
double go_coma_sagittal(double C, double omega, double h)
{
    if (h < 0.0 || h > 1.0) return 0.0;
    return C * omega * h * h;
}

/* ================================================================
 * Astigmatism
 *
 * Sagittal focus shift:  delta_s = A * omega^2
 * Tangential focus shift: delta_t = 3 * A * omega^2
 *
 * Astigmatism occurs when the tangential and sagittal foci are
 * at different axial positions. The "circle of least confusion"
 * lies midway between them.
 *
 * For a simple lens, A > 0 typically, meaning the sagittal focus
 * is closer to the lens than the tangential focus.
 *
 * Ref: Welford S7.4, Born & Wolf S5.3
 * ================================================================ */
void go_astigmatism(double A, double omega,
                    double *delta_sagittal, double *delta_tangential)
{
    double omega2;
    if (!delta_sagittal || !delta_tangential) return;
    omega2 = omega * omega;
    *delta_sagittal   = A * omega2;
    *delta_tangential = 3.0 * A * omega2;
}

/* ================================================================
 * Petzval Field Curvature
 *
 * R_p = f / (2 * P * omega^2)
 *
 * P = Petzval sum (dimensionless), f = focal length,
 * omega = field angle.
 *
 * The Petzval surface is the natural curved image surface of an
 * optical system, even in the absence of astigmatism.
 * Flat-field (anastigmatic) designs require P -> 0 via proper
 * lens power distribution.
 *
 * The Petzval condition for a flat field is:
 *   sum(phi_i / n_i) = 0
 * where phi_i = power of element i, n_i = its refractive index.
 *
 * Ref: Born & Wolf S5.3, Kingslake Ch.8
 * ================================================================ */
double go_field_curvature_radius(double P, double f, double omega)
{
    double denom;
    if (fabs(omega) < 1e-15) return HUGE_VAL;  /* on axis, flat */
    denom = 2.0 * P * omega * omega;
    if (fabs(denom) < 1e-30) return HUGE_VAL;
    return f / denom;
}

/* ================================================================
 * Distortion -- Relative
 *
 * dist = D * omega^3
 *
 * D = distortion coefficient, omega = field angle.
 * Multiply by 100 for percentage distortion.
 *
 * Positive distortion (D>0): pincushion (corners stretched outward)
 * Negative distortion (D<0): barrel (corners compressed inward)
 *
 * Distortion does not blur the image; it only displaces image
 * points radially. It is the only Seidel aberration that does
 * not degrade resolution.
 *
 * Typical acceptable distortion:
 *   Photographic lens: < 2%
 *   Metrology lens: < 0.1%
 *   Fisheye lens: up to 100% (intentional)
 *
 * Ref: Welford S7.5
 * ================================================================ */
double go_distortion_relative(double D, double omega)
{
    return D * omega * omega * omega;
}

/* Longitudinal chromatic: Delta_f = f/v_d.
 * BK7 (v_d=64): f=100mm => Delta_f=1.56mm axial shift. */
double go_chromatic_longitudinal(double f, double v_d)
{
    if (v_d <= 0.0) return HUGE_VAL;
    return f / v_d;
}

/* Lateral chromatic: Delta_h = h/v_d.
 * Blue image slightly larger than red for common glasses. */
double go_chromatic_lateral(double h, double v_d)
{
    if (v_d <= 0.0) return HUGE_VAL;
    return h / v_d;
}

/* Achromatic doublet design.
 * phi1/v1 + phi2/v2 = 0, phi1 + phi2 = phi_total.
 * phi1 = phi_tot * v1/(v1-v2), phi2 = phi_tot * v2/(v2-v1). */
void go_achromatic_doublet(double phi_total, double v1, double v2,
                           double *phi1, double *phi2)
{
    double v_diff;
    if (!phi1 || !phi2) return;
    v_diff = v1 - v2;
    if (fabs(v_diff) < 1e-15) {
        *phi1 = phi_total;
        *phi2 = 0.0;
        return;
    }
    *phi1 = phi_total * v1 / v_diff;
    *phi2 = phi_total * v2 / (-v_diff);
}

/* Seidel coefficients from paraxial ray trace data.
 * Uses marginal and chief ray traces to compute all 5 primary
 * aberration coefficients via the Seidel sum formulas.
 * Ref: Welford S8.2, Born & Wolf S5.3 */
SeidelAberrations go_seidel_coefficients(
    const OpticalSurface surfaces[], int n_surf,
    double object_distance, double field_angle)
{
    SeidelAberrations result = {0.0, 0.0, 0.0, 0.0, 0.0};
    double *marg_h, *chief_h;
    OpticalRay marg_ray, chief_ray;
    double n_entry;
    int i;

    if (!surfaces || n_surf <= 0) return result;

    n_entry = surfaces[0].n_prev;
    if (n_entry <= 0.0) n_entry = 1.0;

    marg_h  = (double*)calloc(n_surf, sizeof(double));
    chief_h = (double*)calloc(n_surf, sizeof(double));
    if (!marg_h || !chief_h) {
        if (marg_h) free(marg_h);
        if (chief_h) free(chief_h);
        return result;
    }

    /* Marginal ray: full aperture, zero field */
    marg_ray.y  = 1.0;
    marg_ray.nu = 0.0;
    go_paraxial_trace(marg_ray, surfaces, n_surf, marg_h);

    /* Chief ray: zero aperture, full field */
    chief_ray.y  = 0.0;
    chief_ray.nu = n_entry * field_angle;
    go_paraxial_trace(chief_ray, surfaces, n_surf, chief_h);

    /* Seidel sums over all surfaces */
    for (i = 0; i < n_surf; i++) {
        double h_marg  = marg_h[i];
        double h_chief = chief_h[i];
        double n_prev  = surfaces[i].n_prev;
        double n_next  = surfaces[i].n_next;
        double R       = surfaces[i].R;
        double c, delta_n, delta_1n, A, B;

        if (h_marg < 1e-15) continue;

        if (fabs(R) > 1e10 || surfaces[i].type == SURFACE_FLAT) {
            c = 0.0;
        } else {
            c = 1.0 / R;
        }

        delta_n  = n_next - n_prev;
        delta_1n = 1.0/n_next - 1.0/n_prev;

        A = n_prev * h_marg * c;   /* marginal refraction invariant */
        B = n_prev * h_chief * c;  /* chief refraction invariant */

        result.spherical   += A * A * h_marg * delta_n / n_next;
        result.coma        += A * B * h_marg * delta_n / n_next;
        result.astigmatism += B * B * h_marg * delta_n / n_next;
        result.field_curv  += c * delta_1n;

        if (fabs(A) > 1e-15) {
            double ratio = B / A;
            result.distortion += ratio * ratio * ratio
                               * h_marg * delta_n / n_next;
        }
    }

    free(marg_h);
    free(chief_h);
    return result;
}

/* Zernike polynomials (Noll indexing j=1..9).
 * Orthonormal basis over unit circle for wavefront representation.
 * j=1 piston, 2-3 tilt, 4 defocus, 5-6 astigmatism,
 * 7-8 coma, 9 spherical.
 * Ref: Noll (1976) JOSA 66, 207-211 */
double go_zernike(int j, double rho, double theta)
{
    double rho2, rho3, rho4;
    if (rho < 0.0 || rho > 1.0) return 0.0;

    switch (j) {
        case 1:  return 1.0;  /* Piston */
        case 2:  return 2.0 * rho * cos(theta);  /* Tip X */
        case 3:  return 2.0 * rho * sin(theta);  /* Tilt Y */
        case 4:  /* Defocus */
            return sqrt(3.0) * (2.0 * rho * rho - 1.0);
        case 5:  /* Astigmatism 45deg */
            return sqrt(6.0) * rho * rho * sin(2.0 * theta);
        case 6:  /* Astigmatism 0deg */
            return sqrt(6.0) * rho * rho * cos(2.0 * theta);
        case 7:  /* Coma X */
            rho3 = rho * rho * rho;
            return sqrt(8.0) * (3.0 * rho3 - 2.0 * rho) * sin(theta);
        case 8:  /* Coma Y */
            rho3 = rho * rho * rho;
            return sqrt(8.0) * (3.0 * rho3 - 2.0 * rho) * cos(theta);
        case 9:  /* Primary spherical */
            rho2 = rho * rho;
            rho4 = rho2 * rho2;
            return sqrt(5.0) * (6.0 * rho4 - 6.0 * rho2 + 1.0);
        default: return 0.0;
    }
}

/* RMS wavefront error from Zernike coefficients (excludes piston).
 * RMS = sqrt(sum_{j>=2} c_j^2).
 * Diffraction-limited: RMS < 0.071 waves (Marechal criterion).
 * Ref: Mahajan "Optical Imaging and Aberrations" Ch.3 */
double go_rms_wavefront_error(const double zernike_coeffs[9])
{
    double sum_sq = 0.0;
    int j;
    if (!zernike_coeffs) return -1.0;
    for (j = 1; j < 9; j++) {  /* skip j=0 (piston) */
        sum_sq += zernike_coeffs[j] * zernike_coeffs[j];
    }
    return sqrt(sum_sq);
}
