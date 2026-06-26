/**
 * ray_matrix.c -- ABCD Ray Transfer Matrices
 * L5: Computational Methods for Paraxial Optics
 * Ref: Siegman "Lasers" Ch.15 | Hecht "Optics" S6.2
 *      Gerrard & Burch "Introduction to Matrix Methods in Optics"
 *
 * Knowledge points:
 *   go_abcd_identity             -- Identity matrix
 *   go_abcd_translation          -- Free-space propagation
 *   go_abcd_refraction_spherical -- Refraction at spherical interface
 *   go_abcd_refraction_flat      -- Refraction at flat interface
 *   go_abcd_thin_lens            -- Thin lens
 *   go_abcd_mirror               -- Spherical mirror
 *   go_abcd_compose              -- Matrix multiplication
 *   go_abcd_determinant          -- Determinant (Lagrange invariant)
 *   go_abcd_apply                -- Apply to ray
 *   go_abcd_effective_focal      -- Extract effective focal length
 *   go_abcd_principal_planes     -- Extract principal plane positions
 *   go_abcd_is_focusing          -- Check if system is focusing
 *
 * The ABCD matrix method reduces paraxial ray tracing to 2x2 matrix
 * multiplication. Each optical element/cavity is represented by a
 * matrix M such that:
 *
 *   [y2]   [A B] [y1]
 *   [nu2] = [C D] [nu1]
 *
 * where y = ray height, nu = n*u (optical direction cosine).
 */

#include <math.h>
#include "geometrical_optics.h"

/**
 * Identity Matrix.
 * M = [[1, 0], [0, 1]]
 * Represents no optical effect (useful as initial value).
 */
ABCDMatrix go_abcd_identity(void)
{
    ABCDMatrix M = {1.0, 0.0, 0.0, 1.0};
    return M;
}

/**
 * Translation (Free-Space Propagation) Matrix.
 * M = [[1, t/n], [0, 1]]
 * t = physical propagation distance (mm), n = refractive index.
 *
 * In vacuum/air (n=1): M = [[1, t], [0, 1]].
 * The ray height increases by t*theta while the angle is unchanged.
 */
ABCDMatrix go_abcd_translation(double t, double n)
{
    ABCDMatrix M;
    if (n <= 0.0) {
        M.A = 0.0; M.B = 0.0; M.C = 0.0; M.D = 0.0;
        return M;
    }
    M.A = 1.0; M.B = t / n; M.C = 0.0; M.D = 1.0;
    return M;
}

/**
 * Spherical Refraction Matrix.
 * M = [[1, 0], [-(n2-n1)/(n2*R), n1/n2]]
 *
 * R = radius of curvature (mm), positive if center is to the right.
 * n1 = incident medium index, n2 = transmitted medium index.
 *
 * For a flat surface (R -> infinity): C -> 0, D = n1/n2.
 */
ABCDMatrix go_abcd_refraction_spherical(double R, double n_prev,
                                        double n_next)
{
    ABCDMatrix M;
    if (n_next <= 0.0) {
        M.A = 0.0; M.B = 0.0; M.C = 0.0; M.D = 0.0;
        return M;
    }
    if (fabs(R) < 1e-15) {
        /* Degenerate: zero radius, treat as flat */
        M.A = 1.0; M.B = 0.0; M.C = 0.0; M.D = n_prev / n_next;
        return M;
    }
    M.A = 1.0;
    M.B = 0.0;
    M.C = -(n_next - n_prev) / (n_next * R);
    M.D = n_prev / n_next;
    return M;
}

/**
 * Flat Refraction Matrix (R -> infinity limit).
 * M = [[1, 0], [0, n1/n2]]
 *
 * Only changes the ray angle via Snell law in paraxial approximation.
 * No change in ray height at the interface.
 */
ABCDMatrix go_abcd_refraction_flat(double n_prev, double n_next)
{
    ABCDMatrix M;
    if (n_next <= 0.0) {
        M.A = 0.0; M.B = 0.0; M.C = 0.0; M.D = 0.0;
        return M;
    }
    M.A = 1.0; M.B = 0.0; M.C = 0.0; M.D = n_prev / n_next;
    return M;
}

/**
 * Thin Lens Matrix.
 * M = [[1, 0], [-1/f, 1]]
 *
 * f = focal length (mm), positive for converging, negative for diverging.
 * The lens changes the ray angle by -y/f while preserving height.
 */
ABCDMatrix go_abcd_thin_lens(double f)
{
    ABCDMatrix M;
    if (fabs(f) < 1e-30) {
        /* Zero focal length: degenerate */
        M.A = 0.0; M.B = 0.0; M.C = 0.0; M.D = 0.0;
        return M;
    }
    M.A = 1.0; M.B = 0.0; M.C = -1.0 / f; M.D = 1.0;
    return M;
}

/**
 * Spherical Mirror Matrix.
 * M = [[1, 0], [2/R, 1]]
 *
 * R = radius of curvature (mm).
 * R > 0: concave mirror (converging, C = 2/|R| > 0)
 * R < 0: convex mirror  (diverging,  C = 2/|R| < 0)
 *
 * Note: In the ABCD convention for mirrors, the sign convention
 * yields C = 2/R (not -2/R). The effective focal length is f = -1/C = -R/2.
 */
ABCDMatrix go_abcd_mirror(double R)
{
    ABCDMatrix M;
    if (fabs(R) < 1e-15) {
        /* Flat mirror: R -> infinity, C -> 0 */
        M.A = 1.0; M.B = 0.0; M.C = 0.0; M.D = 1.0;
        return M;
    }
    M.A = 1.0; M.B = 0.0; M.C = 2.0 / R; M.D = 1.0;
    return M;
}

/**
 * Matrix Multiplication: M_out = M2 * M1.
 *
 * [A2 B2] [A1 B1]   [A2*A1+B2*C1  A2*B1+B2*D1]
 * [C2 D2] [C1 D1] = [C2*A1+D2*C1  C2*B1+D2*D1]
 *
 * Note: M1 is applied first to the ray, then M2.
 * To build a system, compose left-to-right:
 *   M_system = M_N * ... * M_2 * M_1
 */
ABCDMatrix go_abcd_compose(ABCDMatrix M1, ABCDMatrix M2)
{
    ABCDMatrix M;
    M.A = M2.A * M1.A + M2.B * M1.C;
    M.B = M2.A * M1.B + M2.B * M1.D;
    M.C = M2.C * M1.A + M2.D * M1.C;
    M.D = M2.C * M1.B + M2.D * M1.D;
    return M;
}

/**
 * Determinant: det = A*D - B*C.
 *
 * For lossless optical systems:
 *   det = n_initial / n_final  (Lagrange invariant)
 *
 * In air-to-air systems: det = 1.
 * A non-unity determinant indicates focusing/defocusing between
 * media of different refractive index.
 */
double go_abcd_determinant(ABCDMatrix M)
{
    return M.A * M.D - M.B * M.C;
}

/**
 * Apply Matrix to Ray: ray_out = M * ray_in.
 *
 * y_out  = A*y_in + B*nu_in
 * nu_out = C*y_in + D*nu_in
 */
OpticalRay go_abcd_apply(ABCDMatrix M, OpticalRay ray)
{
    OpticalRay out;
    out.y  = M.A * ray.y + M.B * ray.nu;
    out.nu = M.C * ray.y + M.D * ray.nu;
    return out;
}

/**
 * Extract Effective Focal Length from System Matrix.
 *
 * f_eff = -1 / C
 *
 * This is the focal length measured from the rear principal plane.
 * For an afocal system: C = 0 => f_eff = infinity.
 */
double go_abcd_effective_focal(ABCDMatrix M)
{
    if (fabs(M.C) < 1e-30) return HUGE_VAL;  /* afocal system */
    return -1.0 / M.C;
}

/**
 * Extract Principal Plane Positions from System Matrix.
 *
 * Front principal plane (distance from system entrance):
 *   h1 = (D - n_out/n_in) / C
 *
 * Rear principal plane (distance from system exit):
 *   h2 = (1 - A) / C
 *
 * Positive values mean the principal plane is to the right of
 * the reference surface.
 *
 * The principal planes are the reference surfaces for measuring
 * focal lengths and object/image distances in complex systems.
 */
void go_abcd_principal_planes(ABCDMatrix M, double n_in, double n_out,
                              double *h1, double *h2)
{
    if (!h1 || !h2) return;

    if (fabs(M.C) < 1e-30) {
        *h1 = HUGE_VAL;
        *h2 = HUGE_VAL;
        return;
    }

    if (n_in <= 0.0) n_in = 1.0;
    if (n_out <= 0.0) n_out = 1.0;

    *h1 = (M.D - n_out/n_in) / M.C;
    *h2 = (1.0 - M.A) / M.C;
}

/**
 * Check if System is Focusing (C != 0).
 *
 * Returns 1 if the system has finite focal length (focusing).
 * Returns 0 if the system is afocal (telescope, beam expander).
 *
 * In an afocal system, parallel rays in => parallel rays out,
 * and the transverse magnification is M_T = A.
 */
int go_abcd_is_focusing(ABCDMatrix M)
{
    return (fabs(M.C) > 1e-30) ? 1 : 0;
}
