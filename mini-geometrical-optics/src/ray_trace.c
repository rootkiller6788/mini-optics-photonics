/**
 * ray_trace.c -- Paraxial Ray Tracing Through Sequential Optical Systems
 * L5: Computational Methods for Lens Design
 * Ref: Smith "Modern Optical Engineering" Ch.10
 *      Kingslake "Lens Design Fundamentals" Ch.4
 *      Welford "Aberrations of Optical Systems" Ch.3
 *
 * Knowledge points:
 *   go_paraxial_trace    -- General paraxial ray trace
 *   go_marginal_ray_trace-- Marginal ray (full aperture, zero field)
 *   go_chief_ray_trace   -- Chief ray (zero height, full field)
 *
 * Paraxial ray tracing is the foundation of first-order optics:
 *   - Marginal ray: determines aperture, power, and focal length
 *   - Chief ray:     determines field of view and pupil positions
 *
 * The standard YNU method iterates through surfaces:
 *   For each surface i:
 *     1. Compute incident height y_i
 *     2. Refract: nu'_i = nu_i - y_i * phi_i
 *        where phi_i = (n'_i - n_i) / R_i is surface power
 *     3. Transfer: y_{i+1} = y_i + nu'_i * t_i / n'_i
 */

#include <math.h>
#include "geometrical_optics.h"

/**
 * General Paraxial Ray Trace (YNU Method).
 *
 * Traces a single paraxial ray through a sequence of optical surfaces.
 *
 * Algorithm (YNU iteration):
 *   Given initial ray (y_0, nu_0) at surface 0:
 *   For i = 0 to n_surf-1:
 *     1. Record height: heights[i] = y_i
 *     2. If i > 0: check aperture constraint: |y_i| <= surfaces[i].aperture
 *     3. Refract: nu_{i+1} = nu_i - y_i * (n_next - n_prev) / R
 *        (for flat: nu_{i+1} = nu_i * n_prev / n_next)
 *     4. Transfer: y_{i+1} = y_i + nu_{i+1} * thickness / n_next
 *
 * Returns: >= 0 on success (number of surfaces traced),
 *          -1 if ray violates aperture constraint.
 *
 * Complexity: O(n_surf), Precision: IEEE double
 */
int go_paraxial_trace(OpticalRay ray_init,
    const OpticalSurface surfaces[], int n_surf,
    double heights[])
{
    double y, nu, n_cur;
    double phi;  /* surface power */
    int i;

    if (!surfaces || !heights || n_surf <= 0) return -2;

    y  = ray_init.y;
    nu = ray_init.nu;
    n_cur = (n_surf > 0) ? surfaces[0].n_prev : 1.0;

    for (i = 0; i < n_surf; i++) {
        /* Record height at this surface */
        heights[i] = y;

        /* Check aperture constraint (skip first surface as entry) */
        if (i > 0 && surfaces[i].aperture > 0.0) {
            if (fabs(y) > surfaces[i].aperture * 1.0001) {
                return -1;  /* ray vignetted */
            }
        }

        /* Refraction at surface i */
        if (surfaces[i].type == SURFACE_FLAT ||
            fabs(surfaces[i].R) > 1e10) {
            /* Flat surface: nu changes by index ratio */
            if (surfaces[i].n_next > 0.0) {
                nu = nu * surfaces[i].n_prev / surfaces[i].n_next;
            }
        } else {
            /* Curved surface: refraction with power */
            phi = (surfaces[i].n_next - surfaces[i].n_prev)
                  / surfaces[i].R;
            nu = nu - y * phi;
        }

        n_cur = surfaces[i].n_next;

        /* Transfer to next surface (or exit) */
        if (i < n_surf - 1 && n_cur > 0.0) {
            y = y + nu * surfaces[i].thickness / n_cur;
        }
    }

    return n_surf;
}

/**
 * Marginal Ray Trace.
 *
 * A marginal ray starts at the axial object point and passes through
 * the edge of the entrance pupil (maximum aperture).
 *
 * Initial conditions:
 *   y = pupil_radius (at the entrance pupil location)
 *   nu = 0 (from axial point, or equivalently nu = -pupil_radius/s_o)
 *
 * The marginal ray determines:
 *   - System focal length: f = -y_entrance / nu_exit
 *   - F-number: f/# = f / (2 * y_entrance)
 *   - Vignetting at each surface
 *
 * Returns: number of surfaces traced, or -1 if vignetted.
 */
int go_marginal_ray_trace(const OpticalSurface surfaces[], int n_surf,
                          double heights[], double pupil_radius)
{
    OpticalRay ray;
    if (!surfaces || !heights || n_surf <= 0) return -2;
    if (pupil_radius <= 0.0) return -3;

    /* Marginal ray: full height at entrance pupil, zero angle */
    ray.y  = pupil_radius;
    ray.nu = 0.0;

    return go_paraxial_trace(ray, surfaces, n_surf, heights);
}

/**
 * Chief Ray Trace.
 *
 * A chief ray starts at the edge of the field of view and passes
 * through the center of the aperture stop (zero height at stop).
 *
 * Initial conditions (at entrance pupil):
 *   y = 0 (passes through pupil center)
 *   nu = n * field_angle (object at infinity)
 *
 * The chief ray determines:
 *   - Image height: h_image = y_final
 *   - Distortion: deviation from paraxial image height
 *   - Pupil aberrations
 *   - Field-dependent aberrations (coma, astigmatism, field curvature)
 *
 * Returns: number of surfaces traced, or -1 if vignetted.
 */
int go_chief_ray_trace(const OpticalSurface surfaces[], int n_surf,
                       double heights[], double field_angle)
{
    OpticalRay ray;
    double n_entry;

    if (!surfaces || !heights || n_surf <= 0) return -2;
    if (field_angle < 0.0 || field_angle > M_PI_2) return -3;

    n_entry = surfaces[0].n_prev;
    if (n_entry <= 0.0) n_entry = 1.0;

    /* Chief ray: zero height at entrance pupil, angle = field angle */
    ray.y  = 0.0;
    ray.nu = n_entry * sin(field_angle);

    return go_paraxial_trace(ray, surfaces, n_surf, heights);
}

/* ================================================================
 * Finite Conjugate Ray Trace
 *
 * Traces a ray from a finite object point to the image plane.
 * Unlike the standard paraxial trace which stops at the last
 * surface, this continues to the paraxial image plane and
 * returns the image distance.
 *
 * The image distance is found by solving for the axial point
 * where the marginal ray crosses the axis (y=0).
 *
 * Returns: >= 0 on success, < 0 on error.
 * ================================================================ */
int go_finite_conjugate_trace(OpticalRay ray_init,
    const OpticalSurface surfaces[], int n_surf,
    double heights[], double *image_distance)
{
    double y_last, nu_last, n_last;
    int status;

    if (!image_distance) return -2;

    status = go_paraxial_trace(ray_init, surfaces, n_surf, heights);
    if (status < 0) return status;

    /* After the last surface, find where the ray crosses the axis */
    y_last  = heights[n_surf - 1];
    n_last  = surfaces[n_surf - 1].n_next;
    nu_last = ray_init.nu;  /* approximate: need actual exit nu */

    /* Better approach: compute exit nu from last refraction */
    {
        double phi, y_before = (n_surf > 1) ? heights[n_surf - 2] : ray_init.y;
        const OpticalSurface *last = &surfaces[n_surf - 1];

        /* Compute nu after last surface */
        if (last->type == SURFACE_FLAT || fabs(last->R) > 1e10) {
            nu_last = ray_init.nu * last->n_prev / last->n_next;
        } else {
            phi = (last->n_next - last->n_prev) / last->R;
            nu_last = ray_init.nu - y_before * phi;
        }
    }

    if (fabs(nu_last) < 1e-15) {
        *image_distance = HUGE_VAL;  /* collimated output */
    } else {
        *image_distance = -y_last * n_last / nu_last;
    }

    return n_surf;
}

/* ================================================================
 * Reverse Ray Trace
 *
 * Traces rays backwards from image to object space.
 * Useful for:
 *   - Ghost image analysis (reflections off lens surfaces)
 *   - Stray light analysis
 *   - Illumination system design (reverse from detector to source)
 *
 * The surfaces are traversed in reverse order, with n_prev and
 * n_next swapped.
 *
 * Returns: number of surfaces traced, or < 0 on error.
 * ================================================================ */
int go_reverse_ray_trace(OpticalRay ray_image,
    const OpticalSurface surfaces[], int n_surf,
    double heights[])
{
    OpticalRay ray;
    double y, nu, n_cur;
    int i;

    if (!surfaces || !heights || n_surf <= 0) return -2;

    /* Start from the image side (after last surface) */
    y  = ray_image.y;
    nu = ray_image.nu;
    n_cur = surfaces[n_surf - 1].n_next;

    for (i = n_surf - 1; i >= 0; i--) {
        /* Record height at this surface (from image side) */
        heights[i] = y;

        /* Transfer backwards through the medium before this surface */
        if (n_cur > 0.0) {
            y = y - nu * surfaces[i].thickness / n_cur;
        }

        n_cur = surfaces[i].n_prev;

        /* Reverse refraction: swap prev/next indices */
        if (surfaces[i].type == SURFACE_FLAT ||
            fabs(surfaces[i].R) > 1e10) {
            if (surfaces[i].n_prev > 0.0) {
                nu = nu * surfaces[i].n_next / surfaces[i].n_prev;
            }
        } else {
            double phi;
            phi = (surfaces[i].n_prev - surfaces[i].n_next)
                  / surfaces[i].R;
            nu = nu - y * phi;
        }
    }

    return n_surf;
}

/* ================================================================
 * Skew Ray Trace (3D)
 *
 * Traces a skew ray (not in meridional plane) through a rotationally
 * symmetric system. The ray is specified by:
 *   - y, x: initial coordinates in the entrance pupil plane
 *   - dy, dx: direction tangents
 *
 * For rotationally symmetric systems, skew ray tracing requires
 * computing the ray-surface intersection in 3D:
 *
 *   z_intersect ~ (x^2 + y^2) / (R + sqrt(R^2 - (x^2 + y^2)))
 *
 * and applying Snell law in 3D.
 *
 * This is a simplified paraxial skew trace that ignores the
 * non-paraxial intersection geometry (valid for small apertures).
 *
 * Returns: >= 0 on success, < 0 on error.
 * ================================================================ */
int go_skew_ray_trace(double x0, double y0, double dx0, double dy0,
    const OpticalSurface surfaces[], int n_surf,
    double x_heights[], double y_heights[])
{
    double x, y, dx, dy;
    double n_cur;
    int i;

    if (!surfaces || !x_heights || !y_heights || n_surf <= 0) return -2;

    x  = x0;   y  = y0;
    dx = dx0;  dy = dy0;
    n_cur = (n_surf > 0) ? surfaces[0].n_prev : 1.0;

    for (i = 0; i < n_surf; i++) {
        x_heights[i] = x;
        y_heights[i] = y;

        /* Refraction (paraxial in x and y independently) */
        if (surfaces[i].type != SURFACE_FLAT &&
            fabs(surfaces[i].R) < 1e10) {
            double phi = (surfaces[i].n_next - surfaces[i].n_prev)
                         / surfaces[i].R;
            dx = dx - x * phi;
            dy = dy - y * phi;
        } else {
            if (surfaces[i].n_next > 0.0) {
                dx = dx * surfaces[i].n_prev / surfaces[i].n_next;
                dy = dy * surfaces[i].n_prev / surfaces[i].n_next;
            }
        }

        n_cur = surfaces[i].n_next;

        /* Transfer */
        if (i < n_surf - 1 && n_cur > 0.0) {
            x = x + dx * surfaces[i].thickness / n_cur;
            y = y + dy * surfaces[i].thickness / n_cur;
        }
    }

    return n_surf;
}
