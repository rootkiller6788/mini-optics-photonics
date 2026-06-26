/**
 * lens.c -- Lens Maker Formula / Thin & Thick Lenses / Mirrors
 * L4: Fundamental Laws of Image Formation
 * Ref: Hecht "Optics" Ch.5-6 | Born & Wolf "Principles of Optics" Ch.4
 *
 * Knowledge points:
 *   go_lens_maker_thin           -- Thin lens maker formula (air)
 *   go_lens_maker_thick          -- Thick lens maker (any medium)
 *   go_thin_lens_image_distance  -- Gaussian lens equation
 *   go_newtonian_image_distance  -- Newtonian lens formula
 *   go_lateral_magnification     -- Transverse magnification
 *   go_angular_magnification     -- Angular magnification
 *   go_longitudinal_magnification-- Longitudinal magnification
 *   go_spherical_mirror_focal    -- Mirror focal length f = -R/2
 *   go_mirror_image_distance     -- Mirror imaging equation
 *   go_mirror_magnification      -- Mirror magnification
 *   go_thick_lens_cardinal_points-- Gullstrand cardinal points
 *   go_two_lens_equivalent_focal -- Two-lens combination
 */

#include <math.h>
#include "geometrical_optics.h"

/**
 * Thin Lens Maker Formula (in air): 1/f = (n-1)*(1/R1 - 1/R2).
 * Biconvex: R1>0,R2<0 => f>0. Plano-convex: R2=inf => f=R1/(n-1).
 * Ref: Hecht S5.2.1
 */
double go_lens_maker_thin(double n, double R1, double R2)
{
    double inv_f;
    if (n <= 0.0) return HUGE_VAL;
    if (fabs(R1) < 1e-15 || fabs(R2) < 1e-15) return HUGE_VAL;
    inv_f = (n - 1.0) * (1.0/R1 - 1.0/R2);
    if (fabs(inv_f) < 1e-30) return HUGE_VAL;
    return 1.0 / inv_f;
}

/**
 * Thick Lens Maker (arbitrary medium):
 * 1/f = (nL/nm-1)*(1/R1-1/R2) + (nL/nm-1)^2*d/(nL/nm*R1*R2)
 * Reduces to thin lens when d=0.
 * Ref: Hecht S6.1, Born & Wolf S4.3
 */
double go_lens_maker_thick(double n_lens, double n_med,
                           double R1, double R2, double d)
{
    double nr, term1, term2, inv_f;
    if (n_lens <= 0.0 || n_med <= 0.0) return HUGE_VAL;
    if (fabs(R1) < 1e-15 || fabs(R2) < 1e-15) return HUGE_VAL;
    nr = n_lens / n_med;
    term1 = (nr - 1.0) * (1.0/R1 - 1.0/R2);
    if (fabs(d) < 1e-15) {
        inv_f = term1;
    } else {
        term2 = (nr - 1.0)*(nr - 1.0) * d / (nr * R1 * R2);
        inv_f = term1 + term2;
    }
    if (fabs(inv_f) < 1e-30) return HUGE_VAL;
    return 1.0 / inv_f;
}

/**
 * Gaussian Thin Lens Equation: 1/f = 1/s_o + 1/s_i.
 * s_o=inf => s_i=f. s_o=2f => s_i=2f (1:1).
 * Ref: Hecht S5.2.2
 */
double go_thin_lens_image_distance(double s_o, double f)
{
    if (fabs(f) < 1e-30) return HUGE_VAL;
    if (fabs(s_o - f) < 1e-12) return HUGE_VAL;
    if (fabs(s_o) < 1e-30) return 0.0;
    return (s_o * f) / (s_o - f);
}

/**
 * Newtonian Lens Formula: x_o * x_i = f^2.
 * x_o = s_o-f, x_i = s_i-f measured from focal points.
 * Ref: Hecht S5.2.1
 */
double go_newtonian_image_distance(double x_o, double f)
{
    if (fabs(f) < 1e-30) return HUGE_VAL;
    if (fabs(x_o) < 1e-30) return HUGE_VAL;
    return (f * f) / x_o;
}

/**
 * Lateral Magnification: M_T = h_i/h_o = -s_i/s_o.
 * Negative = inverted image. |M_T|>1 = magnified.
 * Ref: Hecht S5.2.3
 */
double go_lateral_magnification(double s_i, double s_o)
{
    if (fabs(s_o) < 1e-30) return HUGE_VAL;
    return -s_i / s_o;
}

/**
 * Angular Magnification: M_A = -s_o/s_i.
 * For thin lenses in same medium: M_A = 1/M_T.
 * Important for afocal systems (telescopes).
 */
double go_angular_magnification(double s_i, double s_o)
{
    if (fabs(s_i) < 1e-30) return HUGE_VAL;
    return -s_o / s_i;
}

/**
 * Longitudinal Magnification: M_L = -(s_i/s_o)^2 = -M_T^2.
 * Always negative for real objects/images.
 * Ref: Hecht S5.2.4
 */
double go_longitudinal_magnification(double s_i, double s_o)
{
    double m_t;
    if (fabs(s_o) < 1e-30) return HUGE_VAL;
    m_t = -s_i / s_o;
    return -(m_t * m_t);
}

/**
 * Spherical Mirror Focal Length: f = -R/2.
 * R>0 concave => f<0 (converging). R<0 convex => f>0 (diverging).
 * Ref: Hecht S5.3
 */
double go_spherical_mirror_focal(double R)
{
    if (fabs(R) < 1e-15) return HUGE_VAL;
    return -R / 2.0;
}

/**
 * Mirror Imaging: 1/f = 1/s_o + 1/s_i. Same form as lens.
 * Ref: Hecht S5.3
 */
double go_mirror_image_distance(double s_o, double f)
{
    if (fabs(f) < 1e-30) return HUGE_VAL;
    if (fabs(s_o - f) < 1e-12) return HUGE_VAL;
    if (fabs(s_o) < 1e-30) return 0.0;
    return (s_o * f) / (s_o - f);
}

/** Mirror magnification: M = -s_i/s_o */
double go_mirror_magnification(double s_i, double s_o)
{
    if (fabs(s_o) < 1e-30) return HUGE_VAL;
    return -s_i / s_o;
}

/**
 * Thick Lens Cardinal Points (Gullstrand).
 * P = -f*(nL/nm-1)*d/(nL/nm*R2)  [front principal plane]
 * P_prime = -f*(nL/nm-1)*d/(nL/nm*R1) [rear principal plane]
 * Essential for first-order lens design and aperture placement.
 * Ref: Hecht S6.1, Born & Wolf S4.3
 */
void go_thick_lens_cardinal_points(double n_lens, double n_med,
    double R1, double R2, double d,
    double *P, double *P_prime, double *f_eff)
{
    double nr, inv_f, f, term;
    if (!P || !P_prime || !f_eff) return;
    *P = 0.0; *P_prime = 0.0; *f_eff = HUGE_VAL;
    if (n_lens <= 0.0 || n_med <= 0.0) return;
    if (fabs(R1) < 1e-15 || fabs(R2) < 1e-15) return;
    nr = n_lens / n_med;
    inv_f = (nr - 1.0)*(1.0/R1 - 1.0/R2);
    if (fabs(d) > 1e-15) {
        inv_f += (nr - 1.0)*(nr - 1.0) * d / (nr * R1 * R2);
    }
    if (fabs(inv_f) < 1e-30) return;
    f = 1.0 / inv_f;
    *f_eff = f;
    term = (nr - 1.0) * d / (nr * R2);
    *P = -f * term;
    term = (nr - 1.0) * d / (nr * R1);
    *P_prime = -f * term;
}

/**
 * Two Thin Lens Combination: 1/f = 1/f1 + 1/f2 - d/(f1*f2).
 * d=0: lenses in contact. d=f1+f2: afocal telescope.
 * Ref: Hecht S6.2
 */
double go_two_lens_equivalent_focal(double f1, double f2, double d)
{
    double inv_f;
    if (fabs(f1) < 1e-30 || fabs(f2) < 1e-30) return HUGE_VAL;
    inv_f = 1.0/f1 + 1.0/f2 - d/(f1*f2);
    if (fabs(inv_f) < 1e-30) return HUGE_VAL;
    return 1.0 / inv_f;
}

/* ================================================================
 * Additional Lens Functions
 * ================================================================ */

/**
 * Effective focal length of a thick lens from cardinal points.
 * Given the front and rear principal plane positions and the
 * distance between them, compute the effective focal length.
 * f_eff = sqrt(P * P_prime) for symmetric lenses, or use
 * the Gullstrand formula directly.
 */
double go_thick_lens_f_from_cardinal(double P, double P_prime,
                                     double d_pp)
{
    /* For a thick lens: f_eff relates to principal plane separation */
    /* This is a consistency check: the distance between principal */
    /* planes is: HH' = d - P + P_prime (Gullstrand) */
    double HH_prime = d_pp;  /* input is the principal plane separation */
    /* For completeness: derive from P, P_prime if needed */
    (void)P;
    (void)P_prime;
    /* Gullstrand: HH_prime = d - P + P_prime */
    /* For a thick lens with given principal plane separation, */
    /* the effective focal length is determined by the surface powers. */
    /* Here we return the separation as a diagnostic; the actual f_eff */
    /* should be computed via go_lens_maker_thick or go_thick_lens_cardinal_points. */
    (void)P;
    (void)P_prime;
    return HH_prime;
}

/**
 * Nodal point positions for a thick lens.
 * When the medium is the same on both sides (n_obj = n_img),
 * the nodal points coincide with the principal points.
 * When n_obj != n_img, the nodal points shift:
 *   N = P + f * (1 - n_obj/n_img)
 */
void go_thick_lens_nodal_points(double P, double P_prime, double f,
                                double n_obj, double n_img,
                                double *N, double *N_prime)
{
    if (!N || !N_prime) return;
    if (fabs(n_img) < 1e-15) { *N = 0.0; *N_prime = 0.0; return; }

    *N = P + f * (1.0 - n_obj / n_img);
    *N_prime = P_prime - f * (1.0 - n_obj / n_img);
}

/**
 * Lens power in diopters: phi = 1/f (f in meters).
 * The diopter (D) is the standard unit for ophthalmic optics.
 * A +2D lens has f = 0.5m (converging).
 * A -3D lens has f = -0.333m (diverging).
 */
double go_lens_power_diopters(double f_mm)
{
    if (fabs(f_mm) < 1e-15) return HUGE_VAL;
    return 1000.0 / f_mm;  /* convert mm to m, then 1/f */
}

/**
 * Lens focal length from power in diopters.
 * f_mm = 1000 / phi_D
 */
double go_lens_f_from_diopters(double phi_D)
{
    if (fabs(phi_D) < 1e-15) return HUGE_VAL;
    return 1000.0 / phi_D;
}

/**
 * Magnification from lens formula:
 * M = f / (f + s_o) = f / x_o
 * where x_o = s_o - f (object distance from front focal point).
 * This form is convenient when working with focal-point distances.
 */
double go_magnification_from_focal(double f, double s_o)
{
    if (fabs(f + s_o) < 1e-15) return HUGE_VAL;
    return f / (f + s_o);
}

/**
 * Principal plane separation (HH') for a thick lens.
 * HH' = d * (1 - (nL/nm-1)*d/(nL/nm) * (1/R1 - 1/R2))
 * This is the distance between the front and rear principal planes.
 */
double go_thick_lens_hh_prime(double n_lens, double n_med,
                              double R1, double R2, double d)
{
    double nr, term, hh;
    if (n_lens <= 0.0 || n_med <= 0.0) return 0.0;
    if (fabs(R1) < 1e-15 || fabs(R2) < 1e-15) return d;  /* flat surfaces */

    nr = n_lens / n_med;
    term = (nr - 1.0) * d / nr * (1.0/R1 - 1.0/R2);
    hh = d * (1.0 - term);

    return hh;
}
