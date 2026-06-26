/**
 * aperture.c -- Apertures / NA / Resolution / Depth of Field
 * L2: Core Concepts -- Light collection and diffraction
 * L5: Computational Methods -- Image quality metrics
 * Ref: Hecht "Optics" S5.3.3, S10.2 | Born & Wolf S8.6
 *      Goodman "Introduction to Fourier Optics" Ch.6
 *
 * Knowledge points:
 *   go_f_number                  -- F-number definition
 *   go_numerical_aperture        -- NA definition
 *   go_na_from_fnumber           -- NA from f/# (air, inf conj)
 *   go_fnumber_from_na           -- f/# from NA
 *   go_acceptance_angle          -- Fiber acceptance angle
 *   go_depth_of_field_near       -- Near DOF limit
 *   go_depth_of_field_far        -- Far DOF limit
 *   go_depth_of_focus            -- Image-space focus tolerance
 *   go_hyperfocal_distance       -- Hyperfocal distance
 *   go_rayleigh_criterion_angle  -- Angular resolution
 *   go_rayleigh_criterion_line   -- Linear resolution
 *   go_airy_disk_radius          -- Airy disk radius
 *   go_mtf_diffraction_limited   -- Diffraction MTF
 *   go_strehl_ratio              -- Strehl ratio
 *   go_spot_rms_radius           -- Spot RMS radius
 */

#include <math.h>
#include "geometrical_optics.h"

/* F-number: f/# = f/D. Each stop is sqrt(2) factor. Ref: Hecht S5.3.3 */
double go_f_number(double f, double D)
{
    if (D <= 0.0) return HUGE_VAL;
    return f / D;
}

/* Numerical Aperture: NA = n*sin(theta). Ref: Hecht S5.3.3 */
double go_numerical_aperture(double n, double theta)
{
    if (n <= 0.0) return 0.0;
    if (theta < 0.0 || theta > M_PI_2) return 0.0;
    return n * sin(theta);
}

/* NA from f/# (air, obj at inf): NA = sin(atan(1/(2*f/#))) */
double go_na_from_fnumber(double f_number)
{
    if (f_number <= 0.0) return 0.0;
    return sin(atan(1.0 / (2.0 * f_number)));
}

/* f/# from NA (air, obj at inf): f/# = 1/(2*tan(asin(NA))) */
double go_fnumber_from_na(double NA)
{
    if (NA <= 0.0 || NA >= 1.0) return HUGE_VAL;
    return 1.0 / (2.0 * tan(asin(NA)));
}

/* Acceptance angle for fiber: th_accept = asin(NA/n_med).
 * MMF NA=0.22 => th=12.7deg; SMF NA=0.12 => th=6.9deg */
double go_acceptance_angle(double NA, double n_medium)
{
    double ratio;
    if (n_medium <= 0.0) return -1.0;
    ratio = NA / n_medium;
    if (ratio > 1.0) return -1.0;
    return asin(ratio);
}

/* DOF near limit: D_n = s*f^2/(f^2+N*c*(s-f)).
 * CoC: full-frame ~0.029mm, APS-C ~0.019mm.
 * Ref: Kingslake S9.2 */
double go_depth_of_field_near(double s, double f, double N, double c)
{
    double denom;
    if (s <= 0.0 || N <= 0.0 || c <= 0.0) return -1.0;
    denom = f*f + N * c * (s - f);
    if (denom <= 0.0) return HUGE_VAL;
    return s * f * f / denom;
}

/* DOF far limit: D_f = s*f^2/(f^2-N*c*(s-f)).
 * Returns HUGE_VAL when focus is beyond hyperfocal. */
double go_depth_of_field_far(double s, double f, double N, double c)
{
    double denom;
    if (s <= 0.0 || N <= 0.0 || c <= 0.0) return -1.0;
    denom = f*f - N * c * (s - f);
    if (denom <= 0.0) return HUGE_VAL;
    return s * f * f / denom;
}

/* Depth of focus: delta = +/-2*N*c*(1+|M|).
 * Distant obj: +/-2*N*c; 1:1 macro: +/-4*N*c */
double go_depth_of_focus(double N, double c, double M)
{
    if (N <= 0.0 || c <= 0.0) return -1.0;
    return 2.0 * N * c * (1.0 + fabs(M));
}

/* Hyperfocal distance: H = f^2/(N*c).
 * Example: 50mm f/8 on 35mm => H=10.8m; focus here => D_f=inf */
double go_hyperfocal_distance(double f, double N, double c)
{
    if (N <= 0.0 || c <= 0.0) return HUGE_VAL;
    return (f * f) / (N * c);
}

/* Rayleigh angular resolution: dth = 1.22*lambda/D.
 * Hubble D=2.4m => 0.058 arcsec. Eye D=5mm => 28 arcsec. */
double go_rayleigh_criterion_angle(double lambda, double D)
{
    if (lambda <= 0.0 || D <= 0.0) return -1.0;
    return 1.22 * lambda / D;
}

/* Rayleigh linear resolution: dx = 1.22*lambda*f/#.
 * At f/8 lambda=550nm => dx=5.4um (pixel-size limit) */
double go_rayleigh_criterion_line(double lambda, double f_number)
{
    if (lambda <= 0.0 || f_number <= 0.0) return -1.0;
    return 1.22 * lambda * f_number;
}

/* Airy disk radius (first dark ring): r = 1.22*lambda*f/#.
 * Contains ~84% of total power. */
double go_airy_disk_radius(double lambda, double f_number)
{
    if (lambda <= 0.0 || f_number <= 0.0) return -1.0;
    return 1.22 * lambda * f_number;
}

/* Diffraction-limited MTF.
 * MTF(nu) = 2/pi*(acos(nu/nu_c)-(nu/nu_c)*sqrt(1-(nu/nu_c)^2))
 * nu_c = 1/(lambda*f/#) = cutoff frequency.
 * At nu_c/2: MTF=0.39; At nu_c: MTF=0.
 * Ref: Goodman Ch.6 */
double go_mtf_diffraction_limited(double nu, double lambda,
                                  double f_number)
{
    double nu_c, ratio;
    if (nu < 0.0 || lambda <= 0.0 || f_number <= 0.0) return -1.0;
    nu_c = 1.0 / (lambda * f_number);
    if (nu >= nu_c) return 0.0;
    if (nu <= 0.0) return 1.0;
    ratio = nu / nu_c;
    return (2.0 / M_PI) * (acos(ratio) - ratio * sqrt(1.0 - ratio*ratio));
}

/* Strehl ratio (Marechal approx): S = exp(-(2*pi*sigma)^2).
 * sigma = RMS wavefront error in waves.
 * S>0.8 => diffraction-limited (sigma < lambda/14).
 * S=1: perfect; S=0.37: Rayleigh quarter-wave.
 * Ref: Born & Wolf S9.3 */
double go_strehl_ratio(double rms_wavefront_error)
{
    double arg;
    if (rms_wavefront_error < 0.0) return -1.0;
    if (rms_wavefront_error > 1.0) return 0.0;
    arg = -pow(2.0 * M_PI * rms_wavefront_error, 2.0);
    return exp(arg);
}

/* Spot RMS radius (spherical aberration model).
 * RMS ~ a*h^3*f/#/4.
 * a = spherical coefficient, h = normalized height, f/# = F-number.
 * Ref: Welford S7.2 */
double go_spot_rms_radius(double spherical_coeff, double h_max,
                          double f_number)
{
    if (h_max < 0.0 || h_max > 1.0) return -1.0;
    if (f_number <= 0.0) return -1.0;
    return fabs(spherical_coeff) * pow(h_max, 3.0) * f_number / 4.0;
}

/* ================================================================
 * Additional Aperture Functions
 * ================================================================ */

/**
 * Entrance Pupil Diameter from f/# and focal length.
 * D = f / (f/#)
 * Useful for determining physical aperture size requirements.
 */
double go_entrance_pupil_diameter(double f, double f_number)
{
    if (f_number <= 0.0) return HUGE_VAL;
    return f / f_number;
}

/**
 * f/# from entrance pupil diameter (alternate definition).
 * Working f-number for finite conjugates:
 *   f/#_w = (1 + |M|) * f/#_inf
 * where M is magnification and f/#_inf is the infinite-conjugate f/#.
 * Returns the working f-number.
 */
double go_working_fnumber(double f_number_inf, double magnification)
{
    if (f_number_inf <= 0.0) return HUGE_VAL;
    return f_number_inf * (1.0 + fabs(magnification));
}

/**
 * Effective f/# for a lens used at finite conjugates.
 * f/#_eff = (s_i / D) = f/#_inf * (1 + |M|/p)
 * where p is the pupil magnification (typically ~1).
 */
double go_effective_fnumber(double f, double D, double s_i)
{
    if (D <= 0.0 || s_i <= 0.0) return HUGE_VAL;
    return s_i / D;
}

/**
 * Optical invariant (Lagrange invariant / etendue).
 * H = n * h * tan(omega) ~ n * h * omega (paraxial)
 * Conserved through any lossless optical system.
 * Determines the throughput (light gathering * field of view product).
 * Units: mm (same as y*n*u product).
 */
double go_optical_invariant(double n, double h, double omega)
{
    return n * h * tan(omega);
}

/**
 * Diffraction-limited spot diameter (full width at half maximum, FWHM).
 * For a circular aperture: FWHM ~ 1.03 * lambda * f/#
 * Compare with Airy disk radius: 1.22 * lambda * f/#
 * FWHM is about 84% of the Airy disk radius.
 */
double go_diffraction_fwhm(double lambda, double f_number)
{
    if (lambda <= 0.0 || f_number <= 0.0) return -1.0;
    return 1.03 * lambda * f_number;
}

/**
 * Modulation Transfer Function at specific frequency for defocused system.
 * MTF_defocus(nu) = MTF_diff(nu) * |sinc(pi * delta_z * lambda * nu^2)|
 * where delta_z is defocus distance, lambda is wavelength, nu is spatial freq.
 * This is an approximation valid for small defocus.
 */
double go_mtf_defocused(double nu, double lambda, double f_number,
                        double defocus_mm)
{
    double mtf_diff, defocus_arg, defocus_mtf;
    mtf_diff = go_mtf_diffraction_limited(nu, lambda, f_number);
    if (mtf_diff <= 0.0) return 0.0;

    /* Hopkins defocus factor: W20 = defocus / (2 * lambda * (f/#)^2) */
    /* Simplified: MTF_def = MTF_diff * |sinc(pi*W20*nu/nu_c)| */
    if (f_number <= 0.0) return mtf_diff;

    defocus_arg = M_PI * defocus_mm * nu * nu / (lambda * f_number * f_number);
    if (fabs(defocus_arg) < 1e-15) {
        defocus_mtf = 1.0;
    } else {
        defocus_mtf = fabs(sin(defocus_arg) / defocus_arg);
    }

    return mtf_diff * defocus_mtf;
}

/**
 * Pixel size required to sample at Nyquist frequency.
 * pixel = 1/(2 * nu_c) = lambda * f/# / 2
 * To avoid aliasing, the pixel pitch should be <= this value.
 * Example: f/8, lambda=550nm => pixel <= 2.2 um
 */
double go_nyquist_pixel_size(double lambda, double f_number)
{
    if (lambda <= 0.0 || f_number <= 0.0) return -1.0;
    return lambda * f_number / 2.0;
}

/**
 * Image plane irradiance (relative to object radiance).
 * E = pi * L * T / (4 * (f/#)^2 * (1+|M|)^2)  [incoherent]
 * where L = object radiance, T = lens transmission.
 * This is the camera equation for exposure calculation.
 * Returns relative irradiance (normalized by pi*L*T).
 */
double go_image_irradiance_relative(double f_number, double magnification)
{
    double denom;
    if (f_number <= 0.0) return HUGE_VAL;
    denom = 4.0 * f_number * f_number
            * (1.0 + fabs(magnification)) * (1.0 + fabs(magnification));
    return 1.0 / denom;
}

/**
 * Vignetting factor at a given field angle.
 * For simple lens systems, natural vignetting follows a cos^4 law:
 *   I(omega) / I(0) = cos^4(omega) * (1 - vignetting_factor)
 * This function returns cos^4 falloff (the geometric component).
 * Mechanical vignetting further reduces this.
 */
double go_cos4_falloff(double omega)
{
    double cos_om = cos(omega);
    return cos_om * cos_om * cos_om * cos_om;
}

/**
 * Total track length of a simple lens system.
 * TTL = s_o + s_i (object to image distance).
 * Minimized at 4f (s_o = s_i = 2f) for a thin lens.
 */
double go_total_track(double s_o, double s_i)
{
    return s_o + s_i;
}

/**
 * Minimum total track for a given magnification and focal length.
 * TTL_min = f * (2 + |M| + 1/|M|) for thin lens.
 * Derived from solving d(TTL)/ds_o = 0 with M = -s_i/s_o.
 */
double go_minimum_total_track(double f, double M)
{
    if (fabs(f) < 1e-30) return HUGE_VAL;
    if (fabs(M) < 1e-15) return HUGE_VAL;  /* infinite object */
    return f * (2.0 + fabs(M) + 1.0/fabs(M));
}
