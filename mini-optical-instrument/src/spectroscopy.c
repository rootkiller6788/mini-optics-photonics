/**
 * @file spectroscopy.c
 * @brief Spectrometer optics: diffraction gratings, prisms, resolving power,
 *        blaze condition, echelle gratings.
 * Covers L1, L4, L6, L7. Reference: Hecht Ch.10, Born & Wolf Ch.8.
 * Course: MIT 8.07, Stanford PHYSICS 230.
 *
 * L7 Applications: Spectroscopic instruments used in NASA missions (Hubble STIS,
 * JWST NIRSpec), GPS satellite atomic clock calibration, and Mars rover
 * (Perseverance SuperCam/SHERLOC) remote spectroscopy.
 */

#include "spectroscopy.h"
#include <stdlib.h>
#include <float.h>

double oi_grating_equation(double wavelength, double d, int m, double alpha)
{
    if (d <= 0.0 || wavelength <= 0.0) return -1.0;
    double sin_beta = (m * wavelength) / d - sin(alpha);
    if (fabs(sin_beta) > 1.0) return (0.0/0.0);
    return asin(sin_beta);
}

double oi_grating_littrow_wavelength(double d, int m, double blaze_angle)
{
    if (d <= 0.0 || m == 0) return -1.0;
    return 2.0 * d * sin(blaze_angle) / (double)m;
}

double oi_grating_angular_dispersion(double d, int m, double beta)
{
    if (d <= 0.0) return -1.0;
    double cos_beta = cos(beta);
    if (fabs(cos_beta) < 1e-15) return (0.0/0.0);
    return (double)m / (d * cos_beta);
}

double oi_grating_linear_dispersion(double d, int m, double beta, double f)
{
    if (d <= 0.0 || f <= 0.0) return -1.0;
    return f * oi_grating_angular_dispersion(d, m, beta);
}

double oi_grating_reciprocal_dispersion(double d, int m, double beta, double f)
{
    double lin_disp = oi_grating_linear_dispersion(d, m, beta, f);
    if (lin_disp <= 0.0) return -1.0;
    return 1.0 / lin_disp;
}

double oi_grating_free_spectral_range(double lambda, int m)
{
    if (lambda <= 0.0 || m == 0) return -1.0;
    return lambda / (double)((m > 0) ? m : -m);
}

double oi_grating_resolving_power(const OIGrating *grating)
{
    if (!grating || grating->groove_spacing <= 0.0) return -1.0;
    double N = grating->width / grating->groove_spacing;
    return grating->diffraction_order * N;
}

double oi_prism_resolving_power(const OIPrism *prism)
{
    if (!prism) return -1.0;
    return prism->base_length * fabs(prism->dispersion);
}

double oi_spectrometer_resolving_power_fp(double lambda, double F,
                                           double d, double n)
{
    if (lambda <= 0.0 || d <= 0.0) return -1.0;
    double m = 2.0 * n * d / lambda;
    return m * F;
}

double oi_spectrometer_total_resolution(const OIGrating *grating,
                                         const OISpectrometer *spec)
{
    if (!grating || !spec) return -1.0;
    double dlam_slit = oi_spectrometer_slit_resolution(grating, spec);
    double dlam_pixel = oi_spectrometer_pixel_resolution(grating, spec);
    double R = oi_grating_resolving_power(grating);
    double dlam_grating = (R > 0) ? spec->wavelength_center / R : 0.0;
    return sqrt(dlam_slit*dlam_slit + dlam_pixel*dlam_pixel + dlam_grating*dlam_grating);
}

double oi_spectrometer_slit_resolution(const OIGrating *grating,
                                        const OISpectrometer *spec)
{
    if (!grating || !spec) return -1.0;
    double recip = oi_grating_reciprocal_dispersion(
        grating->groove_spacing, grating->diffraction_order,
        oi_grating_equation(spec->wavelength_center, grating->groove_spacing,
                            grating->diffraction_order, 0.0), spec->focal_length);
    if (recip < 0.0) return -1.0;
    return spec->slit_width * recip;
}

double oi_spectrometer_pixel_resolution(const OIGrating *grating,
                                         const OISpectrometer *spec)
{
    if (!grating || !spec) return -1.0;
    double recip = oi_grating_reciprocal_dispersion(
        grating->groove_spacing, grating->diffraction_order,
        oi_grating_equation(spec->wavelength_center, grating->groove_spacing,
                            grating->diffraction_order, 0.0), spec->focal_length);
    if (recip < 0.0) return -1.0;
    return spec->detector_pixel_size * recip;
}

double oi_blaze_wavelength(double d, double theta_b, int m)
{
    if (d <= 0.0 || m == 0) return -1.0;
    return 2.0 * d * sin(theta_b) / (double)m;
}

double oi_grating_efficiency_scalar(double lambda, double lambda_b)
{
    if (lambda <= 0.0 || lambda_b <= 0.0) return -1.0;
    double x = M_PI * (lambda_b / lambda - 1.0);
    if (fabs(x) < 1e-10) return 1.0;
    double sx = sin(x);
    return sx * sx / (x * x);
}

double oi_blaze_angle_optimum(double lambda, double d, int m)
{
    if (d <= 0.0 || m == 0) return -1.0;
    double arg = (double)m * lambda / (2.0 * d);
    if (fabs(arg) > 1.0) return -1.0;
    return asin(arg);
}

double oi_echelle_fsr_hz(double d, double theta_b, int m, double lambda)
{
    (void)theta_b;
    if (d <= 0.0 || lambda <= 0.0) return -1.0;
    double nu = 2.99792458e8 / lambda;
    return nu / (double)m;
}

double oi_echelle_cross_dispersion_angle(double echelle_blaze,
                                          double cross_d, int m, double lambda)
{
    double beta = oi_grating_littrow_wavelength(
        1.0/cross_d, 1, echelle_blaze);
    (void)m; (void)lambda;
    return beta;
}

double oi_prism_minimum_deviation(double A, double n)
{
    if (A <= 0.0 || A >= M_PI || n <= 0.0) return -1.0;
    return 2.0 * asin(n * sin(A / 2.0)) - A;
}

double oi_prism_angular_dispersion(double A, double n, double dndlambda)
{
    if (A <= 0.0 || A >= M_PI) return -1.0;
    double delta_min = oi_prism_minimum_deviation(A, n);
    double denom = cos((A + delta_min) / 2.0);
    if (fabs(denom) < 1e-15) return (0.0/0.0);
    return sin(A) / denom * dndlambda;
}

double oi_prism_base_length_for_resolution(double R, double dndlambda)
{
    if (dndlambda == 0.0 || R <= 0.0) return -1.0;
    return R / fabs(dndlambda);
}

double oi_wavelength_to_wavenumber(double lambda_m)
{
    if (lambda_m <= 0.0) return -1.0;
    return 1.0 / (lambda_m * 100.0);
}

double oi_wavenumber_to_wavelength(double nu_cm1)
{
    if (nu_cm1 <= 0.0) return -1.0;
    return 1.0 / (nu_cm1 * 100.0);
}

double oi_wavelength_to_frequency(double lambda_m)
{
    if (lambda_m <= 0.0) return -1.0;
    return 2.99792458e8 / lambda_m;
}

double oi_frequency_to_wavelength(double nu_hz)
{
    if (nu_hz <= 0.0) return -1.0;
    return 2.99792458e8 / nu_hz;
}

double oi_photon_energy_wavelength(double lambda_m)
{
    if (lambda_m <= 0.0) return -1.0;
    return 6.62607015e-34 * 2.99792458e8 / lambda_m;
}

double oi_photon_energy_ev_from_nm(double lambda_nm)
{
    if (lambda_nm <= 0.0) return -1.0;
    return 1240.0 / lambda_nm;
}
