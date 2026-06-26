/**
 * coherence.c - Temporal and spatial coherence
 *
 * L1 Definitions: Coherence time (tau_c), coherence length (l_c),
 *   spectral linewidth (Delta nu), complex degree of coherence (gamma_12),
 *   fringe visibility (V), Wiener-Khinchin theorem
 * L2 Core Concepts: Temporal coherence (longitudinal), spatial coherence
 *   (transverse), partial coherence, van Cittert-Zernike theorem
 * L8 Advanced Topics: Partial coherence theory, propagation of mutual
 *   coherence function, stellar interferometry
 *
 * Reference:
 *   Mandel & Wolf "Optical Coherence and Quantum Optics" Ch.4-5
 *   Born & Wolf "Principles of Optics" 7th ed., Ch.10
 *   Hecht "Optics" 5th ed., Ch.12 - Coherence
 *   van Cittert (1934), Zernike (1938)
 *   Wiener (1930), Khinchin (1934)
 */

#include "wave_optics.h"
#include <math.h>
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================
 * temporal_coherence_length - l_c = c * tau_c = c / Delta nu
 *
 * Coherence length is the propagation distance over which the
 * wave maintains a predictable phase relationship.
 *
 * For a broadband source (white light):  l_c ~ 1-3 microns
 * For a stabilized He-Ne laser:          l_c ~ 10-100 meters
 *
 * @complexity O(1)
 * ============================================================ */
double temporal_coherence_length(double c, double delta_nu)
{
    if (delta_nu <= 0.0) return INFINITY;  /* Perfectly monochromatic */
    return c / delta_nu;
}

/* ============================================================
 * coherence_length_from_bandwidth - l_c approx lambda^2 / Delta lambda
 *
 * Derived from l_c = c / Delta nu and nu = c / lambda:
 *   Delta nu = c Delta lambda / lambda^2
 *   l_c = lambda^2 / Delta lambda
 *
 * Valid for Delta lambda << lambda (narrow bandwidth).
 *
 * Example: lambda = 500 nm, Delta lambda = 1 nm => l_c approx 250 microns
 *
 * @complexity O(1)
 * ============================================================ */
double coherence_length_from_bandwidth(double lambda, double delta_lambda)
{
    if (delta_lambda <= 0.0 || lambda <= 0.0) return INFINITY;
    return (lambda * lambda) / delta_lambda;
}

/* ============================================================
 * spatial_coherence_width - Transverse coherence width
 *
 * @math l_s approx lambda R / D
 *
 * For an incoherent source of size D at distance R, the spatial
 * coherence width l_s is the maximum transverse separation over
 * which two points in the observation plane maintain correlation.
 *
 * This is a direct consequence of the van Cittert-Zernike theorem:
 * the mutual coherence function equals the Fourier transform of
 * the source intensity distribution.
 *
 * Example: Sun (D = 1.39e9 m, R = 1.5e11 m, lambda = 550 nm)
 *          => l_s approx 0.06 mm (stellar interferometry is hard!)
 *
 * Reference: Mandel & Wolf sec4.4, Hecht sec12.2
 *
 * @complexity O(1)
 * ============================================================ */
double spatial_coherence_width(double lambda, double R, double D)
{
    if (D <= 0.0 || R <= 0.0) return INFINITY;
    return lambda * R / D;
}

/* ============================================================
 * fringe_visibility_from_coherence - Visibility from degree of coherence
 *
 * @math V = 2 sqrt(I1 I2) |gamma_12| / (I1 + I2)
 *
 * For equal intensities (I1 = I2): V = |gamma_12|
 *
 * |gamma_12| = 1: fully coherent (V = 1 for equal intensities)
 * |gamma_12| = 0: incoherent (no fringes)
 * 0 < |gamma_12| < 1: partially coherent
 *
 * @complexity O(1)
 * ============================================================ */
double fringe_visibility_from_coherence(double gamma, double I1, double I2)
{
    if (gamma < 0.0) gamma = 0.0;
    if (gamma > 1.0) gamma = 1.0;
    double denom = I1 + I2;
    if (denom <= 0.0) return 0.0;
    return 2.0 * gamma * sqrt(I1 * I2) / denom;
}

/* ============================================================
 * coherence_time_from_linewidth - tau_c approx 1 / Delta nu
 *
 * Fourier-transform relationship between time and frequency domains.
 * A broader spectrum => shorter coherence time.
 *
 * Exact relationship depends on spectral profile:
 *   Gaussian: tau_c * Delta nu = sqrt(2 ln 2) / pi approx 0.664
 *   Lorentzian: tau_c * Delta nu = 1 / pi approx 0.318
 *
 * @complexity O(1)
 * ============================================================ */
double coherence_time_from_linewidth(double delta_nu)
{
    if (delta_nu <= 0.0) return INFINITY;
    return 1.0 / delta_nu;
}

/* ============================================================
 * self_coherence_lorentzian - Self-coherence for Lorentzian lineshape
 *
 * Lorentzian (natural broadening, collision broadening):
 *   Gamma(tau) = I0 exp(-|tau| / tau_c)
 *
 * Corresponding spectral profile (Fourier transform, Wiener-Khinchin):
 *   S(omega) = I0 (1/pi) (1/tau_c) / [(omega - omega_0)^2 + (1/tau_c)^2]
 *
 * The Lorentzian has heavy tails (falls off as 1/omega^2).
 *
 * @complexity O(1)
 * ============================================================ */
double self_coherence_lorentzian(double tau, double tau_c, double I0)
{
    if (tau_c <= 0.0) return (fabs(tau) < 1e-15) ? I0 : 0.0;
    return I0 * exp(-fabs(tau) / tau_c);
}

/* ============================================================
 * self_coherence_gaussian - Self-coherence for Gaussian lineshape
 *
 * Gaussian (Doppler broadening, inhomogeneous):
 *   Gamma(tau) = I0 exp[-(tau / tau_c)^2]
 *
 * Corresponding spectral profile:
 *   S(omega) = I0 (tau_c/sqrt(pi)) exp[-(omega - omega_0)^2 tau_c^2 / 4]
 *
 * The Gaussian falls off much faster than Lorentzian in the wings.
 *
 * @complexity O(1)
 * ============================================================ */
double self_coherence_gaussian(double tau, double tau_c, double I0)
{
    if (tau_c <= 0.0) return (fabs(tau) < 1e-15) ? I0 : 0.0;
    double ratio = tau / tau_c;
    return I0 * exp(-ratio * ratio);
}

/* ============================================================
 * van_cittert_zernike_uniform - Mutual coherence from uniform circular source
 *
 * For a uniform, spatially incoherent circular source of diameter D,
 * the complex degree of coherence in the far field is:
 *
 * @math gamma(d) = 2 J1(pi D d / (lambda z)) / (pi D d / (lambda z))
 *
 * where d is the lateral separation in the observation plane.
 *
 * This is the same mathematical form as the Airy pattern (Fraunhofer
 * diffraction of a circular aperture) -- a manifestation of the
 * reciprocity between source coherence and diffraction.
 *
 * The source_intensity array can represent a more general 1D source
 * profile for numerical computation of gamma_12.
 *
 * Reference: Mandel & Wolf sec4.4.3, Born & Wolf sec10.4.2
 *
 * @complexity O(Ns * Ng)
 * ============================================================ */
void van_cittert_zernike_uniform(const double *source, int Ns,
                                  double lambda, double z,
                                  double *gamma_out, int Ng)
{
    if (!source || !gamma_out || Ns <= 0 || Ng <= 0 || lambda <= 0.0 || z <= 0.0)
        return;

    /* For a 1D source distribution I(xi), the mutual coherence at separation
     * Delta x is the Fourier transform of I(xi) evaluated at spatial frequency
     * fx = Delta x / (lambda z).
     */
    for (int ig = 0; ig < Ng; ig++) {
        /* Assume equally spaced observation points at separation d */
        double d = (double)ig;  /* Separation in arbitrary units */
        double fx = d / (lambda * z);

        /* Compute Fourier transform of source: gamma(fx) = FT{I(xi)} */
        double complex ft = 0.0;
        double norm = 0.0;
        for (int is = 0; is < Ns; is++) {
            double xi = (double)(is - Ns/2);
            double phase = -2.0 * M_PI * fx * xi;
            ft += source[is] * cexp(I * phase);
            norm += source[is];
        }
        if (norm > 0.0) ft /= norm;
        gamma_out[ig] = cabs(ft);
    }
}
