/**
 * fourier_optics.c - Fourier optics and imaging
 *
 * L1 Definitions: Spatial frequency (f_x, f_y), angular spectrum,
 *   coherent transfer function (CTF), optical transfer function (OTF),
 *   modulation transfer function (MTF), phase transfer function (PTF)
 * L2 Core Concepts: Angular spectrum representation, Fourier transforming
 *   property of lenses, coherent vs incoherent imaging, spatial filtering
 * L3 Mathematical Structures: 2D Fourier transforms, convolution,
 *   autocorrelation of pupil function, pupil-plane filtering
 * L5 Computational Methods: Discrete Fourier transform (DFT), angular
 *   spectrum propagation method
 *
 * Reference:
 *   Goodman "Introduction to Fourier Optics" 4th ed., Ch.3-7
 *   Born & Wolf "Principles of Optics" 7th ed., Ch.8-9
 *   Hecht "Optics" 5th ed., Ch.11 - Fourier Optics
 *   Abbe (1873) - Theory of the Microscope
 *   Duffieux (1946) - L'integrale de Fourier et ses applications a l'optique
 */

#include "wave_optics.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================
 * fourier_transform_1d - Discrete 1D Fourier transform (naive O(N^2))
 *
 * @math F[k] = sum_{n=0}^{N-1} f[n] exp(-2 pi i k n / N)
 *
 * This is the DFT as defined in signal processing, with normalization
 * such that the DC component F[0] = sum f[n].
 *
 * For pedagogical clarity, we use the O(N^2) algorithm. In production
 * code, FFT (O(N log N)) should be used.
 *
 * The Fourier transform is the fundamental operation of Fourier optics:
 * - The Fraunhofer diffraction pattern IS the Fourier transform of the aperture
 * - A lens performs a Fourier transform from front focal plane to back focal plane
 *
 * Reference: Bracewell "The Fourier Transform and Its Applications", Goodman sec2.2
 *
 * @complexity O(N^2)
 * ============================================================ */
void fourier_transform_1d(const double complex *f, double complex *F, size_t N)
{
    if (!f || !F || N == 0) return;

    for (size_t k = 0; k < N; k++) {
        double complex sum = 0.0;
        for (size_t n = 0; n < N; n++) {
            double theta = -2.0 * M_PI * (double)(k * n) / (double)N;
            sum += f[n] * cexp(I * theta);
        }
        F[k] = sum;
    }
}

/* ============================================================
 * convolution_1d - 1D discrete convolution
 *
 * @math (f * g)[n] = sum_{m} f[m] g[n - m]
 *
 * Output length = Nf + Ng - 1 (full convolution)
 *
 * In Fourier optics, the image formed by an incoherent system is the
 * convolution of the object intensity with the point spread function
 * (PSF): I_image = I_object * |h|^2
 *
 * @complexity O(Nf * Ng) naive implementation
 * ============================================================ */
void convolution_1d(const double *f, size_t Nf,
                     const double *g, size_t Ng,
                     double *result)
{
    if (!f || !g || !result || Nf == 0 || Ng == 0) return;

    size_t Nout = Nf + Ng - 1;
    /* Zero-initialize output (caller should ensure buffer is large enough) */
    for (size_t i = 0; i < Nout; i++)
        result[i] = 0.0;

    for (size_t i = 0; i < Nf; i++) {
        for (size_t j = 0; j < Ng; j++) {
            result[i + j] += f[i] * g[j];
        }
    }
}

/* ============================================================
 * coherent_transfer_function - CTF for a circular pupil
 *
 * @math H(f_x, f_y) = P(lambda z_i f_x, lambda z_i f_y)
 *
 * where P is the pupil function:
 *   P(x,y) = 1 for sqrt(x^2+y^2) < D/2 (inside pupil)
 *   P(x,y) = 0 otherwise
 *
 * The CTF is related to the pupil function through a coordinate scaling:
 * the spatial frequencies in the image plane correspond to positions
 * in the pupil plane.
 *
 * Cutoff frequency: f_c = D / (2 lambda z_i)  (coherent cutoff)
 *
 * Reference: Goodman sec6.3
 *
 * @complexity O(1)
 * ============================================================ */
double coherent_transfer_function(double fx, double fy,
                                   double D, double lambda, double z)
{
    if (lambda <= 0.0 || z <= 0.0 || D <= 0.0) return 0.0;

    /* Pupil-plane coordinates: (x_p, y_p) = (lambda z fx, lambda z fy) */
    double rho = lambda * z * sqrt(fx * fx + fy * fy);
    double radius = D * 0.5;

    return (rho <= radius) ? 1.0 : 0.0;
}

/* ============================================================
 * mtf_diffraction_limited - MTF for diffraction-limited circular aperture
 *
 * @math MTF(nu) = (2/pi) [arccos(nu) - nu sqrt(1 - nu^2)]  for nu in [0, 1]
 *        MTF(nu) = 0  for nu >= 1
 *
 * where nu = f / f_co is the normalized spatial frequency.
 * f_co = D / (lambda z_i) is the incoherent cutoff frequency
 * (twice the coherent cutoff).
 *
 * The MTF for a circular aperture decreases monotonically from 1 at
 * nu = 0 (perfect contrast for coarse features) to 0 at nu = 1
 * (no contrast at or above the cutoff).
 *
 * MTF(0.5) approx 0.39 (at half the cutoff, contrast is 39%)
 *
 * Reference: Goodman sec6.4.2, Williams & Becklund "Intro to OTF"
 *
 * @complexity O(1)
 * ============================================================ */
double mtf_diffraction_limited(double nu)
{
    if (nu <= 0.0) return 1.0;
    if (nu >= 1.0) return 0.0;

    double acos_nu = acos(nu);
    double sqrt_term = sqrt(1.0 - nu * nu);
    return (2.0 / M_PI) * (acos_nu - nu * sqrt_term);
}

/* ============================================================
 * cutoff_frequency_circular - Spatial frequency cutoff for circular pupil
 *
 * @math f_c = D / (lambda z)   (coherent cutoff, cycles/m)
 *
 * Incoherent cutoff is twice this: f_co = 2 D / (lambda z)
 *
 * For a telescope: D = diameter, z = focal length
 * For a microscope: D = NA * 2z (approx)
 *
 * @complexity O(1)
 * ============================================================ */
double cutoff_frequency_circular(double D, double lambda, double z)
{
    if (lambda <= 0.0 || z <= 0.0) return INFINITY;
    return D / (lambda * z);
}

/* ============================================================
 * otf_strehl_ratio - Approximate Strehl ratio from wavefront variance
 *
 * @math S approx exp[-(2 pi sigma / lambda)^2]
 *
 * where sigma is the RMS wavefront error (in meters).
 *
 * The Strehl ratio is the ratio of the peak intensity of the aberrated
 * PSF to the peak intensity of the diffraction-limited PSF.
 *
 * Marechal criterion: S > 0.8 requires sigma < lambda/14 (RMS).
 *
 * This function computes S from an array of wavefront error samples,
 * first computing the RMS error sigma.
 *
 * Reference: Mahajan "Optical Imaging and Aberrations" sec1.6
 *
 * @complexity O(N)
 * ============================================================ */
double otf_strehl_ratio(const double *wavefront_errors, int N)
{
    if (!wavefront_errors || N <= 0) return 1.0;

    /* Compute RMS error */
    double mean = 0.0;
    for (int i = 0; i < N; i++) mean += wavefront_errors[i];
    mean /= (double)N;

    double variance = 0.0;
    for (int i = 0; i < N; i++) {
        double diff = wavefront_errors[i] - mean;
        variance += diff * diff;
    }
    variance /= (double)N;
    double sigma = sqrt(variance);

    /* Approximate Strehl ratio (valid for small aberrations) */
    double arg = 2.0 * M_PI * sigma / 5.0e-7;  /* Reference lambda ~ 500 nm */
    return exp(-arg * arg);
}

/* ============================================================
 * angular_spectrum_propagate - Angular spectrum method
 *
 * Decompose the field at z = 0 into plane waves (angular spectrum),
 * propagate each by phase factor exp(i k_z z), then inverse FT.
 *
 * For each transverse spatial frequency (f_x, f_y):
 *   k_z = sqrt(k^2 - k_x^2 - k_y^2)     for k^2 > k_x^2 + k_y^2
 *   k_z = i sqrt(k_x^2 + k_y^2 - k^2)   for evanescent waves
 *
 * where k = 2 pi / lambda, k_x = 2 pi f_x, k_y = 2 pi f_y.
 *
 * Propagating waves acquire a phase shift exp(i k_z z).
 * Evanescent waves decay as exp(-|k_z| z).
 *
 * Reference: Goodman sec3.10
 *
 * @complexity O(N^2) for the spectral phase multiplication
 * ============================================================ */
void angular_spectrum_propagate(const double complex *field_in,
                                 double complex *field_out, size_t N,
                                 double dx, double lambda, double z)
{
    if (!field_in || !field_out || N == 0 || lambda <= 0.0 || dx <= 0.0)
        return;

    double k = 2.0 * M_PI / lambda;
    double dk = 2.0 * M_PI / ((double)N * dx);  /* Frequency spacing */

    for (size_t j = 0; j < N; j++) {
        /* Spatial frequency: f_x = j * df for j < N/2, f_x = (j-N) * df for j >= N/2 */
        double fx = ((double)((int)j < (int)N/2) ? (double)j : (double)((int)j - (int)N)) * dk / (2.0 * M_PI);
        double kx = 2.0 * M_PI * fx;
        double k_sq_minus_kx_sq = k * k - kx * kx;

        if (k_sq_minus_kx_sq >= 0.0) {
            /* Propagating wave */
            double kz = sqrt(k_sq_minus_kx_sq);
            field_out[j] = field_in[j] * cexp(I * kz * z);
        } else {
            /* Evanescent wave: exponential decay */
            double decay = sqrt(-k_sq_minus_kx_sq);
            field_out[j] = field_in[j] * exp(-decay * z);
        }
    }
}
