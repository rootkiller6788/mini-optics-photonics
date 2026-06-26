/**
 * @file optical_instrument.c
 * @brief Core optical instrument functions: OPL, contrast, visibility,
 *        system parameters (f/#, NA, magnification, resolution, étendue),
 *        dispersion models (Cauchy, Sellmeier).
 *
 * Covers: L1 (Definitions), L4 (Fundamental Laws), L5 (Computational Methods)
 *
 * Reference: Hecht "Optics" (5th ed), Born & Wolf "Principles of Optics"
 * Course: MIT 8.07, Stanford PHYSICS 230
 */

#include "optical_instrument.h"
#include <stdlib.h>
#include <string.h>

/* ============================================================================
 * L4: Optical Path Length (Fermat's Principle)
 * ============================================================================ */

double oi_opl_single(double n, double d)
{
    /* OPL = n * d.
     * Fermat's principle: light follows the path of stationary optical path
     * length (usually minimum time). The OPL is the foundation for all of
     * geometric optics and interferometer analysis. */
    if (n < 1.0) return -1.0;  /* n >= 1 for passive media */
    if (d < 0.0) return -1.0;
    return n * d;
}

double oi_opl_multi(const double *n, const double *d, size_t count)
{
    /* OPL = sum_i(n_i * d_i)
     * Used in graded-index media, lens design with multiple elements,
     * and interferometer analysis with dispersive arms. */
    if (!n || !d || count == 0) return -1.0;
    double total = 0.0;
    for (size_t i = 0; i < count; i++) {
        if (n[i] < 1.0 || d[i] < 0.0) return -1.0;
        total += n[i] * d[i];
    }
    return total;
}

double oi_phase_from_opd(double opd, double wavelength)
{
    /* Phase difference = (2*pi/lambda) * OPD
     * This converts a geometric path difference into the phase difference
     * that determines interference (constructive when phase = 2*pi*m). */
    if (wavelength <= 0.0) return 0.0;
    return (2.0 * M_PI * opd) / wavelength;
}

double oi_wavelength_in_medium(double lambda_vac, double n)
{
    /* The wavelength shortens in a medium: lambda_med = lambda_vac / n.
     * This is why the optical path length n*d counts wavelength cycles. */
    if (n <= 0.0 || lambda_vac <= 0.0) return -1.0;
    return lambda_vac / n;
}

/* ============================================================================
 * L4: Contrast & Visibility (Michelson 1890)
 * ============================================================================ */

double oi_visibility(double i_max, double i_min)
{
    /* Michelson visibility (contrast): V = (I_max - I_min)/(I_max + I_min).
     *
     * Theorems:
     * - For two equal-amplitude beams: V = 1 (perfect contrast).
     * - For partially coherent light: V = |gamma_12| (degree of coherence).
     * - V = 0 means no fringes (incoherent or orthogonal polarizations).
     * - V ∈ [0, 1] for physically realizable intensities.
     *
     * Michelson used this to measure stellar diameters (first stellar
     * interferometer, 1920: Betelgeuse measured by Michelson & Pease). */
    if (i_max < 0.0 || i_min < 0.0) return -1.0;
    if (i_max + i_min == 0.0) return 0.0;  /* No light → no fringes */
    if (i_min > i_max) return -1.0;        /* Invalid: I_min > I_max */
    return (i_max - i_min) / (i_max + i_min);
}

double oi_visibility_from_beams(double i1, double i2)
{
    /* For two-beam interference with intensities I1 and I2:
     *   I_max = (sqrt(I1) + sqrt(I2))^2
     *   I_min = (sqrt(I1) - sqrt(I2))^2
     * Therefore:
     *   V = 2*sqrt(I1*I2) / (I1 + I2)
     *
     * This shows that V=1 only when I1=I2.
     * When one beam is much stronger, V << 1 (washed-out fringes). */
    if (i1 < 0.0 || i2 < 0.0) return -1.0;
    if (i1 + i2 == 0.0) return 0.0;
    return 2.0 * sqrt(i1 * i2) / (i1 + i2);
}

double oi_degree_of_coherence(double visibility, double i1, double i2)
{
    /* Complex degree of coherence magnitude |gamma_12|.
     *
     * For quasi-monochromatic light with intensities I1 and I2:
     *   V = |gamma_12| * 2*sqrt(I1*I2)/(I1+I2)
     *
     * Therefore:
     *   |gamma_12| = V * (I1+I2) / (2*sqrt(I1*I2))
     *
     * This is a direct consequence of the Wolf equations for
     * partially coherent light (Born & Wolf, Section 10.4).
     * |gamma_12| = 1: fully coherent, = 0: fully incoherent. */
    if (i1 < 0.0 || i2 < 0.0 || visibility < 0.0 || visibility > 1.0)
        return -1.0;
    if (i1 * i2 == 0.0) return 0.0;
    double v_max = oi_visibility_from_beams(i1, i2);
    if (v_max == 0.0) return 0.0;
    return visibility / v_max;
}

/* ============================================================================
 * L1: System Parameters (First-Order Optics)
 * ============================================================================ */

double oi_f_number(double focal_length, double aperture_diameter)
{
    /* f-number: f/# = f / D.
     *
     * The f-number (or focal ratio) determines:
     * - Image brightness: irradiance ∝ 1/(f/#)^2
     * - Depth of field: larger f/# → deeper DOF
     * - Diffraction limit: Airy disk radius = 1.22 * lambda * f/#
     *
     * Common values:
     * f/1.0 - f/1.4: "fast" lenses (large aperture, bright, shallow DOF)
     * f/8 - f/16: "slow" lenses (small aperture, dimmer, deep DOF)
     * f/0.5: theoretical limit in air (NA ≤ 1 → f/# ≥ 0.5) */
    if (focal_length <= 0.0 || aperture_diameter <= 0.0) return -1.0;
    return focal_length / aperture_diameter;
}

double oi_numerical_aperture(double n, double half_angle)
{
    /* NA = n * sin(theta)
     *
     * Numerical aperture is the most fundamental measure of a lens's
     * light-gathering power and resolution. Unlike f/#, it accounts for
     * the immersion medium refractive index.
     *
     * Oil immersion microscopy: n ≈ 1.52, theta_max ≈ 67° → NA ≈ 1.4
     * (The highest practical NA with standard immersion oil.)
     *
     * Abbe (1873): resolution limit d = lambda / (2 * NA) for coherent,
     * and d = 0.61 * lambda / NA for incoherent imaging. */
    if (n <= 0.0) return -1.0;
    if (half_angle < 0.0 || half_angle > M_PI_2) return -1.0;
    return n * sin(half_angle);
}

double oi_na_from_fnumber(double f_number)
{
    /* Paraxial approximation: NA ≈ 1 / (2 * f/#).
     *
     * Derivation: In air (n=1), NA = sin(θ) ≈ tan(θ) = D/(2f) = 1/(2 f/#).
     *
     * The exact relationship is: NA = sin[arctan(D/(2f))]
     * For f/2: NA_paraxial = 0.25, NA_exact = sin(arctan(1/4)) = 0.2425.
     * Error < 3% for f/# ≥ 2. */
    if (f_number <= 0.0) return -1.0;
    return 1.0 / (2.0 * f_number);
}

double oi_transverse_magnification(double image_dist, double object_dist)
{
    /* M_T = -s_i / s_o (negative means inverted image).
     *
     * From thin lens equation 1/f = 1/s_o + 1/s_i:
     * M_T = f / (s_o - f) = -s_i / s_o.
     *
     * |M_T| > 1: magnified image; |M_T| < 1: demagnified.
     * Sign convention: negative = inverted, positive = erect. */
    if (object_dist == 0.0) return 0.0;
    return -image_dist / object_dist;
}

double oi_angular_magnification(double focal_length)
{
    /* For a simple magnifier (loupe):
     * M_alpha = 25 cm / f (with f in cm).
     *
     * This assumes the near point of the eye is 25 cm.
     * The image is at infinity (most relaxed viewing) or at the near point.
     *
     * For a compound microscope: M = M_objective * M_eyepiece
     *   = (L/f_obj) * (25cm/f_eye)
     * where L is the tube length (typically 160 mm).
     *
     * For a telescope: M = f_objective / f_eyepiece.
     *
     * Note: focal_length is in meters here. */
    if (focal_length <= 0.0) return -1.0;
    return 0.25 / focal_length;  /* 25 cm = 0.25 m */
}

double oi_rayleigh_resolution(double wavelength, double aperture_diameter)
{
    /* Rayleigh criterion for a circular aperture (incoherent imaging):
     * theta_min = 1.22 * lambda / D.
     *
     * This is the angular radius of the first dark ring of the Airy pattern.
     * Two point sources are "just resolved" when the central maximum of one
     * Airy pattern falls on the first minimum of the other.
     *
     * The factor 1.22 comes from the first zero of J_1(x)/x = 0:
     * x = 3.8317, and 3.8317/pi = 1.21967 ≈ 1.22.
     *
     * Examples:
     * - Human eye (D ≈ 5 mm, λ ≈ 550 nm): θ ≈ 0.13 mrad ≈ 27 arcsec
     * - Hubble telescope (D = 2.4 m): θ ≈ 0.06 arcsec (diffraction limit)
     * - Arecibo radio telescope (D = 305 m, λ = 13 cm): θ ≈ 1.8 arcmin */
    if (wavelength <= 0.0 || aperture_diameter <= 0.0) return -1.0;
    return 1.22 * wavelength / aperture_diameter;
}

double oi_abbe_resolution(double wavelength, double na)
{
    /* Abbe resolution limit for coherent, on-axis illumination:
     * d_min = lambda / (2 * NA).
     *
     * For partially coherent (Koehler) illumination, often used is:
     * d_min = 0.5 * lambda / NA  (a factor of 1 to 2 improvement).
     *
     * Abbe's theory (1873) was the first to explain microscope resolution
     * in terms of diffraction. He showed that the image is formed by
     * interference of diffracted orders, and at least the 0th and ±1st
     * orders must be collected for any image detail to appear. */
    if (wavelength <= 0.0 || na <= 0.0) return -1.0;
    return wavelength / (2.0 * na);
}

double oi_sparrow_resolution(double wavelength, double aperture_diameter)
{
    /* Sparrow criterion (1916): two sources are resolved when the second
     * derivative of the composite intensity profile vanishes on axis,
     * i.e., the central dip just disappears.
     *
     * For a slit aperture: theta_min = 0.5 * lambda / D.
     * For a circular aperture: approximately 0.47 * lambda / D.
     *
     * The Sparrow criterion is less conservative than Rayleigh;
     * it represents the absolute limit of resolution before the
     * two sources become indistinguishable.
     *
     * Modern super-resolution microscopy techniques (STED, PALM, STORM)
     * push far beyond the Sparrow limit. */
    if (wavelength <= 0.0 || aperture_diameter <= 0.0) return -1.0;
    return 0.5 * wavelength / aperture_diameter;
}

double oi_etendue(double n, double area, double solid_angle)
{
    /* Étendue (optical throughput, A-Omega product):
     * G = n^2 * A * Omega.
     *
     * Conservation of étendue (for lossless systems):
     * n_1^2 * A_1 * Omega_1 = n_2^2 * A_2 * Omega_2
     *
     * This is a fundamental theorem of radiative transfer and
     * non-imaging optics. It means you cannot increase the
     * brightness (radiance) of a source using passive optics.
     *
     * This is why:
     * - You can't focus sunlight to a temperature hotter than the sun
     * - LED étendue limits coupling efficiency to fibers
     * - Projector design is étendue-limited */
    if (n <= 0.0 || area < 0.0 || solid_angle < 0.0) return -1.0;
    return n * n * area * solid_angle;
}

double oi_solid_angle_circular(double half_angle)
{
    /* Solid angle subtended by a circular cone of half-angle theta:
     * Omega = 2 * pi * (1 - cos(theta))
     *
     * For small angles: Omega ≈ pi * theta^2.
     *
     * Examples:
     * - Full hemisphere: theta = pi/2 → Omega = 2*pi sr
     * - Full sphere: theta = pi → Omega = 4*pi sr
     * - Sun from Earth: theta ≈ 4.65 mrad → Omega ≈ 6.8e-5 sr */
    if (half_angle < 0.0 || half_angle > M_PI) return -1.0;
    return 2.0 * M_PI * (1.0 - cos(half_angle));
}

double oi_throughput(double radiance, double etendue, double transmission)
{
    /* Radiant power collected by an optical system:
     * Phi = L * G * T
     *
     * L: source radiance [W/(m^2·sr)]
     * G: étendue [m^2·sr]
     * T: system transmission (0 to 1)
     *
     * This is used in:
     * - Radiometric calibration of cameras and telescopes
     * - Signal-to-noise ratio calculations
     * - Earth observation satellite design (Landsat, Sentinel)
     * - Thermal imaging system design
     *
     * Real-world example: Landsat 8 OLI instrument
     * Aperture ≈ 0.2 m, f/13.8, T ≈ 0.6, collecting Earth albedo
     * (~100 W/(m^2·sr) typical), producing SNR > 100 for most bands. */
    if (radiance < 0.0 || etendue < 0.0) return -1.0;
    if (transmission < 0.0 || transmission > 1.0) return -1.0;
    return radiance * etendue * transmission;
}

/* ============================================================================
 * L5: Dispersion Models (Cauchy and Sellmeier)
 * ============================================================================ */

double oi_cauchy_index(const OICauchyCoeffs *coeffs, double wavelength)
{
    /* Cauchy equation for refractive index (1836):
     * n(lambda) = A + B/lambda^2 + C/lambda^4
     *
     * This is an empirical formula valid in the transparent region
     * (away from absorption bands) for most optical glasses.
     *
     * Typical values for common glasses (lambda in micrometers):
     *
     * Glass           A       B [um^2]    C [um^4]
     * BK7 (N-BK7)    1.5046  0.00420     0.00000  (low dispersion, C≈0)
     * F2 (N-F2)      1.6020  0.00896     0.00000
     * SF10           1.7037  0.01379     0.00000  (high dispersion)
     * Fused silica    1.4580  0.00354     0.00000
     *
     * The Abbe number V_d = (n_d-1)/(n_F-n_C) measures dispersion.
     * Low V_d → high dispersion (flint glasses for prisms).
     * High V_d → low dispersion (crown glasses for lenses). */
    if (!coeffs || wavelength <= 0.0) return -1.0;
    double inv_l2 = 1.0 / (wavelength * wavelength);
    return coeffs->a + coeffs->b * inv_l2 + coeffs->c * inv_l2 * inv_l2;
}

double oi_sellmeier_index(const OISellmeierCoeffs *s, double wavelength)
{
    /* Sellmeier dispersion formula (1871):
     * n^2(lambda) = 1 + sum_i [ B_i * lambda^2 / (lambda^2 - C_i) ]
     *
     * This is more accurate than Cauchy, especially near absorption
     * bands. The C_i correspond to absorption wavelengths squared.
     *
     * For many optical glasses, 3-term Sellmeier fits give n(lambda)
     * to better than 10^-5 accuracy across the visible spectrum.
     *
     * Example: Fused Silica (Malitson 1965, 3-term):
     * B1=0.6961663  C1=0.0684043^2 ≈ 0.004679
     * B2=0.4079426  C2=0.1162414^2 ≈ 0.013512
     * B3=0.8974794  C3=9.896161^2  ≈ 97.934
     *
     * The poles at lambda = sqrt(C_i) are the absorption resonances.
     * Between resonances, n increases smoothly with decreasing lambda
     * (normal dispersion). Near resonances, n changes rapidly
     * (anomalous dispersion). */
    if (!s || !s->b_coeffs || !s->c_coeffs || s->n_terms == 0) return -1.0;
    if (wavelength <= 0.0) return -1.0;

    double lambda_sq = wavelength * wavelength;
    double sum = 0.0;

    for (size_t i = 0; i < s->n_terms; i++) {
        double denom = lambda_sq - s->c_coeffs[i];
        /* Guard against near-singular behavior at absorption resonances */
        if (fabs(denom) < 1e-30) return -1.0;
        sum += s->b_coeffs[i] * lambda_sq / denom;
    }

    double n_sq = 1.0 + sum;
    if (n_sq < 1.0) return -1.0;  /* Physically invalid */
    return sqrt(n_sq);
}
