/**
 * gaussian_beam.c - Gaussian Beam Optics Implementation
 * ======================================================
 * References:
 *   - Kogelnik & Li (1966), Proc. IEEE 54, 1312-1329
 *   - Siegman Ch. 16-17, Ch. 20
 *   - Svelto Ch. 4-5
 *   - Boyd & Gordon (1961), Bell Syst. Tech. J. 40, 489
 *
 * Knowledge Coverage:
 *   L1: Beam waist, Rayleigh range, divergence, M^2
 *   L2: Gaussian beam as paraxial Helmholtz solution
 *   L3: Hermite-Gauss and Laguerre-Gauss mode families
 *   L4: Paraxial wave equation, ABCD propagation law
 *   L5: Beam coupling efficiency, mode decomposition
 *
 * The Gaussian beam is the fundamental TEM_00 solution of the
 * paraxial Helmholtz equation. Higher-order modes form a complete
 * orthonormal basis for paraxial wave propagation.
 */

#include "gaussian_beam.h"
#include <math.h>
#include <stdlib.h>

/* ================================================================
 * L1: Gaussian Beam Fundamental Parameters
 * ================================================================ */

double gaussian_beam_waist(double wavelength, double zR, double n)
{
    /* w0 = sqrt(lambda * zR / (pi * n))
     *
     * Fundamental relation connecting beam waist, wavelength,
     * and Rayleigh range. For a given wavelength and Rayleigh range,
     * the waist is uniquely determined.
     *
     * Example: lambda=1.064e-6 m, zR=0.1 m, n=1 =>
     *   w0 = sqrt(1.064e-6 * 0.1 / pi) = 1.84e-4 m = 184 um */
    if (zR < 0.0 || n <= 0.0) return 0.0;
    return sqrt(wavelength * zR / (LASER_PI * n));
}

double gaussian_beam_radius(double z, double w0, double zR)
{
    /* w(z) = w0 * sqrt(1 + (z/zR)^2)
     *
     * Transverse beam radius (1/e^2 intensity) at distance z
     * from the beam waist. Hyperbolic dependence.
     *
     * Properties:
     *   w(0) = w0 (minimum at waist)
     *   w(zR) = w0*sqrt(2) (area doubles at Rayleigh range)
     *   w(z>>zR) ~ w0*z/zR = theta*z (linear far-field divergence)
     *
     * The hyperbola w(z)^2/w0^2 - z^2/zR^2 = 1 is the
     * characteristic equation of Gaussian beam propagation. */
    if (w0 <= 0.0 || zR <= 0.0) return 0.0;
    double z_ratio = z / zR;
    return w0 * sqrt(1.0 + z_ratio * z_ratio);
}

double gaussian_beam_radius_alt(double z, double w0, double wavelength, double n)
{
    /* w(z) using wavelength instead of Rayleigh range.
     * zR = pi*n*w0^2/(lambda*M^2), so:
     * w(z) = w0*sqrt(1 + (z*lambda*M^2/(pi*n*w0^2))^2)
     *
     * This form is useful when working with wavelength directly
     * rather than pre-computed Rayleigh range. */
    if (w0 <= 0.0 || wavelength <= 0.0 || n <= 0.0) return 0.0;
    double zR = LASER_PI * n * w0 * w0 / wavelength;
    return gaussian_beam_radius(z, w0, zR);
}

double rayleigh_range(double w0, double wavelength, double n, double M2)
{
    /* zR = pi * n * w0^2 / (lambda * M2)
     *
     * Rayleigh range: distance from waist where beam area doubles
     * and wavefront curvature is minimum (R=2*zR).
     *
     * It characterizes the depth of focus: 2*zR is the confocal
     * parameter (distance over which beam stays reasonably collimated).
     *
     * For non-ideal beams (M2>1), the effective Rayleigh range is
     * reduced by factor 1/M2, consistent with the increased divergence.
     *
     * Example: w0=100 um, lambda=1 um, n=1, M2=1 =>
     *   zR = pi*1e-8/1e-6 = 0.0314 m = 3.14 cm. */
    if (w0 <= 0.0 || wavelength <= 0.0 || n <= 0.0 || M2 <= 0.0) return 0.0;
    return LASER_PI * n * w0 * w0 / (wavelength * M2);
}

double gaussian_beam_rc(double z, double zR)
{
    /* R(z) = z * (1 + (zR/z)^2) = z + zR^2/z
     *
     * Wavefront radius of curvature:
     *   R(0) = infinity (planar wavefront at waist)
     *   R(zR) = 2*zR (minimum magnitude of curvature)
     *   R(z>>zR) ~ z (spherical wave, center at waist)
     *   R(z) > 0 for z > 0 (diverging), R(z) < 0 for z < 0 (converging)
     *
     * The sign convention: positive R means center of curvature
     * is to the left (wavefront is diverging from waist). */
    if (z == 0.0) return 1.0e300;  /* effectively infinite */
    return z * (1.0 + (zR / z) * (zR / z));
}

double gaussian_beam_gouy_phase(double z, double zR)
{
    /* psi(z) = atan(z/zR)
     *
     * The Gouy phase is an extra phase shift that a Gaussian beam
     * accumulates when passing through a focus, compared to a
     * plane wave of the same frequency.
     *
     * Total Gouy shift from z=-inf to z=+inf: pi (180 degrees)
     * for the fundamental TEM_00 mode.
     *
     * For higher-order TEM_mn modes:
     *   psi_mn(z) = (m + n + 1) * atan(z/zR)
     *
     * The Gouy phase is responsible for the phase velocity being
     * slightly faster than c near the focus, and has important
     * consequences for nonlinear optics (phase matching) and
     * cavity resonance frequencies. */
    if (zR <= 0.0) return 0.0;
    return atan(z / zR);
}

double gaussian_beam_divergence(double wavelength, double w0, double n, double M2)
{
    /* Far-field half-angle divergence.
     *
     * theta = M2 * lambda / (pi * n * w0)
     *
     * This is the asymptotic angle of the 1/e^2 intensity contour
     * in the far field (z >> zR).
     *
     * For an ideal diffraction-limited Gaussian beam (M2=1):
     *   theta = lambda/(pi*n*w0)
     *
     * This is the fundamental diffraction limit: the product of
     * waist and divergence is constant:
     *   w0 * theta = M2 * lambda/(pi*n)
     *
     * Example: w0=100 um, lambda=1 um, n=1, M2=1 =>
     *   theta = 1e-6/(pi*1e-4) = 3.18e-3 rad = 0.182 degrees. */
    if (w0 <= 0.0 || n <= 0.0) return 0.0;
    return M2 * wavelength / (LASER_PI * n * w0);
}

double gaussian_beam_intensity(double r, double z, double w0, double zR)
{
    /* I(r,z) / I0 = (w0^2/w(z)^2) * exp(-2r^2/w(z)^2)
     *
     * Normalized intensity profile of a Gaussian beam.
     * I0 = 2*P/(pi*w0^2) is the peak on-axis intensity at the waist.
     *
     * On-axis intensity: I(0,z)/I0 = 1/(1+(z/zR)^2)
     *   Falls to half at z = zR.
     *
     * Radial profile is Gaussian at every z-plane, with
     * width w(z) that expands hyperbolically. */
    double wz = gaussian_beam_radius(z, w0, zR);
    if (wz <= 0.0) return 1.0;
    double amplitude = (w0 * w0) / (wz * wz);
    return amplitude * exp(-2.0 * r * r / (wz * wz));
}

double gaussian_beam_power_aperture(double a, double w)
{
    /* Fraction of Gaussian beam power transmitted through a
     * circular aperture of radius a at a plane where the
     * beam radius is w.
     *
     * P(a)/P_total = 1 - exp(-2*a^2/w^2)
     *
     * Special values:
     *   a = w:    P/P_total = 1 - e^{-2} = 0.865 (86.5%)
     *   a = 1.5w: P/P_total = 1 - e^{-4.5} = 0.989 (98.9%)
     *   a = 2w:   P/P_total = 1 - e^{-8} = 0.9997 (99.97%)
     *   a = pi*w: P/P_total ~ 1 (effectively all power)
     *
     * This is why the "1/e^2 radius" (w) is the standard
     * definition of Gaussian beam size. */
    if (w <= 0.0) return 1.0;
    return 1.0 - exp(-2.0 * a * a / (w * w));
}

double gaussian_beam_peak_intensity(double power, double w)
{
    /* I_peak = 2*P / (pi * w^2)
     *
     * Peak on-axis intensity for a Gaussian beam of total power P
     * and spot radius w at the measurement plane.
     *
     * Derivation: P = integral_0^inf I(r)*2*pi*r*dr
     *   = 2*pi*I_peak * integral_0^inf exp(-2*r^2/w^2) * r*dr
     *   = 2*pi*I_peak * w^2/4 = pi*w^2*I_peak/2
     * => I_peak = 2*P/(pi*w^2)
     *
     * Example: 1 W laser focused to w=10 um =>
     *   I_peak = 2*1/(pi*1e-10) = 6.37e9 W/m^2 = 6.37 GW/m^2 */
    if (w <= 0.0) return 0.0;
    return 2.0 * power / (LASER_PI * w * w);
}

/* ================================================================
 * L3: Higher-Order Modes (Hermite-Gauss and Laguerre-Gauss)
 * ================================================================ */

double hermite_polynomial(int n, double x)
{
    /* Hermite polynomial H_n(x) via recurrence relation:
     *   H_0(x) = 1
     *   H_1(x) = 2x
     *   H_{n+1}(x) = 2x * H_n(x) - 2n * H_{n-1}(x)
     *
     * These are the "physicist's" Hermite polynomials.
     * They form an orthogonal basis on (-inf, inf) with
     * weight function exp(-x^2).
     *
     * First few:
     *   H_0 = 1, H_1 = 2x, H_2 = 4x^2-2, H_3 = 8x^3-12x,
     *   H_4 = 16x^4-48x^2+12 */
    if (n < 0) return 0.0;
    if (n == 0) return 1.0;
    if (n == 1) return 2.0 * x;

    double h_nm2 = 1.0;       /* H_0 */
    double h_nm1 = 2.0 * x;   /* H_1 */
    double h_n = 0.0;

    for (int k = 2; k <= n; k++) {
        h_n = 2.0 * x * h_nm1 - 2.0 * (k - 1) * h_nm2;
        h_nm2 = h_nm1;
        h_nm1 = h_n;
    }
    return h_n;
}

double laguerre_polynomial(int p, int l, double x)
{
    /* Associated Laguerre polynomial L_p^l(x) via recurrence.
     *
     * Recurrence (Abramowitz & Stegun, 22.7):
     *   L_0^l = 1
     *   L_1^l = 1 + l - x
     *   (k+1)*L_{k+1}^l = (2k+l+1-x)*L_k^l - (k+l)*L_{k-1}^l
     *
     * These appear in the radial part of Laguerre-Gaussian modes.
     * For LG_pl modes, p is the radial index and l is the
     * azimuthal (orbital angular momentum) index. */
    if (p < 0 || l < 0) return 0.0;
    if (p == 0) return 1.0;
    if (p == 1) return 1.0 + l - x;

    double L_nm2 = 1.0;                    /* L_0^l */
    double L_nm1 = 1.0 + l - x;            /* L_1^l */
    double L_n = 0.0;

    for (int k = 2; k <= p; k++) {
        L_n = ((2.0*k + l - 1.0 - x) * L_nm1 - (k + l - 1.0) * L_nm2) / k;
        L_nm2 = L_nm1;
        L_nm1 = L_n;
    }
    return L_n;
}

double hermite_gaussian_mode(int m, int n, double x, double y, double z,
                             double w0, double zR, double wavelength)
{
    /* Hermite-Gaussian TEM_mn mode amplitude at (x,y,z).
     *
     * Full complex amplitude (normalized to peak=1 at waist center):
     *
     * E_mn(x,y,z) = (w0/w(z)) * H_m(sqrt(2)*x/w(z)) * H_n(sqrt(2)*y/w(z))
     *                * exp(-(x^2+y^2)/w(z)^2)
     *                * exp(-i*k*(x^2+y^2)/(2*R(z)))
     *                * exp(i*(m+n+1)*psi(z))
     *
     * This function returns the real amplitude (magnitude) only.
     * The phase terms (wavefront curvature and Gouy phase) are
     * computed separately if needed.
     *
     * The HG modes form a complete orthonormal basis for paraxial
     * wave propagation. Any paraxial beam can be expanded as:
     *   E(x,y,z) = sum_{m,n} c_{mn} * HG_{mn}(x,y,z)
     *
     * Mode indices: m (horizontal order), n (vertical order).
     * TEM_00 is the fundamental Gaussian mode. */
    (void)wavelength;
    if (w0 <= 0.0 || zR <= 0.0) return 0.0;

    double wz = gaussian_beam_radius(z, w0, zR);
    if (wz <= 0.0) return 0.0;

    double scale_x = sqrt(2.0) * x / wz;
    double scale_y = sqrt(2.0) * y / wz;
    double r2 = (x*x + y*y) / (wz*wz);

    double H_m = hermite_polynomial(m, scale_x);
    double H_n = hermite_polynomial(n, scale_y);

    return (w0 / wz) * H_m * H_n * exp(-r2);
}

double laguerre_gaussian_mode(int p, int l, double r, double phi, double z,
                              double w0, double zR, double wavelength)
{
    /* Laguerre-Gaussian LG_pl mode amplitude at (r,phi,z).
     *
     * Full complex amplitude:
     *
     * E_pl(r,phi,z) = (w0/w(z)) * (sqrt(2)*r/w(z))^|l|
     *                  * L_p^|l|(2r^2/w(z)^2)
     *                  * exp(-r^2/w(z)^2)
     *                  * exp(-i*k*r^2/(2*R(z)))
     *                  * exp(-i*l*phi)
     *                  * exp(i*(2p+|l|+1)*psi(z))
     *
     * This function returns the real amplitude (magnitude).
     *
     * Key feature: the exp(-i*l*phi) term gives the mode an
     * orbital angular momentum of l*hbar per photon. LG modes
     * with l != 0 have a phase singularity (optical vortex)
     * at r=0, resulting in a doughnut-shaped intensity profile.
     *
     * LG modes are the natural basis for systems with cylindrical
     * symmetry. They are eigenfunctions of the orbital angular
     * momentum operator L_z = -i*hbar*d/d(phi). */
    (void)wavelength; (void)phi;
    if (w0 <= 0.0 || zR <= 0.0) return 0.0;

    double wz = gaussian_beam_radius(z, w0, zR);
    if (wz <= 0.0) return 0.0;

    double rho = sqrt(2.0) * r / wz;
    double rho2 = rho * rho;
    double abs_l = (double)(l > 0 ? l : -l);

    /* Amplitude factor */
    double amp = (w0 / wz) * pow(rho, abs_l);
    /* Laguerre polynomial */
    double L = laguerre_polynomial(p, (int)abs_l, rho2);
    /* Gaussian envelope */
    double gauss = exp(-r*r / (wz*wz));

    return amp * L * gauss;
}

/* ================================================================
 * L5: Beam Quality and Mode Decomposition
 * ================================================================ */

double beam_quality_factor_M2(double w0, double theta, double wavelength, double n)
{
    /* M2 = pi * n * w0 * theta / lambda
     *
     * The beam quality factor (also called beam propagation factor)
     * quantifies how many times diffraction-limited a laser beam is.
     *
     * M2 = 1: ideal TEM_00 Gaussian (diffraction-limited)
     * M2 > 1: multimode or aberrated beam
     *
     * The M2 factor propagates invariantly through ideal (non-aberrating)
     * optical systems (ABCD law). It is the most widely used metric
     * for laser beam quality in industry (ISO 11146 standard).
     *
     * Measurement: measure w(z) at multiple positions, fit to
     * w(z)^2 = w0^2 + M2^2*lambda^2*(z-z0)^2/(pi^2*n^2*w0^2)
     *
     * Typical values:
     *   He-Ne: M2 ~ 1.05 (nearly perfect)
     *   Nd:YAG (multimode): M2 ~ 10-50
     *   Diode laser: M2 ~ 1.1-1.5 (fast axis), 10-40 (slow axis)
     *   Fiber laser (SM): M2 ~ 1.05 */
    if (w0 <= 0.0 || n <= 0.0) return 0.0;
    return LASER_PI * n * w0 * theta / wavelength;
}

double mode_coupling_efficiency(double w1, double w2, double R1, double R2,
                                double wavelength)
{
    /* Mode coupling (overlap) efficiency between two Gaussian beams.
     *
     * eta = |integral E1* E2 dA|^2 = power coupled from beam 1 into mode 2.
     *
     * For Gaussian beams with different waists (w1, w2) and wavefront
     * curvatures (R1, R2) at the same reference plane:
     *
     * eta = 4 / ((w1/w2 + w2/w1)^2 + (pi*w1*w2/lambda)^2 * (1/R1 - 1/R2)^2)
     *
     * Maximum coupling (eta=1) when w1=w2 AND R1=R2.
     *
     * Beam diameter mismatch: if only w differs,
     *   eta = 4/(w1/w2 + w2/w1)^2
     *   w1/w2=1.0 => eta=1.00; w1/w2=1.2 => eta=0.994;
     *   w1/w2=1.5 => eta=0.96; w1/w2=2.0 => eta=0.89
     *
     * Wavefront mismatch: if only R differs at w1=w2=w,
     *   eta = 1/(1 + (pi*w^2/(2*lambda))^2*(1/R1-1/R2)^2)
     *   For w=100 um, lambda=1 um: R mismatch of 1 m => eta~0.5 */
    if (w1 <= 0.0 || w2 <= 0.0) return 0.0;

    double size_term = w1/w2 + w2/w1;
    double curvature_term = 0.0;
    if (R1 != 0.0 && R2 != 0.0) {
        double delta_invR = 1.0/R1 - 1.0/R2;
        curvature_term = (LASER_PI * w1 * w2 / wavelength) * delta_invR;
    }
    return 4.0 / (size_term * size_term + curvature_term * curvature_term);
}

double gaussian_beam_focusing(double w01, double zR1, double d1, double f,
                              double *d2_out)
{
    /* Gaussian beam transformation by a thin lens.
     *
     * A lens of focal length f placed at distance d1 from beam waist w01
     * produces a new waist w02 at distance d2 from the lens:
     *
     *   w02 = w01 * f / sqrt((d1-f)^2 + zR1^2)
     *   d2  = f + f^2*(d1-f) / ((d1-f)^2 + zR1^2)
     *
     * These formulas follow from the ABCD law for Gaussian beams.
     * The lens transformation can be understood as:
     *   q2 = (A*q1 + B)/(C*q1 + D) with M_lens = [[1,0],[-1/f,1]]
     *
     * Special cases:
     *   d1 = f (waist at front focal plane):
     *     w02 = lambda*f/(pi*w01), d2 = f (waist at back focal plane)
     *     This gives the tightest focus for a given input beam.
     *
     *   d1 = 0 (waist at lens):
     *     w02 = w01*f/sqrt(f^2+zR1^2), d2 = f - f^3/(f^2+zR1^2)
     *
     * Returns w02 (new waist size). d2 is written to *d2_out. */
    if (f <= 0.0 || zR1 <= 0.0) {
        if (d2_out) *d2_out = d1;
        return w01;
    }

    double d1_minus_f = d1 - f;
    double denom = d1_minus_f * d1_minus_f + zR1 * zR1;
    if (denom <= 0.0) {
        if (d2_out) *d2_out = d1;
        return w01;
    }

    double w02 = w01 * f / sqrt(denom);
    if (d2_out) {
        *d2_out = f + f * f * d1_minus_f / denom;
    }
    return w02;
}

void gaussian_beam_from_q(double q_real, double q_imag, double wavelength,
                          double n, double *w_out, double *R_out)
{
    /* Extract beam radius and wavefront curvature from complex q-parameter.
     *
     * The complex beam parameter q is defined as:
     *   1/q = 1/R - i*lambda/(pi*n*w^2)
     *
     * Given q = q_real + i*q_imag:
     *   inv_q_real + i*inv_q_imag = 1/q
     *   R = 1/inv_q_real
     *   w = sqrt(-lambda/(pi*n*inv_q_imag))
     *
     * For a beam at its waist: q = i*zR (pure imaginary)
     *   => R = infinity, w = w0.
     *
     * For a beam in the far field: q ~ z (pure real)
     *   => R ~ z, w = sqrt(lambda*z/(pi*n)). */
    double q_norm2 = q_real*q_real + q_imag*q_imag;
    if (q_norm2 <= 0.0) {
        if (w_out) *w_out = 0.0;
        if (R_out) *R_out = 1.0e300;
        return;
    }

    double inv_q_real = q_real / q_norm2;
    double inv_q_imag = -q_imag / q_norm2;  /* 1/(a+ib) = (a-ib)/(a^2+b^2) */

    if (R_out) {
        if (fabs(inv_q_real) > 1e-300)
            *R_out = 1.0 / inv_q_real;
        else
            *R_out = 1.0e300;  /* effectively flat */
    }

    if (w_out) {
        double arg = -wavelength / (LASER_PI * n * inv_q_imag);
        if (arg > 0.0)
            *w_out = sqrt(arg);
        else
            *w_out = 0.0;
    }
}

void gaussian_beam_to_q(double w, double R, double wavelength, double n,
                        double *q_real_out, double *q_imag_out)
{
    /* Compute complex q-parameter from beam radius and wavefront curvature.
     *
     * 1/q = 1/R - i*lambda/(pi*n*w^2)
     *
     * => q = 1 / (1/R - i*lambda/(pi*n*w^2))
     *
     * For a beam at its waist (R=inf): q = i * pi*n*w0^2/lambda = i*zR.
     * For a plane wave (w=inf): q = R (pure real). */
    if (w <= 0.0) {
        if (q_real_out) *q_real_out = 0.0;
        if (q_imag_out) *q_imag_out = 0.0;
        return;
    }

    double zR = LASER_PI * n * w * w / wavelength;
    double inv_R = 0.0;
    if (fabs(R) > 1e-300 && fabs(R) < 1e300) inv_R = 1.0 / R;

    double denom = inv_R * inv_R + 1.0 / (zR * zR);
    if (denom <= 0.0) {
        if (q_real_out) *q_real_out = 0.0;
        if (q_imag_out) *q_imag_out = 0.0;
        return;
    }

    if (q_real_out) *q_real_out = inv_R / denom;
    if (q_imag_out) *q_imag_out = (1.0 / zR) / denom;
}
