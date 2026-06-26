/**
 * gaussian_beam.h - Gaussian Beam Optics & Paraxial Wave Propagation
 * =================================================================
 * References:
 *   - Kogelnik & Li, "Laser Beams and Resonators" (1966), Proc. IEEE 54, 1312
 *   - Siegman Ch. 16-17 (paraxial wave optics), Ch. 20 (resonator modes)
 *   - Svelto Ch. 4 (ray and wave optics), Ch. 5 (resonators)
 *   - Boyd & Gordon (1961), "Confocal Multimode Resonator"
 *
 * Knowledge:
 *   L1: Beam waist, Rayleigh range, divergence, M^2 factor
 *   L2: Gaussian beam as fundamental solution of paraxial Helmholtz
 *   L3: Hermite-Gauss, Laguerre-Gauss mode families (complete basis)
 *   L4: Paraxial Helmholtz equation, beam propagation law
 *   L5: Mode decomposition, coupling efficiency, M^2 computation
 */

#ifndef GAUSSIAN_BEAM_H
#define GAUSSIAN_BEAM_H

#include "laser_physics.h"

/* ===== L1: Gaussian Beam Fundamental Parameters ===== */

/* gaussian_beam_waist: w0 = sqrt(lambda * zR / (pi * n))
 * Fundamental relation connecting waist, wavelength, Rayleigh range.
 * Theorem: For a diffraction-limited beam, w0 * theta = lambda/(pi*n). */
double gaussian_beam_waist(double wavelength, double zR, double n);

/* gaussian_beam_radius: w(z) = w0 * sqrt(1 + (z/zR)^2)
 * Transverse beam radius at distance z from waist.
 * At z=zR: w = w0*sqrt(2); at z>>zR: w ~ w0*z/zR (linear divergence). */
double gaussian_beam_radius(double z, double w0, double zR);

/* gaussian_beam_radius_alt: w(z) using wavelength directly
 * w(z) = w0 * sqrt(1 + (z*lambda/(pi*n*w0^2))^2) */
double gaussian_beam_radius_alt(double z, double w0, double wavelength, double n);

/* rayleigh_range: zR = pi * n * w0^2 / (lambda * M2)
 * Distance from waist where beam area doubles.
 * Also: zR = pi * n * w0^2 / lambda  for ideal TEM00 (M2=1).
 * The M2 factor accounts for multimode beam quality degradation. */
double rayleigh_range(double w0, double wavelength, double n, double M2);

/* gaussian_beam_radius_of_curvature: R(z) = z * (1 + (zR/z)^2)
 * Wavefront radius of curvature. R(0)=inf (planar at waist),
 * R(zR)=2*zR (minimum |R| at zR), R(inf)=z (spherical). */
double gaussian_beam_rc(double z, double zR);

/* gaussian_beam_gouy_phase: psi(z) = atan(z/zR)
 * Extra pi phase shift as beam passes through focus.
 * Total Gouy phase from -inf to +inf = pi for TEM00.
 * For TEM_mn: psi_mn(z) = (m+n+1)*atan(z/zR) */
double gaussian_beam_gouy_phase(double z, double zR);

/* gaussian_beam_divergence: theta = lambda / (pi * n * w0) for M2=1
 * Far-field half-angle divergence. More generally:
 * theta = M2 * lambda / (pi * n * w0) */
double gaussian_beam_divergence(double wavelength, double w0, double n, double M2);

/* gaussian_beam_intensity: I(r,z) = I0 * (w0^2/w(z)^2) * exp(-2r^2/w(z)^2)
 * Peak intensity on axis: I(0,z) = I0 * w0^2/w(z)^2
 * Returns intensity at (r,z) normalized by I0. */
double gaussian_beam_intensity(double r, double z, double w0, double zR);

/* gaussian_beam_power_through_aperture: fraction through radius a
 * P(a)/P_total = 1 - exp(-2*a^2/w(z)^2)
 * 86.5% of power within radius w(z); 99.97% within 2*w(z). */
double gaussian_beam_power_aperture(double a, double w);

/* gaussian_beam_peak_intensity: I_peak = 2*P / (pi * w(z)^2)
 * Peak on-axis intensity for total power P. */
double gaussian_beam_peak_intensity(double power, double w);

/* ===== L3: Higher-Order Modes ===== */

/* hermite_gaussian_mode: amplitude of TEM_mn mode at (x,y,z)
 * E_mn(x,y,z) = E0 * (w0/w(z)) * H_m(sqrt(2)*x/w(z)) * H_n(sqrt(2)*y/w(z))
 *                * exp(-(x^2+y^2)/w(z)^2) * exp(-i*k*(x^2+y^2)/(2*R(z)))
 *                * exp(i*(m+n+1)*atan(z/zR))
 * Returns normalized amplitude. H_m are Hermite polynomials. */
double hermite_gaussian_mode(int m, int n, double x, double y, double z,
                             double w0, double zR, double wavelength);

/* laguerre_gaussian_mode: amplitude of LG_pl mode at (r,phi,z)
 * E_pl(r,phi,z) = E0 * (w0/w(z)) * (sqrt(2)*r/w(z))^|l|
 *                  * L_p^|l|(2*r^2/w(z)^2) * exp(-r^2/w(z)^2)
 *                  * exp(-i*k*r^2/(2*R(z))) * exp(-i*l*phi)
 *                  * exp(i*(2*p+|l|+1)*atan(z/zR))
 * L_p^|l| are associated Laguerre polynomials. Carries orbital angular momentum. */
double laguerre_gaussian_mode(int p, int l, double r, double phi, double z,
                              double w0, double zR, double wavelength);

/* hermite_polynomial: H_n(x) via recurrence
 * H_0=1, H_1=2x, H_{n+1}=2x*H_n - 2n*H_{n-1} */
double hermite_polynomial(int n, double x);

/* laguerre_polynomial: L_p^l(x) via recurrence
 * L_0^l=1, L_1^l=1+l-x, (k+1)L_{k+1}^l=(2k+l+1-x)L_k^l-(k+l)L_{k-1}^l */
double laguerre_polynomial(int p, int l, double x);

/* ===== L5: Beam Quality and Mode Decomposition ===== */

/* beam_quality_factor_M2: M2 = pi * w0 * theta / lambda
 * Measures how many times diffraction-limited the beam is.
 * M2=1: ideal TEM00 Gaussian. M2>1: multimode or aberrated. */
double beam_quality_factor_M2(double w0, double theta, double wavelength, double n);

/* mode_coupling_efficiency: overlap integral between two Gaussian beams
 * eta = 4 / ((w1/w2 + w2/w1)^2 + (pi*w1*w2/lambda)^2 * (1/R1 - 1/R2)^2)
 * Maximum when waists and curvatures are matched. */
double mode_coupling_efficiency(double w1, double w2, double R1, double R2,
                                double wavelength);

/* gaussian_beam_focusing: lens transforms Gaussian beam
 * After a thin lens of focal length f at distance d1 from waist w01:
 * w02 = w01 * f / sqrt((d1-f)^2 + zR1^2)  (new waist size)
 * d2  = f + f^2*(d1-f)/((d1-f)^2 + zR1^2) (new waist location)
 * Returns new waist w02. d2 is output parameter. */
double gaussian_beam_focusing(double w01, double zR1, double d1, double f,
                              double *d2_out);

/* gaussian_beam_from_q: compute w and R from complex q-parameter
 * 1/q = 1/R - i*lambda/(pi*n*w^2)
 * w_out = sqrt(-lambda/(pi*n*Im(1/q))) */
void gaussian_beam_from_q(double q_real, double q_imag, double wavelength,
                          double n, double *w_out, double *R_out);

/* gaussian_beam_to_q: compute q-parameter from w and R
 * 1/q = 1/R - i*lambda/(pi*n*w^2) */
void gaussian_beam_to_q(double w, double R, double wavelength, double n,
                        double *q_real_out, double *q_imag_out);

#endif /* GAUSSIAN_BEAM_H */
