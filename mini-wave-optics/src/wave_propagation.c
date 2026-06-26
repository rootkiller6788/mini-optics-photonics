/**
 * wave_propagation.c - Core wave evaluation and parameter functions
 *
 * L1 Definitions: Plane wave, spherical wave, cylindrical wave, standing
 *   wave, evanescent wave evaluation functions.
 * L2 Core Concepts: Superposition, wavefront geometry, phase and group
 *   velocity, diffraction regime classification via Fresnel number.
 * L4 Fundamental Laws: Wave equation solutions in 1D, 2D (cylindrical),
 *   and 3D (spherical).
 *
 * Reference:
 *   Hecht "Optics" 5th ed., Ch.2 - Wave Motion
 *   Born & Wolf "Principles of Optics" 7th ed., Ch.1
 *   Jackson "Classical Electrodynamics" 3rd ed., Ch.7
 *   MIT 8.07 - Electromagnetism II
 *   MIT 8.03 - Waves and Vibrations
 */

#include "wave_optics.h"
#include <math.h>
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================
 * wo_wave_params_init - Initialize wave parameters struct
 *
 * Given amplitude A, wave vector (kx,ky,kz), angular frequency omega,
 * and initial phase phi0, compute all derived parameters.
 *
 * derived:
 *   wavelength = 2pi/|k|
 *   frequency = omega/(2pi)
 *   period = 1/frequency = 2pi/omega
 *
 * @complexity O(1)
 * ============================================================ */
void wo_wave_params_init(WO_WaveParams *p, double complex A,
                          double kx, double ky, double kz,
                          double omega, double phi0)
{
    if (!p) return;
    double kmag = sqrt(kx*kx + ky*ky + kz*kz);
    p->amplitude  = A;
    p->kx = kx; p->ky = ky; p->kz = kz;
    p->omega      = omega;
    p->phi0       = phi0;
    p->wavelength = (kmag > 0.0) ? (2.0 * M_PI / kmag) : INFINITY;
    p->frequency  = omega / (2.0 * M_PI);
    p->period     = (omega > 0.0) ? (2.0 * M_PI / omega) : INFINITY;
    p->type       = WO_WAVE_PLANE;
}

/* ============================================================
 * wave_value_1d - Evaluate 1D scalar plane wave
 *
 * @math psi(x,t) = A exp[i(kx - omega t + phi0)]
 *
 * The simplest monochromatic traveling wave solution of the 1D wave
 * equation: d^2 psi/dx^2 = (1/v^2) d^2 psi/dt^2
 *
 * @param params Wave parameters (k = kx for 1D)
 * @param x      Position [m]
 * @param t      Time [s]
 * @return       Complex field value psi(x,t)
 * @complexity   O(1)
 * ============================================================ */
double complex wave_value_1d(const WO_WaveParams *params, double x, double t)
{
    if (!params) return 0.0;
    double phase = params->kx * x - params->omega * t + params->phi0;
    return params->amplitude * cexp(I * phase);
}

/* ============================================================
 * wave_value_3d - Evaluate 3D scalar wave at r=(x,y,z) and time t
 *
 * @math psi(r,t) = A exp[i(kx x + ky y + kz z - omega t + phi0)]
 *
 * This is the fundamental plane-wave solution of the 3D wave equation.
 * Surfaces of constant phase are planes perpendicular to k.
 *
 * @complexity O(1)
 * ============================================================ */
double complex wave_value_3d(const WO_WaveParams *params,
                              double x, double y, double z, double t)
{
    if (!params) return 0.0;
    double phase = params->kx * x + params->ky * y + params->kz * z
                 - params->omega * t + params->phi0;
    return params->amplitude * cexp(I * phase);
}

/* ============================================================
 * wave_irradiance - Time-averaged irradiance from complex amplitude
 *
 * @math I = (1/2) n c epsilon0 |E|^2
 *
 * For scalar waves in vacuum (n=1): I is proportional to |psi|^2.
 * The factor 1/2 comes from time-averaging cos^2(omega t) over one period.
 *
 * @param amplitude Complex field amplitude
 * @param n         Refractive index of medium
 * @return          Time-averaged irradiance [W/m^2]
 * @complexity      O(1)
 * ============================================================ */
double wave_irradiance(double complex amplitude, double n)
{
    if (n <= 0.0) n = 1.0;
    double abs_sq = creal(amplitude) * creal(amplitude)
                  + cimag(amplitude) * cimag(amplitude);
    return 0.5 * n * WO_C * WO_EPS0 * abs_sq;
}

/* ============================================================
 * wave_intensity - Relative intensity (normalized)
 *
 * @math I_rel = |A|^2 = (Re A)^2 + (Im A)^2
 *
 * This is the square of the complex modulus, proportional to the
 * physical irradiance but without the 1/2 c epsilon0 n factor.
 * Most useful for normalized diffraction/interference patterns.
 *
 * @complexity O(1)
 * ============================================================ */
double wave_intensity(double complex amplitude)
{
    return creal(amplitude) * creal(amplitude)
         + cimag(amplitude) * cimag(amplitude);
}

/* ============================================================
 * wave_phase - Extract wrapped phase from complex amplitude
 *
 * @math phi = atan2(Im{psi}, Re{psi}), range: [-pi, pi]
 *
 * Careful: the atan2 branch cut is along the negative real axis.
 * For psi = 0, the phase is undefined; we return 0.0.
 *
 * @complexity O(1)
 * ============================================================ */
double wave_phase(double complex amplitude)
{
    if (creal(amplitude) == 0.0 && cimag(amplitude) == 0.0)
        return 0.0;
    return atan2(cimag(amplitude), creal(amplitude));
}

/* ============================================================
 * spherical_wave_3d - Outgoing spherical wave
 *
 * @math psi(r,t) = (A/r) exp[i(kr - omega t + phi0)]
 *
 * Solution of 3D wave equation in spherical coordinates with spherical
 * symmetry. Amplitude decays as 1/r to conserve energy flux through
 * spheres of increasing radius (energy proportional to r^2 |psi|^2).
 *
 * Singular at r=0 (source point). We clamp r to >= 1e-15.
 * Valid in far-field (kr >> 1).
 *
 * Reference: Hecht sec2.5, Jackson sec9.1
 *
 * @complexity O(1)
 * ============================================================ */
double complex spherical_wave_3d(double r, double t,
                                  const WO_WaveParams *params)
{
    if (!params) return 0.0;
    double r_safe = fabs(r);
    if (r_safe < 1e-15) r_safe = 1e-15;
    double kmag = sqrt(params->kx * params->kx
                     + params->ky * params->ky
                     + params->kz * params->kz);
    double phase = kmag * r_safe - params->omega * t + params->phi0;
    return (params->amplitude / r_safe) * cexp(I * phase);
}

/* ============================================================
 * cylindrical_wave_2d - Outgoing cylindrical wave
 *
 * @math psi(rho,t) = (A/sqrt(rho)) exp[i(k rho - omega t + phi0)]
 *
 * Solution of 2D wave equation in cylindrical coordinates.
 * Amplitude decays as 1/sqrt(rho) (energy conservation in 2D).
 * The asymptotic form of the Hankel function H_0^(1)(k rho) for k rho >> 1.
 *
 * Reference: Born & Wolf sec8.6, Graf's addition theorem
 *
 * @complexity O(1)
 * ============================================================ */
double complex cylindrical_wave_2d(double rho, double t,
                                    const WO_WaveParams *params)
{
    if (!params) return 0.0;
    double rho_safe = fabs(rho);
    if (rho_safe < 1e-15) rho_safe = 1e-15;
    double kmag = sqrt(params->kx * params->kx
                     + params->ky * params->ky
                     + params->kz * params->kz);
    double phase = kmag * rho_safe - params->omega * t + params->phi0;
    return (params->amplitude / sqrt(rho_safe)) * cexp(I * phase);
}

/* ============================================================
 * standing_wave_1d - 1D standing wave from counter-propagating waves
 *
 * @math psi(x,t) = 2A cos(kx + phi0/2) e^{-i omega t}
 *
 * Created by superposition of +x and -x traveling waves of equal
 * amplitude. This is the normal mode of a cavity or a string fixed
 * at both ends.
 *
 * Nodes (zero displacement) at: kx + phi0/2 = (n + 1/2) pi
 * Antinodes (maximum) at:        kx + phi0/2 = n pi
 *
 * Reference: Hecht sec2.6, French "Vibrations and Waves" Ch.5
 *
 * @complexity O(1)
 * ============================================================ */
double complex standing_wave_1d(const WO_WaveParams *params,
                                 double x, double t)
{
    if (!params) return 0.0;
    double spatial_part = 2.0 * cabs(params->amplitude)
                        * cos(params->kx * x + params->phi0 * 0.5);
    double phase = -params->omega * t + params->phi0 * 0.5;
    return spatial_part * cexp(I * phase);
}

/* ============================================================
 * evanescent_wave_1d - Evanescent wave (exponential decay)
 *
 * @math psi(x,t) = A exp(-kappa x) exp[i(kx - omega t + phi0)]
 *
 * Occurs when k is complex: total internal reflection, waveguides
 * below cutoff, tunneling barriers. The field decays exponentially
 * in the direction perpendicular to the interface.
 *
 * Penetration depth: delta = 1/kappa (1/e decay length)
 *
 * Reference: Hecht sec4.7, Jackson sec7.4
 *
 * @complexity O(1)
 * ============================================================ */
double complex evanescent_wave_1d(double x, double t, double k,
                                   double kappa, double omega, double phi0)
{
    if (kappa < 0.0) kappa = 0.0;
    double decay = exp(-kappa * x);
    double phase = k * x - omega * t + phi0;
    return decay * cexp(I * phase);
}

/* ============================================================
 * wave_vector_magnitude - Wavenumber |k|
 *
 * @math |k| = sqrt(kx^2 + ky^2 + kz^2) = 2pi/lambda
 *
 * @complexity O(1)
 * ============================================================ */
double wave_vector_magnitude(double kx, double ky, double kz)
{
    return sqrt(kx*kx + ky*ky + kz*kz);
}

/* ============================================================
 * wavelength_from_k - Wavelength from wavenumber
 *
 * @math lambda = 2pi / k
 *
 * Returns INFINITY for k -> 0 (DC / static field).
 *
 * @complexity O(1)
 * ============================================================ */
double wavelength_from_k(double k)
{
    if (k <= 0.0) return INFINITY;
    return 2.0 * M_PI / k;
}

/* ============================================================
 * k_from_wavelength - Wavenumber from wavelength
 *
 * @math k = 2pi / lambda
 *
 * @complexity O(1)
 * ============================================================ */
double k_from_wavelength(double lambda)
{
    if (lambda <= 0.0) return INFINITY;
    return 2.0 * M_PI / lambda;
}

/* ============================================================
 * frequency_from_omega - Frequency from angular frequency
 *
 * @math nu = omega / (2pi)
 *
 * @complexity O(1)
 * ============================================================ */
double frequency_from_omega(double omega)
{
    return omega / (2.0 * M_PI);
}

/* ============================================================
 * omega_from_wavelength - Angular frequency from wavelength (vacuum)
 *
 * @math omega = 2pi c / lambda
 *
 * Uses vacuum speed of light. For media, omega is unchanged but
 * k = omega * n / c.
 *
 * @complexity O(1)
 * ============================================================ */
double omega_from_wavelength(double lambda)
{
    if (lambda <= 0.0) return INFINITY;
    return 2.0 * M_PI * WO_C / lambda;
}

/* ============================================================
 * wave_velocity_phase - Phase velocity
 *
 * @math v_p = omega / k
 *
 * Speed at which surfaces of constant phase propagate.
 * In vacuum, v_p = c. In a medium with refractive index n,
 * v_p = c / n.
 *
 * For anomalous dispersion, v_p can exceed c (this does NOT
 * violate causality; information travels at group velocity).
 *
 * @complexity O(1)
 * ============================================================ */
double wave_velocity_phase(double omega, double k)
{
    if (k == 0.0) return INFINITY;
    return omega / k;
}

/* ============================================================
 * wave_velocity_group - Group velocity
 *
 * @math v_g = d omega / d k
 *
 * Speed at which the envelope of a wave packet propagates.
 * This is the speed of energy/information transport.
 *
 * For free space: v_g = v_p = c.
 * For dispersive media, the derivative d omega/dk must be supplied
 * from the specific dispersion relation.
 *
 * @param domega_dk Derivative of dispersion relation
 * @complexity O(1)
 * ============================================================ */
double wave_velocity_group(double domega_dk)
{
    return domega_dk;
}

/* ============================================================
 * fresnel_number - Fresnel number for diffraction classification
 *
 * @math N_F = a^2 / (lambda z)
 *
 * Criterion for diffraction regime:
 *   N_F << 1 : Fraunhofer (far-field) - Fourier transform relation
 *   N_F  ~ 1 : Fresnel (near-field)   - Fresnel integrals needed
 *   N_F >> 1 : Geometrical optics limit
 *
 * @param a      Characteristic aperture size [m]
 * @param lambda Wavelength [m]
 * @param z      Propagation distance [m]
 * @return       Fresnel number N_F (dimensionless)
 * @complexity   O(1)
 * ============================================================ */
double fresnel_number(double a, double lambda, double z)
{
    if (lambda <= 0.0 || z <= 0.0) return INFINITY;
    return (a * a) / (lambda * z);
}

/* ============================================================
 * wo_classify_diffraction - Classify diffraction regime
 *
 * N_F < 0.1 => Fraunhofer (error < 1% in phase approximation)
 * N_F >= 0.1 => Fresnel
 *
 * Reference: Goodman sec4.2
 *
 * @complexity O(1)
 * ============================================================ */
WO_DiffractionRegion wo_classify_diffraction(double N_F)
{
    if (N_F < 0.1) return WO_DIFFR_FRAUNHOFER;
    if (N_F < 10.0) return WO_DIFFR_FRESNEL;
    return WO_DIFFR_TRANSITION;
}

/* ============================================================
 * critical_distance - Distance where Fresnel number equals 1
 *
 * @math z_c = a^2 / lambda
 *
 * For z >> z_c, Fraunhofer approximation is valid.
 * For z << z_c, Fresnel diffraction is necessary.
 *
 * Example: a=1 mm, lambda=500 nm => z_c = 2 m
 *          a=1 cm, lambda=500 nm => z_c = 200 m
 *
 * @complexity O(1)
 * ============================================================ */
double critical_distance(double a, double lambda)
{
    if (lambda <= 0.0) return INFINITY;
    return (a * a) / lambda;
}
