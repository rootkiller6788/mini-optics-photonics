/**
 * core.c -- Snell Law / Fresnel Equations / Total Internal Reflection
 * L4: Fundamental Laws of Geometrical Optics
 * Ref: Hecht "Optics" Ch.4 | Born & Wolf "Principles of Optics" Ch.1
 *
 * Knowledge points:
 *   go_snell_refraction       -- Snell law of refraction (scalar)
 *   go_snell_vector           -- Snell law (3D vector form)
 *   go_critical_angle         -- TIR critical angle threshold
 *   go_brewster_angle         -- Brewster polarization angle
 *   go_fresnel_r_s / t_s      -- Fresnel s-polarization coefficients
 *   go_fresnel_r_p / t_p      -- Fresnel p-polarization coefficients
 *   go_fresnel_full           -- Complete Fresnel (amplitude + power)
 *   go_power_reflectance      -- Power reflectance R = |r|^2
 *   go_power_transmittance    -- Power transmittance T
 *   go_normal_reflectance     -- Normal-incidence special case
 *   go_evanescent_penetration -- Evanescent wave depth under TIR
 */

#include <math.h>
#include "geometrical_optics.h"

/**
 * Snell Law of Refraction: n1*sin(th1) = n2*sin(th2).
 * Derived from Fermat principle of least time.
 * Returns th2 (rad) or -1.0 for TIR.
 */
double go_snell_refraction(double n1, double theta1, double n2)
{
    double sin_th1, sin_th2;
    if (n1 <= 0.0 || n2 <= 0.0) return -1.0;
    if (theta1 < 0.0 || theta1 > M_PI_2) return -1.0;
    sin_th1 = sin(theta1);
    sin_th2 = (n1 / n2) * sin_th1;
    if (sin_th2 > 1.0) return -1.0;
    return asin(sin_th2);
}

/**
 * Vector Snell law for 3D ray tracing.
 * v_out = (n1/n2)*(v_in-(v_in.n)n) - sqrt(1-(n1/n2)^2*(1-(v_in.n)^2))*n
 * Returns 0=ok, -1=TIR.
 */
int go_snell_vector(const double v_in[3], const double n_hat[3],
                    double n1, double n2, double v_out[3])
{
    double cos_i, ratio, disc;
    int i;
    if (!v_in || !n_hat || !v_out) return -1;
    if (n1 <= 0.0 || n2 <= 0.0) return -1;
    cos_i = -(v_in[0]*n_hat[0] + v_in[1]*n_hat[1] + v_in[2]*n_hat[2]);
    ratio = n1 / n2;
    disc = 1.0 - ratio*ratio * (1.0 - cos_i*cos_i);
    if (disc < 0.0) return -1;
    for (i = 0; i < 3; i++) {
        v_out[i] = ratio * (v_in[i] + cos_i * n_hat[i])
                   - sqrt(disc) * n_hat[i];
    }
    return 0;
}

/**
 * Critical angle for TIR: th_c = asin(n2/n1), n1 > n2.
 * Principle behind fiber optics and prism reflectors.
 */
double go_critical_angle(double n1, double n2)
{
    if (n1 <= n2) return 0.0;
    if (n1 <= 0.0) return 0.0;
    return asin(n2 / n1);
}

/**
 * Brewster angle: th_B = atan(n2/n1), where r_p = 0.
 * Reflected and refracted beams are perpendicular: th_B + th_t = 90.
 */
double go_brewster_angle(double n1, double n2)
{
    if (n1 <= 0.0 || n2 <= 0.0) return 0.0;
    return atan2(n2, n1);
}

/**
 * Fresnel s-polarization amplitude reflection:
 * r_s = (n1*cos_th1 - n2*cos_th2)/(n1*cos_th1 + n2*cos_th2)
 */
double go_fresnel_r_s(double n1, double n2, double theta1)
{
    double cos_th1, cos_th2, sin_th2;
    if (n1 <= 0.0 || n2 <= 0.0) return 0.0;
    if (theta1 < 0.0 || theta1 > M_PI_2) return 0.0;
    cos_th1 = cos(theta1);
    if (fabs(theta1) < 1e-15) return (n1 - n2) / (n1 + n2);
    sin_th2 = (n1 / n2) * sin(theta1);
    if (sin_th2 > 1.0) return -1.0;
    cos_th2 = sqrt(1.0 - sin_th2 * sin_th2);
    return (n1*cos_th1 - n2*cos_th2) / (n1*cos_th1 + n2*cos_th2);
}

/**
 * Fresnel s-polarization amplitude transmission:
 * t_s = 2*n1*cos_th1/(n1*cos_th1 + n2*cos_th2). Always positive.
 */
double go_fresnel_t_s(double n1, double n2, double theta1)
{
    double cos_th1, cos_th2, sin_th2;
    if (n1 <= 0.0 || n2 <= 0.0) return 0.0;
    if (theta1 < 0.0 || theta1 > M_PI_2) return 0.0;
    cos_th1 = cos(theta1);
    if (fabs(theta1) < 1e-15) return 2.0 * n1 / (n1 + n2);
    sin_th2 = (n1 / n2) * sin(theta1);
    if (sin_th2 > 1.0) return 0.0;
    cos_th2 = sqrt(1.0 - sin_th2 * sin_th2);
    return 2.0 * n1 * cos_th1 / (n1*cos_th1 + n2*cos_th2);
}

/**
 * Fresnel p-polarization amplitude reflection:
 * r_p = (n1*cos_th2 - n2*cos_th1)/(n1*cos_th2 + n2*cos_th1).
 * Vanishes at Brewster angle.
 */
double go_fresnel_r_p(double n1, double n2, double theta1)
{
    double cos_th1, cos_th2, sin_th2;
    if (n1 <= 0.0 || n2 <= 0.0) return 0.0;
    if (theta1 < 0.0 || theta1 > M_PI_2) return 0.0;
    cos_th1 = cos(theta1);
    if (fabs(theta1) < 1e-15) return (n1 - n2) / (n1 + n2);
    sin_th2 = (n1 / n2) * sin(theta1);
    if (sin_th2 > 1.0) return 1.0;
    cos_th2 = sqrt(1.0 - sin_th2 * sin_th2);
    return (n1*cos_th2 - n2*cos_th1) / (n1*cos_th2 + n2*cos_th1);
}

/**
 * Fresnel p-polarization amplitude transmission:
 * t_p = 2*n1*cos_th1/(n1*cos_th2 + n2*cos_th1)
 */
double go_fresnel_t_p(double n1, double n2, double theta1)
{
    double cos_th1, cos_th2, sin_th2;
    if (n1 <= 0.0 || n2 <= 0.0) return 0.0;
    if (theta1 < 0.0 || theta1 > M_PI_2) return 0.0;
    cos_th1 = cos(theta1);
    if (fabs(theta1) < 1e-15) return 2.0 * n1 / (n1 + n2);
    sin_th2 = (n1 / n2) * sin(theta1);
    if (sin_th2 > 1.0) return 0.0;
    cos_th2 = sqrt(1.0 - sin_th2 * sin_th2);
    return 2.0 * n1 * cos_th1 / (n1*cos_th2 + n2*cos_th1);
}

/**
 * Complete Fresnel coefficients: r, t, R, T for given polarization.
 * Energy conservation: R + T = 1 for lossless dielectrics.
 */
FresnelCoeff go_fresnel_full(double n1, double n2, double theta1,
                             Polarization pol)
{
    FresnelCoeff result = {0.0, 0.0, 0.0, 0.0};
    double cos_th1, cos_th2, sin_th2, r_val, t_val;
    if (n1 <= 0.0 || n2 <= 0.0) return result;
    if (theta1 < 0.0 || theta1 > M_PI_2) return result;
    cos_th1 = cos(theta1);
    if (fabs(theta1) < 1e-15) {
        r_val = (n1 - n2) / (n1 + n2);
        t_val = 2.0 * n1 / (n1 + n2);
        result.r = r_val; result.t = t_val;
        result.R = r_val * r_val;
        result.T = (n2 / n1) * t_val * t_val;
        return result;
    }
    sin_th2 = (n1 / n2) * sin(theta1);
    if (sin_th2 > 1.0) {
        result.r = (pol == POLARIZATION_P) ? 1.0 : -1.0;
        result.t = 0.0; result.R = 1.0; result.T = 0.0;
        return result;
    }
    cos_th2 = sqrt(1.0 - sin_th2 * sin_th2);
    if (pol == POLARIZATION_S) {
        r_val = (n1*cos_th1 - n2*cos_th2)/(n1*cos_th1 + n2*cos_th2);
        t_val = 2.0*n1*cos_th1/(n1*cos_th1 + n2*cos_th2);
    } else {
        r_val = (n1*cos_th2 - n2*cos_th1)/(n1*cos_th2 + n2*cos_th1);
        t_val = 2.0*n1*cos_th1/(n1*cos_th2 + n2*cos_th1);
    }
    result.r = r_val; result.t = t_val;
    result.R = r_val * r_val;
    result.T = (n2*cos_th2)/(n1*cos_th1) * t_val * t_val;
    return result;
}

double go_power_reflectance(double n1, double n2, double theta1,
                            Polarization pol) {
    return go_fresnel_full(n1, n2, theta1, pol).R;
}

double go_power_transmittance(double n1, double n2, double theta1,
                              Polarization pol) {
    return go_fresnel_full(n1, n2, theta1, pol).T;
}

/**
 * Normal-incidence reflectance: R = ((n1-n2)/(n1+n2))^2.
 * Air-glass (n=1.5): R=4.26%% per surface.
 * Silicon (n=3.5) in air: R=30.9%%.
 */
double go_normal_reflectance(double n1, double n2)
{
    double ratio;
    if (n1 <= 0.0 || n2 <= 0.0) return 0.0;
    ratio = (n1 - n2) / (n1 + n2);
    return ratio * ratio;
}

/**
 * Evanescent penetration depth under TIR:
 * d = lambda/(2*pi*sqrt(n1^2*sin^2(th1)-n2^2)).
 * For visible light at glass-air TIR: d ~ 100 nm.
 * Enables FTIR, NSOM, evanescent couplers.
 */
double go_evanescent_penetration(double lambda, double n1, double n2,
                                 double theta1)
{
    double sin_th1, n1_sin, disc;
    if (lambda <= 0.0 || n1 <= 0.0 || n2 <= 0.0) return -1.0;
    if (n1 <= n2) return -1.0;
    if (theta1 < 0.0 || theta1 > M_PI_2) return -1.0;
    sin_th1 = sin(theta1);
    n1_sin = n1 * sin_th1;
    if (n1_sin <= n2) return -1.0;
    disc = n1_sin * n1_sin - n2 * n2;
    if (disc <= 0.0) return -1.0;
    return lambda / (2.0 * M_PI * sqrt(disc));
}

/* ================================================================
 * Additional Snell/Fresnel Functions
 * ================================================================ */

/**
 * Reflectance at an interface for unpolarized light.
 * R_unpol = (R_s + R_p) / 2
 * Natural light is unpolarized; this gives the average reflectance.
 */
double go_unpolarized_reflectance(double n1, double n2, double theta1)
{
    double Rs = go_power_reflectance(n1, n2, theta1, POLARIZATION_S);
    double Rp = go_power_reflectance(n1, n2, theta1, POLARIZATION_P);
    return (Rs + Rp) / 2.0;
}

/**
 * Degree of polarization of reflected light.
 * P = |(R_s - R_p)| / (R_s + R_p)
 * At Brewster angle: P = 1 (fully polarized).
 * At normal incidence: P = 0 (unpolarized).
 */
double go_reflected_polarization_degree(double n1, double n2,
                                        double theta1)
{
    double Rs = go_power_reflectance(n1, n2, theta1, POLARIZATION_S);
    double Rp = go_power_reflectance(n1, n2, theta1, POLARIZATION_P);
    double denom = Rs + Rp;
    if (denom < 1e-15) return 0.0;
    return fabs(Rs - Rp) / denom;
}
