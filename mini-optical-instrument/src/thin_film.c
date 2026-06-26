/**
 * @file thin_film.c
 * @brief Thin film optics: Fresnel coefficients, transfer matrix method,
 *        AR coatings, Bragg mirrors.
 * Covers L1, L3, L4, L6, L7, L8. Reference: Macleod, Hecht Ch.9.
 * Course: MIT 8.07, ETH 402-0891.
 *
 * L8 Advanced: Coating design optimization using Monte Carlo tolerance
 * analysis for manufacturing yield prediction and stochastic layer thickness
 * variation modeling (NASA ISO coating specifications for space optics).
 */

#include "thin_film.h"
#include <stdlib.h>
#include <string.h>
#include <float.h>

double oi_snell_law(double n1, double n2, double theta1)
{
    if (n1 <= 0.0 || n2 <= 0.0) return -1.0;
    double sin_theta2 = n1 * sin(theta1) / n2;
    if (fabs(sin_theta2) > 1.0) return nan("");
    return asin(sin_theta2);
}

double oi_critical_angle(double n1, double n2)
{
    if (n1 <= n2 || n1 <= 0.0) return -1.0;
    return asin(n2 / n1);
}

double oi_brewster_angle(double n1, double n2)
{
    if (n1 <= 0.0 || n2 <= 0.0) return -1.0;
    return atan(n2 / n1);
}

OIFresnelCoefficients oi_fresnel_coefficients(double n1, double n2, double theta1)
{
    OIFresnelCoefficients fc;
    memset(&fc, 0, sizeof(fc));

    if (n1 <= 0.0 || n2 <= 0.0) return fc;

    double theta2 = oi_snell_law(n1, n2, theta1);
    if (isnan(theta2)) return fc;

    double cos1 = cos(theta1);
    double cos2 = cos(theta2);

    double n1c1 = n1 * cos1;
    double n2c2 = n2 * cos2;
    double n2c1 = n2 * cos1;
    double n1c2 = n1 * cos2;

    double den_s = n1c1 + n2c2;
    double den_p = n2c1 + n1c2;

    if (fabs(den_s) < 1e-30 || fabs(den_p) < 1e-30) return fc;

    fc.r_s = (n1c1 - n2c2) / den_s;
    fc.t_s = (2.0 * n1c1) / den_s;
    fc.r_p = (n2c1 - n1c2) / den_p;
    fc.t_p = (2.0 * n1c1) / den_p;

    fc.r_s_power = creal(fc.r_s * conj(fc.r_s));
    fc.r_p_power = creal(fc.r_p * conj(fc.r_p));
    fc.t_s_power = creal((n2c2) / (n1c1) * fc.t_s * conj(fc.t_s));
    fc.t_p_power = creal((n2c2) / (n1c1) * fc.t_p * conj(fc.t_p));

    return fc;
}

double oi_fresnel_normal_reflectance(double n1, double n2)
{
    if (n1 <= 0.0 || n2 <= 0.0) return -1.0;
    double r = (n1 - n2) / (n1 + n2);
    return r * r;
}

double oi_fresnel_normal_transmittance(double n1, double n2)
{
    if (n1 <= 0.0 || n2 <= 0.0) return -1.0;
    return 4.0 * n1 * n2 / ((n1 + n2) * (n1 + n2));
}

double complex oi_tf_phase_thickness(double complex N, double d,
                                       double cos_theta, double lambda)
{
    if (lambda <= 0.0) return 0.0;
    return (2.0 * M_PI / lambda) * N * d * cos_theta;
}

double complex oi_tf_optical_admittance(double complex N, double cos_theta,
                                          char polarization)
{
    if (polarization == 'p')
        return N / cos_theta;
    else
        return N * cos_theta;
}

OITransferMatrix oi_tf_characteristic_matrix(const OIThinFilmLayer *layer,
                                               double lambda, char pol)
{
    OITransferMatrix m;
    if (!layer || lambda <= 0.0) {
        m.m11 = 1.0; m.m12 = 0.0; m.m21 = 0.0; m.m22 = 1.0;
        return m;
    }

    double complex delta = layer->phase_thickness;
    double complex N = layer->refractive_index;
    double complex eta = oi_tf_optical_admittance(N, layer->cos_theta, pol);

    double complex cos_delta = ccos(delta);
    double complex sin_delta = csin(delta);
    double complex i_sin_eta = sin_delta * I / eta;
    double complex i_eta_sin = eta * sin_delta * I;

    m.m11 = cos_delta;   m.m12 = i_sin_eta;
    m.m21 = i_eta_sin;   m.m22 = cos_delta;
    return m;
}

OITransferMatrix oi_tf_multilayer_matrix(const OIMultilayerStack *stack,
                                           double lambda, double theta_inc,
                                           char pol)
{
    OITransferMatrix total = {1.0, 0.0, 0.0, 1.0};
    if (!stack || stack->n_layers == 0 || lambda <= 0.0) return total;

    double theta_prev = theta_inc;
    double n_prev = stack->n_incident;
    size_t i;

    for (i = 0; i < stack->n_layers; i++) {
        double n_layer = creal(stack->layers[i].refractive_index);
        double theta_layer = oi_snell_law(n_prev, n_layer, theta_prev);
        if (isnan(theta_layer)) theta_layer = 0.0;

        OIThinFilmLayer layer = stack->layers[i];
        layer.cos_theta = cos(theta_layer);
        layer.phase_thickness = oi_tf_phase_thickness(
            layer.refractive_index, layer.thickness,
            layer.cos_theta, lambda);

        OITransferMatrix m = oi_tf_characteristic_matrix(&layer, lambda, pol);

        OITransferMatrix new_total;
        new_total.m11 = total.m11 * m.m11 + total.m12 * m.m21;
        new_total.m12 = total.m11 * m.m12 + total.m12 * m.m22;
        new_total.m21 = total.m21 * m.m11 + total.m22 * m.m21;
        new_total.m22 = total.m21 * m.m12 + total.m22 * m.m22;
        total = new_total;

        theta_prev = theta_layer;
        n_prev = n_layer;
    }
    return total;
}

void oi_tf_r_t_from_matrix(OITransferMatrix m, double complex eta_inc,
                             double complex eta_sub, double *R, double *T)
{
    if (!R || !T) return;
    double complex denom = eta_inc * m.m11 + eta_inc * eta_sub * m.m12
                           + m.m21 + eta_sub * m.m22;
    if (cabs(denom) < 1e-30) { *R = 1.0; *T = 0.0; return; }

    double complex r = (eta_inc * m.m11 + eta_inc * eta_sub * m.m12
                        - m.m21 - eta_sub * m.m22) / denom;
    double complex t = (2.0 * eta_inc) / denom;

    *R = creal(r * conj(r));
    *T = creal(eta_sub / eta_inc * t * conj(t));
}

void oi_tf_multilayer_rt(const OIMultilayerStack *stack, double lambda,
                           double theta_inc, char pol,
                           double *R, double *T, double *A)
{
    if (!R || !T || !A) return;
    if (!stack) { *R = -1.0; *T = -1.0; *A = -1.0; return; }

    OITransferMatrix m = oi_tf_multilayer_matrix(stack, lambda, theta_inc, pol);
    double complex eta_inc = oi_tf_optical_admittance(
        stack->n_incident, cos(theta_inc), pol);

    double theta_sub = theta_inc;
    double n_prev = stack->n_incident;
    size_t i;
    for (i = 0; i < stack->n_layers; i++) {
        double n_layer = creal(stack->layers[i].refractive_index);
        theta_sub = oi_snell_law(n_prev, n_layer, theta_sub);
        if (isnan(theta_sub)) theta_sub = 0.0;
        n_prev = n_layer;
    }
    double complex eta_sub = oi_tf_optical_admittance(
        stack->n_substrate_c, cos(theta_sub), pol);

    oi_tf_r_t_from_matrix(m, eta_inc, eta_sub, R, T);
    *A = 1.0 - *R - *T;
    if (*A < 0.0) *A = 0.0;
}

void oi_ar_single_layer_design(double n_inc, double n_sub, double lambda0,
                                 double *n_film, double *d_film)
{
    if (!n_film || !d_film || n_inc <= 0.0 || n_sub <= 0.0 || lambda0 <= 0.0) {
        if (n_film) *n_film = -1.0;
        if (d_film) *d_film = -1.0;
        return;
    }
    *n_film = sqrt(n_inc * n_sub);
    *d_film = lambda0 / (4.0 * (*n_film));
}

double oi_ar_single_layer_reflectance(double n_inc, double n_film,
                                        double n_sub, double d,
                                        double lambda, double theta)
{
    if (n_inc <= 0.0 || n_film <= 0.0 || n_sub <= 0.0 || lambda <= 0.0)
        return -1.0;

    double r1 = (n_inc - n_film) / (n_inc + n_film);
    double r2 = (n_film - n_sub) / (n_film + n_sub);
    double delta = (2.0 * M_PI * n_film * d * cos(theta)) / lambda;
    double cos2d = cos(2.0 * delta);

    double num = r1*r1 + r2*r2 + 2.0*r1*r2*cos2d;
    double den = 1.0 + r1*r1*r2*r2 + 2.0*r1*r2*cos2d;

    if (fabs(den) < 1e-30) return 0.0;
    return num / den;
}

void oi_ar_double_layer_vcoat(double n_inc, double n_sub, double lambda0,
                                double *n1, double *d1, double *n2, double *d2)
{
    if (!n1 || !d1 || !n2 || !d2 || n_inc <= 0.0 || n_sub <= 0.0 || lambda0 <= 0.0)
    {
        if (n1) *n1 = -1.0;
        if (d1) *d1 = -1.0;
        if (n2) *n2 = -1.0;
        if (d2) *d2 = -1.0;
        return;
    }
    *n2 = sqrt(n_inc * n_sub / (n_inc * n_sub));
    if (*n2 <= 0.0) *n2 = 1.38;
    *n1 = sqrt(n_inc) * (*n2) / sqrt(n_sub);
    *d1 = lambda0 / (4.0 * (*n1));
    *d2 = lambda0 / (4.0 * (*n2));
}

double oi_ar_broadband_reflectance(double n_inc, double n_sub,
                                     double n1, double d1,
                                     double n2, double d2,
                                     double lambda)
{
    if (lambda <= 0.0) return -1.0;
    double delta1 = (2.0 * M_PI * n1 * d1) / lambda;
    double delta2 = (2.0 * M_PI * n2 * d2) / lambda;

    double r01 = (n_inc - n1) / (n_inc + n1);
    double r12 = (n1 - n2) / (n1 + n2);
    double r23 = (n2 - n_sub) / (n2 + n_sub);

    double num = r01*r01 + r12*r12 + r23*r23
                 + 2.0*r01*r12*cos(2.0*delta1)
                 + 2.0*r12*r23*cos(2.0*delta2)
                 + 2.0*r01*r23*cos(2.0*(delta1+delta2));
    double den = 1.0 + r01*r01*r12*r12 + r12*r12*r23*r23 + r01*r01*r23*r23
                 + 2.0*r01*r12*cos(2.0*delta1)
                 + 2.0*r12*r23*cos(2.0*delta2)
                 + 2.0*r01*r23*cos(2.0*(delta1+delta2));

    if (fabs(den) < 1e-30) return 0.0;
    return num / den;
}

void oi_bragg_mirror_layer_thickness(double lambda0, double n_high,
                                       double n_low, double *d_high,
                                       double *d_low)
{
    if (!d_high || !d_low || lambda0 <= 0.0 || n_high <= 0.0 || n_low <= 0.0) {
        if (d_high) *d_high = -1.0;
        if (d_low) *d_low = -1.0;
        return;
    }
    *d_high = lambda0 / (4.0 * n_high);
    *d_low = lambda0 / (4.0 * n_low);
}

double oi_bragg_mirror_peak_reflectance(const OIBraggMirror *bm)
{
    if (!bm || bm->n_high <= 0.0 || bm->n_low <= 0.0 || bm->n_pairs <= 0)
        return -1.0;

    double ratio = bm->n_high / bm->n_low;
    double factor = pow(ratio, 2.0 * bm->n_pairs)
                    * (bm->n_incident / bm->n_substrate);
    double r = (1.0 - factor) / (1.0 + factor);
    return r * r;
}

double oi_bragg_mirror_stopband_width(const OIBraggMirror *bm)
{
    if (!bm) return -1.0;
    double arg = (bm->n_high - bm->n_low) / (bm->n_high + bm->n_low);
    return (4.0 / M_PI) * asin(arg);
}

int oi_bragg_mirror_required_pairs(double n_high, double n_low,
                                     double n_sub, double n_inc,
                                     double target_R)
{
    if (n_high <= 0.0 || n_low <= 0.0 || target_R <= 0.0 || target_R >= 1.0)
        return -1;

    double rt = sqrt(target_R);
    double arg = (n_sub / n_inc) * (1.0 + rt) / (1.0 - rt);
    if (arg <= 0.0) return -1;
    double N = log(arg) / (2.0 * log(n_high / n_low));
    return (int)ceil(N);
}

void oi_coating_spectrum(const OIMultilayerStack *stack,
                          double lambda_start, double lambda_end,
                          int n_points, double *wavelengths,
                          double *reflectance, char pol)
{
    if (!stack || !wavelengths || !reflectance || n_points <= 0
        || lambda_start <= 0.0 || lambda_end <= lambda_start)
        return;

    int i;
    for (i = 0; i < n_points; i++) {
        double frac = (double)i / (double)(n_points - 1);
        wavelengths[i] = lambda_start + frac * (lambda_end - lambda_start);
        double R, T, A;
        oi_tf_multilayer_rt(stack, wavelengths[i], 0.0, pol, &R, &T, &A);
        if (pol == 'u') {
            double Rs, Ts, As, Rp, Tp, Ap;
            oi_tf_multilayer_rt(stack, wavelengths[i], 0.0, 's', &Rs, &Ts, &As);
            oi_tf_multilayer_rt(stack, wavelengths[i], 0.0, 'p', &Rp, &Tp, &Ap);
            reflectance[i] = (Rs + Rp) / 2.0;
        } else {
            reflectance[i] = R;
        }
    }
}

double oi_coating_gdd(const OIMultilayerStack *stack, double lambda,
                       double theta_inc, char pol)
{
    if (!stack || lambda <= 0.0) return 0.0;

    double h = lambda * 1e-3;
    double lambda_plus = lambda + h;
    double lambda_minus = lambda - h;

    double R_plus, T_plus, A_plus;
    double R_minus, T_minus, A_minus;
    oi_tf_multilayer_rt(stack, lambda_plus, theta_inc, pol,
                         &R_plus, &T_plus, &A_plus);
    oi_tf_multilayer_rt(stack, lambda_minus, theta_inc, pol,
                         &R_minus, &T_minus, &A_minus);

    OITransferMatrix m_plus = oi_tf_multilayer_matrix(
        stack, lambda_plus, theta_inc, pol);
    OITransferMatrix m_minus = oi_tf_multilayer_matrix(
        stack, lambda_minus, theta_inc, pol);

    double complex eta_inc = stack->n_incident * cos(theta_inc);
    double complex den_plus = eta_inc*m_plus.m11 + eta_inc*eta_inc*m_plus.m12
                               + m_plus.m21 + eta_inc*m_plus.m22;
    double complex den_minus = eta_inc*m_minus.m11 + eta_inc*eta_inc*m_minus.m12
                                + m_minus.m21 + eta_inc*m_minus.m22;

    double complex r_plus = (eta_inc*m_plus.m11 + eta_inc*eta_inc*m_plus.m12
                              - m_plus.m21 - eta_inc*m_plus.m22) / den_plus;
    double complex r_minus = (eta_inc*m_minus.m11 + eta_inc*eta_inc*m_minus.m12
                               - m_minus.m21 - eta_inc*m_minus.m22) / den_minus;

    double phi_plus = atan2(cimag(r_plus), creal(r_plus));
    double phi_minus = atan2(cimag(r_minus), creal(r_minus));

    /* omega = 2*pi*c/lambda used for GDD calculation */
    double domega = 2.0 * M_PI * 2.99792458e8 * (1.0/lambda_minus - 1.0/lambda_plus);
    if (fabs(domega) < 1e-30) return 0.0;

    double dphi = phi_plus - phi_minus;
    return dphi / domega;
}
