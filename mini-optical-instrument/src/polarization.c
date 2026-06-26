/**
 * @file polarization.c
 * @brief Polarization optics: Jones/Mueller calculus, Stokes parameters,
 *        Malus law, wave plates, Poincare sphere.
 * Covers L1, L3, L4, L6. Reference: Goldstein, Hecht Ch.8, Born & Wolf.
 * Course: MIT 8.07, Caltech Ph 135, Oxford CMT.
 */

#include "polarization.h"
#include <stdlib.h>
#include <string.h>
#include <float.h>

/* ================================================================
 * L1: Jones Vector Constructors
 * ================================================================ */

OIJonesVector oi_jones_linear(double theta)
{
    OIJonesVector j;
    j.ex = cos(theta) + 0.0 * I;
    j.ey = sin(theta) + 0.0 * I;
    return j;
}

OIJonesVector oi_jones_rcp(void)
{
    OIJonesVector j;
    j.ex = 1.0 / sqrt(2.0) + 0.0 * I;
    j.ey = 0.0 + (1.0 / sqrt(2.0)) * I;
    return j;
}

OIJonesVector oi_jones_lcp(void)
{
    OIJonesVector j;
    j.ex = 1.0 / sqrt(2.0) + 0.0 * I;
    j.ey = 0.0 - (1.0 / sqrt(2.0)) * I;
    return j;
}

OIJonesVector oi_jones_elliptical(double chi, double delta)
{
    OIJonesVector j;
    j.ex = cos(chi) + 0.0 * I;
    j.ey = sin(chi) * cos(delta) + sin(chi) * sin(delta) * I;
    return j;
}

OIJonesVector oi_jones_normalize(OIJonesVector j)
{
    double intensity = oi_jones_intensity(j);
    if (intensity < DBL_EPSILON) {
        OIJonesVector zero = {0.0 + 0.0*I, 0.0 + 0.0*I};
        return zero;
    }
    double scale = 1.0 / sqrt(intensity);
    j.ex *= scale;
    j.ey *= scale;
    return j;
}

double oi_jones_intensity(OIJonesVector j)
{
    double ex2 = creal(j.ex) * creal(j.ex) + cimag(j.ex) * cimag(j.ex);
    double ey2 = creal(j.ey) * creal(j.ey) + cimag(j.ey) * cimag(j.ey);
    return ex2 + ey2;
}

double oi_jones_phase_difference(OIJonesVector j)
{
    double phase_x = atan2(cimag(j.ex), creal(j.ex));
    double phase_y = atan2(cimag(j.ey), creal(j.ey));
    return phase_y - phase_x;
}

/* ================================================================
 * L3: Jones Matrix Constructors
 * ================================================================ */

OIJonesMatrix oi_jones_identity(void)
{
    OIJonesMatrix m;
    m.m11 = 1.0 + 0.0 * I;  m.m12 = 0.0 + 0.0 * I;
    m.m21 = 0.0 + 0.0 * I;  m.m22 = 1.0 + 0.0 * I;
    return m;
}

OIJonesMatrix oi_jones_polarizer(double theta)
{
    OIJonesMatrix m;
    double c = cos(theta);
    double s = sin(theta);
    m.m11 = c * c + 0.0 * I;
    m.m12 = c * s + 0.0 * I;
    m.m21 = c * s + 0.0 * I;
    m.m22 = s * s + 0.0 * I;
    return m;
}

OIJonesMatrix oi_jones_waveplate(double retardance, double fast_axis)
{
    OIJonesMatrix m;
    double c = cos(fast_axis);
    double s = sin(fast_axis);
    double complex ei_delta = cos(retardance) + sin(retardance) * I;
    m.m11 = c*c + s*s * ei_delta;
    m.m12 = c*s * (1.0 - ei_delta);
    m.m21 = c*s * (1.0 - ei_delta);
    m.m22 = s*s + c*c * ei_delta;
    return m;
}

OIJonesMatrix oi_jones_qwp(double fast_axis)
{
    return oi_jones_waveplate(M_PI_2, fast_axis);
}

OIJonesMatrix oi_jones_hwp(double fast_axis)
{
    return oi_jones_waveplate(M_PI, fast_axis);
}

OIJonesMatrix oi_jones_rotator(double angle)
{
    OIJonesMatrix m;
    m.m11 = cos(angle) + 0.0 * I;   m.m12 = sin(angle) + 0.0 * I;
    m.m21 = -sin(angle) + 0.0 * I;  m.m22 = cos(angle) + 0.0 * I;
    return m;
}

OIJonesMatrix oi_jones_diattenuator(double px, double py)
{
    OIJonesMatrix m;
    m.m11 = px + 0.0 * I;  m.m12 = 0.0 + 0.0 * I;
    m.m21 = 0.0 + 0.0 * I; m.m22 = py + 0.0 * I;
    return m;
}

OIJonesVector oi_jones_apply(OIJonesMatrix m, OIJonesVector v)
{
    OIJonesVector out;
    out.ex = m.m11 * v.ex + m.m12 * v.ey;
    out.ey = m.m21 * v.ex + m.m22 * v.ey;
    return out;
}

OIJonesMatrix oi_jones_compose(OIJonesMatrix m1, OIJonesMatrix m2)
{
    OIJonesMatrix m;
    m.m11 = m1.m11 * m2.m11 + m1.m12 * m2.m21;
    m.m12 = m1.m11 * m2.m12 + m1.m12 * m2.m22;
    m.m21 = m1.m21 * m2.m11 + m1.m22 * m2.m21;
    m.m22 = m1.m21 * m2.m12 + m1.m22 * m2.m22;
    return m;
}

OIJonesMatrix oi_jones_fresnel_reflection(double rs, double rp)
{
    OIJonesMatrix m;
    m.m11 = rs + 0.0 * I;  m.m12 = 0.0 + 0.0 * I;
    m.m21 = 0.0 + 0.0 * I; m.m22 = rp + 0.0 * I;
    return m;
}

/* ================================================================
 * L4: Malus Law (1809)
 * ================================================================ */

double oi_malus_law(double i0, double angle_rad)
{
    if (i0 < 0.0) return -1.0;
    double c = cos(angle_rad);
    return i0 * c * c;
}

double oi_malus_two_polarizers(double i0, double theta_polarizer,
                                double theta_analyzer)
{
    if (i0 < 0.0) return -1.0;
    double delta = theta_analyzer - theta_polarizer;
    double c = cos(delta);
    return 0.5 * i0 * c * c;
}

double oi_malus_three_polarizers(double i0, double t1, double t2, double t3)
{
    if (i0 < 0.0) return -1.0;
    double c12 = cos(t2 - t1);
    double c23 = cos(t3 - t2);
    return i0 * c12 * c12 * c23 * c23;
}

double oi_extinction_ratio(double t_parallel, double t_crossed)
{
    if (t_parallel <= 0.0 || t_crossed <= 0.0) return -1.0;
    return t_parallel / t_crossed;
}

double oi_degree_of_polarization(OIStokesVector s)
{
    if (s.s0 <= 0.0) return -1.0;
    double pol_sq = s.s1*s.s1 + s.s2*s.s2 + s.s3*s.s3;
    double p = sqrt(pol_sq) / s.s0;
    if (p > 1.0) p = 1.0;
    return p;
}

/* ================================================================
 * L1: Stokes Vector Methods
 * ================================================================ */

OIStokesVector oi_stokes_unpolarized(double intensity)
{
    OIStokesVector s;
    s.s0 = intensity; s.s1 = 0.0; s.s2 = 0.0; s.s3 = 0.0;
    return s;
}

OIStokesVector oi_stokes_linear(double intensity, double theta)
{
    OIStokesVector s;
    s.s0 = intensity;
    s.s1 = intensity * cos(2.0 * theta);
    s.s2 = intensity * sin(2.0 * theta);
    s.s3 = 0.0;
    return s;
}

OIStokesVector oi_stokes_rcp(double intensity)
{
    OIStokesVector s;
    s.s0 = intensity; s.s1 = 0.0; s.s2 = 0.0; s.s3 = intensity;
    return s;
}

OIStokesVector oi_stokes_lcp(double intensity)
{
    OIStokesVector s;
    s.s0 = intensity; s.s1 = 0.0; s.s2 = 0.0; s.s3 = -intensity;
    return s;
}

OIStokesVector oi_stokes_from_jones(OIJonesVector j)
{
    OIStokesVector s;
    double ex_r = creal(j.ex), ex_i = cimag(j.ex);
    double ey_r = creal(j.ey), ey_i = cimag(j.ey);
    s.s0 = ex_r*ex_r + ex_i*ex_i + ey_r*ey_r + ey_i*ey_i;
    s.s1 = (ex_r*ex_r + ex_i*ex_i) - (ey_r*ey_r + ey_i*ey_i);
    s.s2 = 2.0 * (ex_r*ey_r + ex_i*ey_i);
    s.s3 = 2.0 * (ex_r*ey_i - ex_i*ey_r);
    return s;
}

OIStokesVector oi_stokes_normalize(OIStokesVector s)
{
    if (s.s0 <= 0.0) {
        OIStokesVector zero = {0.0, 0.0, 0.0, 0.0};
        return zero;
    }
    s.s1 /= s.s0; s.s2 /= s.s0; s.s3 /= s.s0; s.s0 = 1.0;
    return s;
}

/* ================================================================
 * L3: Mueller Matrix Methods
 * ================================================================ */

OIMuellerMatrix oi_mueller_identity(void)
{
    OIMuellerMatrix m;
    memset(&m, 0, sizeof(m));
    m.m[0][0] = 1.0; m.m[1][1] = 1.0; m.m[2][2] = 1.0; m.m[3][3] = 1.0;
    return m;
}

OIMuellerMatrix oi_mueller_polarizer(double theta)
{
    OIMuellerMatrix m;
    double c2 = cos(2.0 * theta), s2 = sin(2.0 * theta);
    m.m[0][0] = 0.5;        m.m[0][1] = 0.5 * c2;
    m.m[0][2] = 0.5 * s2;   m.m[0][3] = 0.0;
    m.m[1][0] = 0.5 * c2;   m.m[1][1] = 0.5 * c2 * c2;
    m.m[1][2] = 0.5 * c2 * s2; m.m[1][3] = 0.0;
    m.m[2][0] = 0.5 * s2;   m.m[2][1] = 0.5 * c2 * s2;
    m.m[2][2] = 0.5 * s2 * s2; m.m[2][3] = 0.0;
    m.m[3][0] = 0.0; m.m[3][1] = 0.0; m.m[3][2] = 0.0; m.m[3][3] = 0.0;
    return m;
}

OIMuellerMatrix oi_mueller_waveplate(double retardance, double fast_axis)
{
    OIMuellerMatrix m;
    double c2 = cos(2.0 * fast_axis), s2 = sin(2.0 * fast_axis);
    double cd = cos(retardance), sd = sin(retardance);
    m.m[0][0] = 1.0; m.m[0][1]=0.0; m.m[0][2]=0.0; m.m[0][3]=0.0;
    m.m[1][0] = 0.0; m.m[1][1] = c2*c2 + s2*s2*cd;
    m.m[1][2] = c2*s2*(1.0-cd); m.m[1][3] = -s2*sd;
    m.m[2][0] = 0.0; m.m[2][1] = c2*s2*(1.0-cd);
    m.m[2][2] = s2*s2 + c2*c2*cd; m.m[2][3] = c2*sd;
    m.m[3][0] = 0.0; m.m[3][1] = s2*sd;
    m.m[3][2] = -c2*sd; m.m[3][3] = cd;
    return m;
}

OIMuellerMatrix oi_mueller_diattenuator(double k1, double k2, double axis_angle)
{
    OIMuellerMatrix m;
    double c2 = cos(2.0 * axis_angle), s2 = sin(2.0 * axis_angle);
    double sum = k1 + k2, diff = k1 - k2;
    double gm = 2.0 * sqrt(k1 * k2);
    m.m[0][0] = 0.5 * sum; m.m[0][1] = 0.5 * diff * c2;
    m.m[0][2] = 0.5 * diff * s2; m.m[0][3] = 0.0;
    m.m[1][0] = 0.5 * diff * c2;
    m.m[1][1] = 0.5 * (sum * c2*c2 + gm * s2*s2);
    m.m[1][2] = 0.5 * (sum - gm) * c2 * s2; m.m[1][3] = 0.0;
    m.m[2][0] = 0.5 * diff * s2;
    m.m[2][1] = 0.5 * (sum - gm) * c2 * s2;
    m.m[2][2] = 0.5 * (sum * s2*s2 + gm * c2*c2); m.m[2][3] = 0.0;
    m.m[3][0] = 0.0; m.m[3][1]=0.0; m.m[3][2]=0.0; m.m[3][3]=0.5*gm;
    return m;
}

OIMuellerMatrix oi_mueller_depolarizer(double factor)
{
    if (factor < 0.0) factor = 0.0;
    if (factor > 1.0) factor = 1.0;
    OIMuellerMatrix m;
    memset(&m, 0, sizeof(m));
    m.m[0][0] = 1.0;
    double d = 1.0 - factor;
    m.m[1][1] = d; m.m[2][2] = d; m.m[3][3] = d;
    return m;
}

OIStokesVector oi_mueller_apply(OIMuellerMatrix m, OIStokesVector s)
{
    OIStokesVector out;
    out.s0 = m.m[0][0]*s.s0 + m.m[0][1]*s.s1 + m.m[0][2]*s.s2 + m.m[0][3]*s.s3;
    out.s1 = m.m[1][0]*s.s0 + m.m[1][1]*s.s1 + m.m[1][2]*s.s2 + m.m[1][3]*s.s3;
    out.s2 = m.m[2][0]*s.s0 + m.m[2][1]*s.s1 + m.m[2][2]*s.s2 + m.m[2][3]*s.s3;
    out.s3 = m.m[3][0]*s.s0 + m.m[3][1]*s.s1 + m.m[3][2]*s.s2 + m.m[3][3]*s.s3;
    return out;
}

OIMuellerMatrix oi_mueller_compose(OIMuellerMatrix m1, OIMuellerMatrix m2)
{
    OIMuellerMatrix out;
    int i, j, k;
    for (i = 0; i < 4; i++)
        for (j = 0; j < 4; j++) {
            out.m[i][j] = 0.0;
            for (k = 0; k < 4; k++)
                out.m[i][j] += m1.m[i][k] * m2.m[k][j];
        }
    return out;
}
OIMuellerMatrix oi_mueller_from_jones(OIJonesMatrix jm)
{
    OIMuellerMatrix m;
    double complex J11=jm.m11, J12=jm.m12, J21=jm.m21, J22=jm.m22;
    double complex c11=conj(J11), c12=conj(J12), c21=conj(J21), c22=conj(J22);
    m.m[0][0]=0.5*creal(J11*c11+J12*c12+J21*c21+J22*c22);
    m.m[0][1]=0.5*creal(J11*c11-J12*c12+J21*c21-J22*c22);
    m.m[0][2]=0.5*creal(J11*c12+J12*c11+J21*c22+J22*c21);
    m.m[0][3]=0.5*cimag(J11*c12+J12*c11+J21*c22+J22*c21);
    m.m[1][0]=0.5*creal(J11*c11+J12*c12-J21*c21-J22*c22);
    m.m[1][1]=0.5*creal(J11*c11-J12*c12-J21*c21+J22*c22);
    m.m[1][2]=0.5*creal(J11*c12+J12*c11-J21*c22-J22*c21);
    m.m[1][3]=0.5*cimag(J11*c12+J12*c11-J21*c22-J22*c21);
    m.m[2][0]=0.5*creal(J11*c21+J21*c11+J12*c22+J22*c12);
    m.m[2][1]=0.5*creal(J11*c21+J21*c11-J12*c22-J22*c12);
    m.m[2][2]=0.5*creal(J11*c22+J22*c11+J12*c21+J21*c12);
    m.m[2][3]=0.5*cimag(J11*c22+J22*c11+J12*c21+J21*c12);
    m.m[3][0]=0.5*cimag(J11*c21+J21*c11+J12*c22+J22*c12);
    m.m[3][1]=0.5*cimag(J11*c21+J21*c11-J12*c22-J22*c12);
    m.m[3][2]=0.5*cimag(J11*c22+J22*c11+J12*c21+J21*c12);
    m.m[3][3]=0.5*creal(J11*c22+J22*c11-J12*c21-J21*c12);
    return m;
}

OIPolarizationEllipse oi_polarization_ellipse(OIJonesVector j)
{
    OIPolarizationEllipse ell;
    OIStokesVector s = oi_stokes_from_jones(j);
    if (s.s0 < DBL_EPSILON) { memset(&ell,0,sizeof(ell)); return ell; }
    ell.orientation = 0.5 * atan2(s.s2, s.s1);
    double sin2c = s.s3 / s.s0;
    if (sin2c > 1.0) sin2c = 1.0;
    if (sin2c < -1.0) sin2c = -1.0;
    ell.ellipticity = 0.5 * asin(sin2c);
    if (s.s3 > DBL_EPSILON) ell.handedness = 1.0;
    else if (s.s3 < -DBL_EPSILON) ell.handedness = -1.0;
    else ell.handedness = 0.0;
    double a_sq = s.s0 * (1.0 + cos(2.0*ell.ellipticity)) / 2.0;
    double b_sq = s.s0 * (1.0 - cos(2.0*ell.ellipticity)) / 2.0;
    ell.major_axis = sqrt(a_sq);
    ell.minor_axis = sqrt(b_sq);
    if (ell.handedness < 0) ell.minor_axis = -ell.minor_axis;
    return ell;
}

double oi_polarization_azimuth(OIStokesVector s) { return 0.5*atan2(s.s2,s.s1); }

double oi_polarization_ellipticity_angle(OIStokesVector s)
{
    if (s.s0 <= 0.0) return 0.0;
    double sin2c = s.s3/s.s0;
    if (sin2c > 1.0) sin2c=1.0;
    if (sin2c < -1.0) sin2c=-1.0;
    return 0.5*asin(sin2c);
}

double oi_waveplate_retardance(double dn, double d, double lam)
{
    if (lam<=0.0||d<0.0) return -1.0;
    return (2.0*M_PI*dn*d)/lam;
}

double oi_qwp_thickness(double lam, double dn)
{
    if (lam<=0.0||fabs(dn)<DBL_EPSILON) return -1.0;
    return lam/(4.0*fabs(dn));
}

double oi_hwp_thickness(double lam, double dn)
{
    if (lam<=0.0||fabs(dn)<DBL_EPSILON) return -1.0;
    return lam/(2.0*fabs(dn));
}

int oi_waveplate_order(double dn, double d, double lam)
{
    if (lam<=0.0) return -1;
    return (int)floor(fabs(dn)*d/lam);
}

double oi_waveplate_thermal_sensitivity(double dn, double dndT, double d,
                                         double alpha, double lam)
{
    if (lam<=0.0) return 0.0;
    return (2.0*M_PI/lam)*(d*dndT + dn*d*alpha);
}

OIPoincarePoint oi_poincare_from_stokes(OIStokesVector s)
{
    OIPoincarePoint p;
    if (s.s0<=0.0) { p.longitude=0.0; p.latitude=0.0; p.radius=0.0; return p; }
    p.longitude = atan2(s.s2, s.s1);
    double sl = s.s3/s.s0;
    if (sl>1.0) sl=1.0;
    if (sl<-1.0) sl=-1.0;
    p.latitude = asin(sl);
    double r2 = s.s1*s.s1+s.s2*s.s2+s.s3*s.s3;
    p.radius = sqrt(r2)/s.s0;
    if (p.radius>1.0) p.radius=1.0;
    return p;
}

OIPoincarePoint oi_poincare_orthogonal(OIPoincarePoint p)
{
    OIPoincarePoint o;
    o.longitude = p.longitude + M_PI;
    if (o.longitude > M_PI) o.longitude -= 2.0*M_PI;
    o.latitude = -p.latitude;
    o.radius = p.radius;
    return o;
}
