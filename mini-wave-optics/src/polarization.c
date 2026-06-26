/**
 * polarization.c - Jones calculus and Stokes-Mueller calculus
 *
 * L1 Definitions: Jones vector (2x1 complex), Stokes parameters (4x1 real),
 *   Mueller matrix (4x4 real), linear/circular/elliptical polarization states
 * L2 Core Concepts: Polarization transformation, depolarization, Malus's law,
 *   Brewster's angle, retarders (waveplates), polarizers
 * L3 Mathematical Structures: 2x2 complex Jones matrices, 4x4 real Mueller
 *   matrices, rotation matrices SO(2), Poincare sphere SU(2)/SO(3) mapping
 * L5 Computational Methods: Jones calculus for cascaded elements,
 *   Stokes-Mueller calculus for partially polarized light systems
 *
 * Reference:
 *   Jones, R.C. (1941) JOSA 31, 488-503
 *   Stokes, G.G. (1852) Trans. Cambridge Phil. Soc. 9, 399
 *   Mueller, H. (1948) JOSA 38, 661
 *   Goldstein, D. "Polarized Light" 3rd ed., Ch.5-9
 *   Hecht "Optics" 5th ed., sec8.13
 *   Born & Wolf "Principles of Optics" 7th ed., sec1.4
 */

#include "wave_optics.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================
 * Jones vector operations
 * ============================================================ */

/**
 * jones_vector_create - Create a Jones vector
 *
 * @math J = [E_x, E_y]^T = [|E_x| e^{i phi_x}, |E_y| e^{i phi_y}]^T
 *
 * @complexity O(1)
 */
WO_JonesVector jones_vector_create(double complex Ex, double complex Ey)
{
    WO_JonesVector J;
    J.Ex = Ex;
    J.Ey = Ey;
    return J;
}

/**
 * jones_intensity - Intensity from Jones vector
 *
 * @math I = |E_x|^2 + |E_y|^2
 *
 * For a normalized Jones vector, I = 1.
 *
 * @complexity O(1)
 */
double jones_intensity(const WO_JonesVector *J)
{
    if (!J) return 0.0;
    return creal(J->Ex) * creal(J->Ex) + cimag(J->Ex) * cimag(J->Ex)
         + creal(J->Ey) * creal(J->Ey) + cimag(J->Ey) * cimag(J->Ey);
}

/**
 * jones_normalize - Normalize a Jones vector to unit intensity
 *
 * J_norm = J / sqrt(|E_x|^2 + |E_y|^2)
 *
 * If intensity is zero, returns the zero vector.
 *
 * @complexity O(1)
 */
WO_JonesVector jones_normalize(const WO_JonesVector *J)
{
    WO_JonesVector out = {0.0, 0.0};
    if (!J) return out;

    double intensity_val = jones_intensity(J);
    if (intensity_val < 1e-30) return out;

    double inv_sqrt = 1.0 / sqrt(intensity_val);
    out.Ex = J->Ex * inv_sqrt;
    out.Ey = J->Ey * inv_sqrt;
    return out;
}

/**
 * jones_linear_polarizer - Jones matrix for ideal linear polarizer
 *
 * Transmission axis at angle phi from horizontal:
 *
 * @math P(phi) = [ cos^2(phi)       sin(phi)cos(phi) ]
 *                 [ sin(phi)cos(phi) sin^2(phi)       ]
 *
 * This is a projection operator: P^2 = P (idempotent).
 * Eigenvalue 1: light polarized along transmission axis
 * Eigenvalue 0: light polarized perpendicular (blocked completely)
 *
 * Reference: Hecht sec8.13, Goldstein sec5.1
 *
 * @complexity O(1)
 */
void jones_linear_polarizer(double phi, double m[2][2])
{
    double c = cos(phi);
    double s = sin(phi);
    m[0][0] = c * c;
    m[0][1] = c * s;
    m[1][0] = c * s;
    m[1][1] = s * s;
}

/**
 * jones_waveplate - Jones matrix for a retarder (waveplate)
 *
 * Fast axis at angle phi, retardance delta:
 *
 * W(phi, delta) = R(-phi) diag(1, e^{i delta}) R(phi)
 *
 * Quarter-wave plate (QWP): delta = pi/2 (90 degrees)
 *   Converts linear to circular (and vice versa) when input at 45 deg
 *
 * Half-wave plate (HWP): delta = pi (180 degrees)
 *   Rotates linear polarization by 2*angle between input and fast axis
 *
 * Reference: Hecht sec8.7, Goldstein sec5.3
 *
 * @complexity O(1)
 */
void jones_waveplate(double phi, double delta, double m[2][2])
{
    double c = cos(phi);
    double s = sin(phi);
    double complex eid = cexp(I * delta);

    /* W = R(-phi) * diag(1, e^{i delta}) * R(phi) */
    /* R(phi) = [c, -s; s, c] (passive rotation) */
    /* Explicit matrix multiplication: */
    double c2 = c * c;
    double s2 = s * s;
    double cs = c * s;

    m[0][0] = c2 + s2 * eid;
    m[0][1] = cs * (1.0 - eid);
    m[1][0] = cs * (1.0 - eid);
    m[1][1] = s2 + c2 * eid;
}

/**
 * jones_rotator - Jones matrix for polarization rotator
 *
 * Rotation of the polarization ellipse by angle theta:
 *
 * @math R(theta) = [ cos(theta)  -sin(theta) ]
 *                   [ sin(theta)   cos(theta) ]
 *
 * This is the active rotation of the E-field vector. Optical activity
 * in chiral media (e.g., sugar solution, quartz) produces this effect
 * with rotation angle proportional to path length.
 *
 * Reference: Hecht sec8.4
 *
 * @complexity O(1)
 */
void jones_rotator(double theta, double m[2][2])
{
    double c = cos(theta);
    double s = sin(theta);
    m[0][0] = c;  m[0][1] = -s;
    m[1][0] = s;  m[1][1] =  c;
}

/**
 * jones_apply_matrix - Apply 2x2 Jones matrix to a Jones vector
 *
 * @math J_out = M . J_in
 *
 * @complexity O(4)
 */
WO_JonesVector jones_apply_matrix(const double m[2][2],
                                   const WO_JonesVector *J)
{
    WO_JonesVector out = {0.0, 0.0};
    if (!J) return out;

    out.Ex = m[0][0] * J->Ex + m[0][1] * J->Ey;
    out.Ey = m[1][0] * J->Ex + m[1][1] * J->Ey;
    return out;
}

/* ============================================================
 * Stokes vector operations
 * ============================================================ */

/**
 * jones_to_stokes - Convert Jones vector to Stokes parameters
 *
 * @math S0 = |E_x|^2 + |E_y|^2 = I
 * @math S1 = |E_x|^2 - |E_y|^2 = Q
 * @math S2 = 2 Re(E_x E_y*)      = U
 * @math S3 = -2 Im(E_x E_y*)     = V (right-circular = +V convention)
 *
 * Note: The sign of V (S3) convention varies. We use:
 *   V > 0 for right-circular polarization (most common convention).
 *   Some texts (Born & Wolf, Jackson) use V > 0 for left-circular.
 *
 * Reference: Hecht sec8.13.1
 *
 * @complexity O(1)
 */
WO_StokesVector jones_to_stokes(const WO_JonesVector *J)
{
    WO_StokesVector S = {0.0, 0.0, 0.0, 0.0};
    if (!J) return S;

    double Ex2 = creal(J->Ex) * creal(J->Ex) + cimag(J->Ex) * cimag(J->Ex);
    double Ey2 = creal(J->Ey) * creal(J->Ey) + cimag(J->Ey) * cimag(J->Ey);

    /* E_x E_y* = (Re_x + i Im_x)(Re_y - i Im_y) */
    double re_x = creal(J->Ex), im_x = cimag(J->Ex);
    double re_y = creal(J->Ey), im_y = cimag(J->Ey);
    double ExEy_star_re = re_x * re_y + im_x * im_y;
    double ExEy_star_im = im_x * re_y - re_x * im_y;

    S.I_total = Ex2 + Ey2;
    S.Q = Ex2 - Ey2;
    S.U = 2.0 * ExEy_star_re;
    S.V = -2.0 * ExEy_star_im;  /* Right-circular: V > 0 */
    return S;
}

/**
 * stokes_to_jones - Convert Stokes parameters to Jones vector
 *
 * Only valid for fully polarized light (P = 1, i.e., I^2 = Q^2 + U^2 + V^2).
 * For P < 1, returns the fully polarized component.
 *
 * Decomposition:
 *   E_x = sqrt((I+Q)/2)
 *   E_y = sqrt((I-Q)/2) * e^{i delta}
 *   where delta = atan2(V, U)
 *
 * @complexity O(1)
 */
WO_JonesVector stokes_to_jones(const WO_StokesVector *S)
{
    WO_JonesVector J = {0.0, 0.0};
    if (!S || S->I_total <= 0.0) return J;

    /* Ensure valid Stokes parameters */
    double I_val = S->I_total;
    double Q_val = S->Q;
    if (fabs(Q_val) > I_val) Q_val = copysign(I_val, Q_val);

    double Ex_mag = sqrt((I_val + Q_val) * 0.5);
    double Ey_mag = sqrt((I_val - Q_val) * 0.5);

    double delta = atan2(S->V, S->U);

    J.Ex = Ex_mag + 0.0 * I;
    J.Ey = Ey_mag * cexp(I * delta);
    return J;
}

/**
 * stokes_degree_of_polarization - Degree of polarization
 *
 * @math P = sqrt(Q^2 + U^2 + V^2) / I,   P in [0, 1]
 *
 * P = 1: completely polarized
 * P = 0: unpolarized
 * 0 < P < 1: partially polarized
 *
 * The unpolarized fraction: 1 - P
 *
 * @complexity O(1)
 */
double stokes_degree_of_polarization(const WO_StokesVector *S)
{
    if (!S || S->I_total <= 0.0) return 0.0;
    double p = sqrt(S->Q * S->Q + S->U * S->U + S->V * S->V) / S->I_total;
    if (p > 1.0) p = 1.0;
    return p;
}

/**
 * stokes_angle_of_polarization - Azimuth of polarization ellipse
 *
 * @math psi = (1/2) atan2(U, Q)
 *
 * This is the angle of the major axis of the polarization ellipse
 * measured from the horizontal. Range: [-pi/2, pi/2]
 *
 * For linear polarization, this is the orientation angle.
 * For circular polarization, psi is undefined (any angle has same intensity).
 *
 * @complexity O(1)
 */
double stokes_angle_of_polarization(const WO_StokesVector *S)
{
    if (!S) return 0.0;
    return 0.5 * atan2(S->U, S->Q);
}

/**
 * stokes_ellipticity_angle - Ellipticity angle from Stokes parameters
 *
 * @math chi = (1/2) arcsin(V/I)
 *
 * chi = 0: linear polarization
 * chi = +pi/4: right-circular
 * chi = -pi/4: left-circular
 * |chi| < pi/4: elliptical
 *
 * The ellipticity is e = |tan(chi)|.
 *
 * @complexity O(1)
 */
double stokes_ellipticity_angle(const WO_StokesVector *S)
{
    if (!S || S->I_total <= 0.0) return 0.0;
    double ratio = S->V / S->I_total;
    if (ratio > 1.0) ratio = 1.0;
    if (ratio < -1.0) ratio = -1.0;
    return 0.5 * asin(ratio);
}

/* ============================================================
 * Mueller matrix operations
 * ============================================================ */

/**
 * mueller_identity - Identity Mueller matrix
 *
 * M = diag(1, 1, 1, 1) -- no change to Stokes vector
 *
 * @complexity O(1)
 */
void mueller_identity(WO_MuellerMatrix *M)
{
    if (!M) return;
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            M->m[i][j] = (i == j) ? 1.0 : 0.0;
}

/**
 * mueller_linear_polarizer - Mueller matrix for ideal linear polarizer
 *
 * Transmission axis at angle theta from horizontal.
 *
 * @math M_LP(theta) = (1/2) *
 *   [ 1        cos(2t)  sin(2t)  0 ]
 *   [ cos(2t)  cos^2     sin cos  0 ]
 *   [ sin(2t)  sin cos   sin^2    0 ]
 *   [ 0        0         0        0 ]
 *
 * Reference: Goldstein sec8.6
 *
 * @complexity O(1)
 */
void mueller_linear_polarizer(double theta, WO_MuellerMatrix *M)
{
    if (!M) return;
    double c2 = cos(2.0 * theta);
    double s2 = sin(2.0 * theta);
    double c2sq = c2 * c2;
    double s2sq = s2 * s2;
    double c2s2 = c2 * s2;

    M->m[0][0] = 0.5;  M->m[0][1] = c2 * 0.5;  M->m[0][2] = s2 * 0.5;  M->m[0][3] = 0.0;
    M->m[1][0] = c2 * 0.5;  M->m[1][1] = 0.5 * c2sq;  M->m[1][2] = 0.5 * c2s2;  M->m[1][3] = 0.0;
    M->m[2][0] = s2 * 0.5;  M->m[2][1] = 0.5 * c2s2;  M->m[2][2] = 0.5 * s2sq;  M->m[2][3] = 0.0;
    M->m[3][0] = 0.0;       M->m[3][1] = 0.0;        M->m[3][2] = 0.0;        M->m[3][3] = 0.0;
}

/**
 * mueller_waveplate - Mueller matrix for retarder
 *
 * Fast axis at angle phi, retardance delta.
 *
 * The Mueller matrix for a linear retarder:
 * M(phi, delta) relates S_in to S_out, accounting for the phase shift
 * delta between fast and slow axis components.
 *
 * @complexity O(1)
 */
void mueller_waveplate(double phi, double delta, WO_MuellerMatrix *M)
{
    if (!M) return;
    double c = cos(2.0 * phi);
    double s = sin(2.0 * phi);
    double cos_d = cos(delta);
    double sin_d = sin(delta);

    mueller_identity(M);  /* Start from identity */
    M->m[1][1] = c * c + s * s * cos_d;
    M->m[1][2] = c * s * (1.0 - cos_d);
    M->m[1][3] = s * sin_d;
    M->m[2][1] = c * s * (1.0 - cos_d);
    M->m[2][2] = s * s + c * c * cos_d;
    M->m[2][3] = -c * sin_d;
    M->m[3][1] = -s * sin_d;
    M->m[3][2] = c * sin_d;
    M->m[3][3] = cos_d;
}

/**
 * mueller_apply - Apply Mueller matrix to Stokes vector
 *
 * @math S_out = M . S_in
 *
 * @complexity O(16)
 */
WO_StokesVector mueller_apply(const WO_MuellerMatrix *M,
                               const WO_StokesVector *Sin)
{
    WO_StokesVector Sout = {0.0, 0.0, 0.0, 0.0};
    if (!M || !Sin) return Sout;

    double in[4] = {Sin->I_total, Sin->Q, Sin->U, Sin->V};
    double out[4] = {0.0, 0.0, 0.0, 0.0};

    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            out[i] += M->m[i][j] * in[j];

    Sout.I_total = out[0];
    Sout.Q = out[1];
    Sout.U = out[2];
    Sout.V = out[3];
    return Sout;
}

/**
 * mueller_mul - Multiply two Mueller matrices: M = M1 * M2
 *
 * @math M_out = M1 . M2 (matrix product, order: M1 applied after M2)
 *
 * @complexity O(64)
 */
void mueller_mul(const WO_MuellerMatrix *M1, const WO_MuellerMatrix *M2,
                  WO_MuellerMatrix *Mout)
{
    if (!M1 || !M2 || !Mout) return;

    WO_MuellerMatrix tmp;
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            double sum = 0.0;
            for (int k = 0; k < 4; k++)
                sum += M1->m[i][k] * M2->m[k][j];
            tmp.m[i][j] = sum;
        }
    }
    memcpy(Mout, &tmp, sizeof(WO_MuellerMatrix));
}

/* ============================================================
 * Malus's law and Brewster's angle
 * ============================================================ */

/**
 * malus_law - Malus's law: intensity after perfect polarizer
 *
 * @math I = I0 cos^2(theta)
 *
 * where theta is the angle between the incident polarization direction
 * (after an initial polarizer) and the transmission axis of the analyzer.
 *
 * This is one of the most fundamental results in polarization optics,
 * discovered by Etienne-Louis Malus in 1809 while observing sunlight
 * reflected from a window through a calcite crystal.
 *
 * Reference: Malus (1809), Hecht sec8.2.1
 *
 * @complexity O(1)
 */
double malus_law(double I0, double theta)
{
    if (I0 < 0.0) I0 = 0.0;
    double c = cos(theta);
    return I0 * c * c;
}

/**
 * brewster_angle - Brewster's angle (polarizing angle)
 *
 * @math theta_B = arctan(n2 / n1)
 *
 * At Brewster's angle, p-polarized (TM) light has zero reflectance.
 * The reflected beam is purely s-polarized (TE).
 * The refracted and reflected rays are perpendicular:
 *   theta_B + theta_t = 90 degrees
 *
 * This is the principle behind Brewster windows in lasers and
 * polarizing beamsplitters.
 *
 * Reference: Brewster (1815), Hecht sec4.6.2
 *
 * @complexity O(1)
 */
double brewster_angle(double n1, double n2)
{
    if (n1 <= 0.0) return 0.0;
    return atan(n2 / n1);
}
