/* quantum_polarization.c - Polarization quantum optics (L7) */
/* Stokes parameters, Poincare sphere, wave plates, polarization degree */
/* Ref: Born & Wolf Ch.1, Gerry & Knight Ch.7 */
#include "quantum_optics.h"

/* Create polarization state: |psi> = alpha|H> + beta|V> */
QOPolarization qo_polarization_create(double complex alpha, double complex beta) {
    QOPolarization pol;
    pol.alpha = alpha; pol.beta = beta;
    qo_polarization_stokes(&pol);
    return pol;
}

/* Compute Stokes parameters:
 * S0 = |alpha|^2 + |beta|^2
 * S1 = |alpha|^2 - |beta|^2
 * S2 = 2*Re(alpha* * beta)
 * S3 = 2*Im(alpha* * beta) */
void qo_polarization_stokes(QOPolarization *pol) {
    if (!pol) return;
    double a2 = creal(pol->alpha)*creal(pol->alpha) + cimag(pol->alpha)*cimag(pol->alpha);
    double b2 = creal(pol->beta)*creal(pol->beta) + cimag(pol->beta)*cimag(pol->beta);
    double complex ab = conj(pol->alpha) * pol->beta;
    pol->S0 = a2 + b2;
    pol->S1 = a2 - b2;
    pol->S2 = 2.0 * creal(ab);
    pol->S3 = 2.0 * cimag(ab);
    /* Normalize if needed: S1^2+S2^2+S3^2 <= S0^2 */
}

/* Rotate polarization by angle theta (physical rotation of coordinate axes).
 * Jones matrix: R(theta) = [cos(theta)  sin(theta)]
 *                          [-sin(theta) cos(theta)]
 * This rotates the polarization ellipse by theta. */
QOPolarization qo_polarization_rotate(const QOPolarization *pol, double theta) {
    QOPolarization out;
    if (!pol) return out;
    double c = cos(theta), s = sin(theta);
    out.alpha = c * pol->alpha + s * pol->beta;
    out.beta  = -s * pol->alpha + c * pol->beta;
    qo_polarization_stokes(&out);
    return out;
}

/* Wave retarder (phase plate) with retardation phi between fast and slow axes.
 * Jones matrix: R(phi) = [exp(i*phi/2)  0          ]
 *                        [0             exp(-i*phi/2)]
 * Half-wave plate: phi = pi. Quarter-wave plate: phi = pi/2. */
QOPolarization qo_polarization_retarder(const QOPolarization *pol, double phi) {
    QOPolarization out;
    if (!pol) return out;
    double complex eip = cos(phi/2.0) + I*sin(phi/2.0);
    double complex eim = cos(phi/2.0) - I*sin(phi/2.0);
    out.alpha = eip * pol->alpha;
    out.beta  = eim * pol->beta;
    qo_polarization_stokes(&out);
    return out;
}

/* Half-wave plate at angle theta.
 * Flips polarization: |H> <-> |V>, |R> <-> |L>. */
QOPolarization qo_polarization_hwp(const QOPolarization *pol, double theta) {
    if (!pol) { QOPolarization z = {0}; return z; }
    /* HWP at angle theta: J = [cos(2theta)  sin(2theta) ]
     *                          [sin(2theta) -cos(2theta)] */
    double c2 = cos(2.0*theta), s2 = sin(2.0*theta);
    QOPolarization out;
    out.alpha = c2 * pol->alpha + s2 * pol->beta;
    out.beta  = s2 * pol->alpha - c2 * pol->beta;
    qo_polarization_stokes(&out);
    return out;
}

/* Quarter-wave plate at angle theta.
 * Converts linear <-> circular polarization. */
QOPolarization qo_polarization_qwp(const QOPolarization *pol, double theta) {
    if (!pol) { QOPolarization z = {0}; return z; }
    /* QWP at angle theta: J = 1/sqrt(2) * [1+i*cos(2theta)  i*sin(2theta)    ]
     *                                      [i*sin(2theta)    1-i*cos(2theta)] */
    double complex c2 = cos(2.0*theta) + 0.0*I;
    double complex s2 = sin(2.0*theta) + 0.0*I;
    QOPolarization out;
    double complex J00 = (1.0 + I*c2);
    double complex J01 = I * s2;
    double complex J10 = I * s2;
    double complex J11 = (1.0 - I*c2);
    double inv_sqrt2 = 1.0 / sqrt(2.0);
    out.alpha = inv_sqrt2 * (J00 * pol->alpha + J01 * pol->beta);
    out.beta  = inv_sqrt2 * (J10 * pol->alpha + J11 * pol->beta);
    qo_polarization_stokes(&out);
    return out;
}

/* Degree of polarization: P = sqrt(S1^2 + S2^2 + S3^2) / S0.
 * P = 1 for fully polarized, P < 1 for partially polarized. */
double qo_polarization_degree(const QOPolarization *pol) {
    if (!pol || pol->S0 < 1e-15) return 0.0;
    return sqrt(pol->S1*pol->S1 + pol->S2*pol->S2 + pol->S3*pol->S3) / pol->S0;
}

/* ================================================================
 * Additional polarization operations
 * ================================================================ */

/* Horizontal polarizer (passes |H>, blocks |V>) */
QOPolarization qo_polarizer_H(const QOPolarization *pol) {
    QOPolarization out;
    if (!pol) return out;
    out.alpha = pol->alpha;
    out.beta = 0.0;
    qo_polarization_stokes(&out);
    return out;
}

/* Vertical polarizer */
QOPolarization qo_polarizer_V(const QOPolarization *pol) {
    QOPolarization out;
    if (!pol) return out;
    out.alpha = 0.0;
    out.beta = pol->beta;
    qo_polarization_stokes(&out);
    return out;
}

/* Diagonal (45 deg) polarizer */
QOPolarization qo_polarizer_D(const QOPolarization *pol) {
    QOPolarization out;
    if (!pol) return out;
    double complex sum = (pol->alpha + pol->beta) / sqrt(2.0);
    out.alpha = sum;
    out.beta = sum;
    qo_polarization_stokes(&out);
    return out;
}

/* Anti-diagonal (-45 deg) polarizer */
QOPolarization qo_polarizer_A(const QOPolarization *pol) {
    QOPolarization out;
    if (!pol) return out;
    double complex diff = (pol->alpha - pol->beta) / sqrt(2.0);
    out.alpha = diff;
    out.beta = -diff;
    qo_polarization_stokes(&out);
    return out;
}

/* Right circular polarizer */
QOPolarization qo_polarizer_R(const QOPolarization *pol) {
    QOPolarization out;
    if (!pol) return out;
    double complex sum = (pol->alpha - I*pol->beta) / sqrt(2.0);
    out.alpha = sum;
    out.beta = I * sum;
    qo_polarization_stokes(&out);
    return out;
}

/* Left circular polarizer */
QOPolarization qo_polarizer_L(const QOPolarization *pol) {
    QOPolarization out;
    if (!pol) return out;
    double complex sum = (pol->alpha + I*pol->beta) / sqrt(2.0);
    out.alpha = sum;
    out.beta = -I * sum;
    qo_polarization_stokes(&out);
    return out;
}

/* Malus' law: I = I_0 * cos^2(theta)
 * where theta is the angle between polarizer axes.
 * Quantum: |<H|theta>|^2 = cos^2(theta) */
double qo_malus_law(double I0, double theta) {
    return I0 * cos(theta) * cos(theta);
}

/* Poincare sphere coordinates from Stokes parameters:
 * x = S1/S0, y = S2/S0, z = S3/S0 */
void qo_poincare_coords(const QOPolarization *pol, double *x, double *y, double *z) {
    if (!pol || pol->S0 < 1e-15) {
        if (x) *x = 0.0;
        if (y) *y = 0.0;
        if (z) *z = 0.0;
        return;
    }
    if (x) *x = pol->S1 / pol->S0;
    if (y) *y = pol->S2 / pol->S0;
    if (z) *z = pol->S3 / pol->S0;
}

/* Polarization visibility from max and min intensities:
 * V = (I_max - I_min) / (I_max + I_min)
 * V = 1 for fully polarized, V = 0 for unpolarized. */
double qo_polarization_visibility(double I_max, double I_min) {
    double s = I_max + I_min;
    if (s < 1e-15) return 0.0;
    return (I_max - I_min) / s;
}
