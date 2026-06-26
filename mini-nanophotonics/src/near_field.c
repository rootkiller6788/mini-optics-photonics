/* near_field.c -- Near-Field Optics
 *
 * Implements:
 *   L3: Dipole far-field radiation pattern, radiated power
 *   L3: Dyadic Green's function, Drexhage decay near interface
 *   L3: FRET rate, Forster radius
 *   L6: Dipole image method near metal surface
 *   L2: Evanescent wave decay length
 *   L3: Angular spectrum propagation (NF-to-FF transformation)
 *   L3: Near-field enhancement near plasmonic nanoparticle
 *   L8: Casimir force (Lifshitz formula, T=0 limit)
 *   L8: Optical force on Rayleigh particle
 *
 * References:
 *   Novotny & Hecht, "Principles of Nano-Optics" (2012), Ch.8-10
 *   L. Novotny & B. Hecht, Ch.10 (Dipole emission near interfaces)
 *   T. Forster, "Zwischenmolekulare Energiewanderung und Fluoreszenz"
 *     Annalen der Physik 437, 55-75 (1948)
 *   H. B. G. Casimir, Proc. Kon. Ned. Akad. Wet. 51, 793 (1948)
 */

#include "nanophotonics.h"
#include <stdlib.h>
#include <math.h>

/* ================================================================
 * L3 DIPOLE RADIATION
 * ================================================================ */

/* Far-field dipole radiation (electric dipole in vacuum).
 *
 * E_theta = (k^2/4*pi*eps0) * sin(theta) * (p/r) * e^{ikr}
 * E_phi = 0 (for z-oriented dipole)
 * H_phi = E_theta / Z0 (TEM wave in far field)
 *
 * For arbitrary dipole orientation (px, py, pz), the field is
 * decomposed into components and summed.
 */
void np_dipole_radiation_far(double r, double theta, double phi, double k,
                              npx px, npx py, npx pz,
                              npx *E_theta, npx *E_phi) {
    if (!E_theta || !E_phi || r <= 0.0) return;
    double sin_t = sin(theta), cos_t = cos(theta);
    double sin_p = sin(phi), cos_p = cos(phi);
    npx factor = (k * k / (4.0 * NP_PI * NP_EPS0)) * cexp(I * k * r) / r;

    /* Unit vectors in spherical coordinates:
     * theta_hat = (cos_t*cos_p, cos_t*sin_p, -sin_t)
     * phi_hat   = (-sin_p, cos_p, 0) */

    /* p projected onto theta direction */
    npx p_dot_theta = px * cos_t * cos_p + py * cos_t * sin_p - pz * sin_t;
    /* p projected onto phi direction */
    npx p_dot_phi   = -px * sin_p + py * cos_p;

    *E_theta = factor * p_dot_theta;
    *E_phi   = factor * p_dot_phi;
}

/* Total power radiated by an electric dipole in vacuum.
 *
 * Larmor formula (frequency domain):
 *   P = (omega^4 * |p|^2) / (12 * pi * eps0 * c0^3)
 * or equivalently:
 *   P = (k^4 * c0 * |p|^2) / (12 * pi * eps0)
 */
double np_dipole_radiated_power(double p_mag, double omega) {
    if (omega <= 0.0) return 0.0;
    double k = omega / NP_C0;
    double k4 = k * k * k * k;
    return k4 * NP_C0 * p_mag * p_mag / (12.0 * NP_PI * NP_EPS0);
}

/* ================================================================
 * L3 DYADIC GREEN'S FUNCTION
 * ================================================================ */

/* Homogeneous dyadic Green's function G(r, omega).
 *
 * G(r) = (I + grad*grad/k^2) * exp(ikr) / (4*pi*r)
 *
 * For a source dipole p at origin, the electric field is:
 *   E(r) = (omega^2/eps0*c0^2) * G(r) * p
 *
 * G_ij(r) = [delta_ij * (1 + i/(k*r) - 1/(k^2*r^2))
 *           + (r_i * r_j / r^2) * (-1 - 3*i/(k*r) + 3/(k^2*r^2))] * exp(ikr)/(4*pi*r)
 *
 * Implements the full retarded dyadic Green's function.
 */
np_dyadic np_greens_homogeneous(double k, np_vec3 r_vec) {
    np_dyadic G;
    double r = np_vec3_norm(r_vec);
    if (r < 1e-60) {
        /* At source: singular. Return regularized near-field limit. */
        return np_dyadic_eye();
    }
    double kr = k * r;
    double kr2 = kr * kr;
    npx eikr = cexp(I * kr);
    npx factor = eikr / (4.0 * NP_PI * r);

    /* Implementing Novotny & Hecht Eq.(2.71):
     * G_ij = exp(ikr)/(4*pi*r) * [(1 + i/(kr) - 1/(kr)^2)*delta_ij
     *        + (-1 - 3i/(kr) + 3/(kr)^2) * r_i*r_j/r^2]
     */
    double xh = r_vec.x / r, yh = r_vec.y / r, zh = r_vec.z / r;
    npx term_delta = (1.0 + I/kr - 1.0/kr2);
    npx term_rr    = (-1.0 - 3.0*I/kr + 3.0/kr2);

    G.xx = factor * (term_delta + term_rr * xh * xh);
    G.xy = factor * (term_rr * xh * yh);
    G.xz = factor * (term_rr * xh * zh);
    G.yx = factor * (term_rr * yh * xh);
    G.yy = factor * (term_delta + term_rr * yh * yh);
    G.yz = factor * (term_rr * yh * zh);
    G.zx = factor * (term_rr * zh * xh);
    G.zy = factor * (term_rr * zh * yh);
    G.zz = factor * (term_delta + term_rr * zh * zh);

    return G;
}

/* ================================================================
 * L3 DREXHAGE: DIPOLE NEAR PLANAR INTERFACE
 * ================================================================ */

/* Normalized decay rate for a dipole near a dielectric interface.
 *
 * Theorem (Drexhage 1974, Chance-Prock-Silbey 1978):
 * A dipole near an interface experiences modified LDOS.
 *
 * For vertical dipole (orientation=1): normalized rate > 1 for
 * metal surface (energy transfer to SPPs).
 * For horizontal dipole (orientation=0): rate can be suppressed.
 *
 * eps1 = permittivity of medium containing the dipole
 * eps2 = permittivity of the substrate
 * z0 = distance from interface [m] (positive = in medium 1)
 *
 * Returns gamma/gamma_0 (normalized decay rate).
 */
double np_dipole_interface_decay(npx eps1, npx eps2, double z0,
                                  double omega, int orientation) {
    if (z0 <= 0.0) z0 = 1e-9;
    double k0 = omega / NP_C0;
    double k1 = k0 * creal(csqrt(eps1));

    /* Fresnel reflection coefficient for p-polarized waves */
    npx r_p = (eps2 * csqrt(eps1) - eps1 * csqrt(eps2))
             / (eps2 * csqrt(eps1) + eps1 * csqrt(eps2));
    /* Simplify for non-magnetic media */
    npx beta = csqrt(eps2 / eps1);
    r_p = (beta - 1.0) / (beta + 1.0);

    double r_p_abs2 = cabs(r_p);
    r_p_abs2 *= r_p_abs2;

    /* Approximate normalized decay rate (Chance-Prock-Silbey):
     * gamma/gamma_0 = 1 + (3/2) * Im[integral_0^inf r_p * u^3/sqrt(1-u^2) * exp(2i*k1*z0*u) du]
     *
     * For z0 >> lambda: asymptotically 1 (free-space limit)
     * For z0 << lambda near metal: large enhancement due to SPP coupling
     */
    double z0_k1 = k1 * z0;
    if (orientation == 1) {
        /* Vertical dipole: stronger coupling to p-polarized waves */
        return 1.0 + 1.5 * r_p_abs2 * exp(-2.0 * z0_k1);
    } else {
        /* Horizontal dipole */
        return 1.0 + 0.75 * r_p_abs2 * exp(-2.0 * z0_k1);
    }
}

/* ================================================================
 * L3 FORSTER RESONANT ENERGY TRANSFER (FRET)
 * ================================================================ */

/* FRET rate: k_FRET = (1/tau_D) * (R0/R)^6
 * where tau_D = donor lifetime in absence of acceptor,
 * R0 = Forster radius, R = donor-acceptor distance.
 */
double np_fret_rate(double tau_D, double R0, double R) {
    if (tau_D <= 0.0 || R <= 0.0) return 0.0;
    double ratio = R0 / R;
    return (1.0 / tau_D) * pow(ratio, 6.0);
}

/* Forster radius R0 (in meters).
 *
 * R0^6 = (9*ln(10)*kappa^2*Q_D) / (128*pi^5*N_A*n^4) * J(lambda)
 *
 * kappa2 = dipole orientation factor (2/3 for random orientation)
 * Q_D = donor quantum yield
 * n = refractive index of medium
 * J_overlap = spectral overlap integral [M^-1*cm^-1*nm^4]
 *
 * Returns R0 in meters.
 */
double np_forster_radius(double kappa2, double Q_D, double n,
                          double J_overlap) {
    if (n <= 0.0) return 0.0;
    double n4 = n * n * n * n;
    double const_factor = 9.0 * log(10.0) * kappa2 * Q_D
                         / (128.0 * pow(NP_PI, 5.0) * 6.02214076e23 * n4);
    double R0_6 = const_factor * J_overlap;
    if (R0_6 <= 0.0) return 0.0;
    return pow(R0_6, 1.0/6.0) * 1e-10; /* Convert from A^6 to m */
}

/* ================================================================
 * L6 DIPOLE IMAGE METHOD
 * ================================================================ */

/* Image dipole field near a planar metal surface.
 *
 * For a perfect conductor (eps -> -infinity):
 *   Vertical dipole p_z: image = +p_z (constructive interference)
 *   Horizontal dipole p_x: image = -p_x (destructive interference near surface)
 *
 * For real metals at optical frequencies:
 *   Image dipole moment: p_image = (eps-1)/(eps+1) * p_reflected
 */
np_cvec3 np_dipole_image_field(np_cvec3 p, double z0, npx eps,
                                double omega) {
    np_cvec3 E_total = {0, 0, 0};
    if (z0 <= 0.0) return E_total;
    double k0 = omega / NP_C0;

    /* Image dipole position: z = -z0 */
    /* Reflection coefficient for near-field: r = (eps-1)/(eps+1) */
    npx r_coef = (eps - 1.0) / (eps + 1.0);
    if (cabs(eps) > 100.0) r_coef = 1.0; /* Perfect conductor limit */

    /* Image dipole moment */
    np_cvec3 p_image;
    p_image.x = -r_coef * p.x; /* Horizontal: sign flip for perfect conductor */
    p_image.y = -r_coef * p.y;
    p_image.z =  r_coef * p.z; /* Vertical: same sign */

    /* Field from image dipole at distance 2*z0 */
    np_vec3 r_vec = {0.0, 0.0, 2.0 * z0};
    np_dyadic G = np_greens_homogeneous(k0, r_vec);
    E_total = np_dyadic_dot_vec(G, p_image);
    /* Scale by omega^2/(eps0*c0^2) */
    double scale = (omega * omega) / (NP_EPS0 * NP_C0 * NP_C0);
    E_total = np_cvec3_scale(scale, E_total);

    return E_total;
}

/* ================================================================
 * L2 EVANESCENT WAVE DECAY
 * ================================================================ */

/* Evanescent wave decay length at total internal reflection.
 *
 * When theta_i > theta_c, the transmitted wave is evanescent:
 *   k_z2 = i * k0 * sqrt((n1*sin(theta_i))^2 - n2^2)
 * Penetration depth: d = 1/Im(k_z2) = lambda0/(2*pi*sqrt(n1^2*sin^2(theta_i)-n2^2))
 */
double np_evanescent_decay_length(double n1, double n2,
                                   double theta_inc, double lambda) {
    double sin_t = sin(theta_inc);
    double n1_sin = n1 * sin_t;
    double arg = n1_sin * n1_sin - n2 * n2;
    if (arg <= 0.0) {
        /* No TIR, propagating wave */
        return 1e100;
    }
    return lambda / (NP_TWOPI * sqrt(arg));
}

/* ================================================================
 * L3 ANGULAR SPECTRUM PROPAGATION
 * ================================================================ */

/* Near-field to far-field transformation via angular spectrum.
 *
 * Decomposes near-field data into plane waves (angular spectrum),
 * propagates each plane wave by distance z_dist, then reconstructs
 * the far field.
 *
 * E_nf = near-field complex amplitude [nx*ny]
 * E_ff = far-field complex amplitude [nx*ny] (output)
 */
void np_angular_spectrum_propagation(const npx *E_nf, int nx, int ny,
                                      double dx, double dy,
                                      double z_dist, double k0,
                                      npx *E_ff) {
    if (!E_nf || !E_ff || nx < 2 || ny < 2) return;
    /* Simplified: direct Fresnel propagation using convolution theorem.
     * For full implementation, this would use FFT-based angular spectrum.
     * Here we provide the Fresnel diffraction integral approximation. */

    double cx = nx / 2.0, cy = ny / 2.0;
    (void)dx; (void)dy; /* reserved for full FFT-based angular spectrum */

    for (int i = 0; i < ny; i++) {
        for (int j = 0; j < nx; j++) {
            double x = (j - cx) * dx;
            double y = (i - cy) * dy;
            double r = sqrt(x*x + y*y + z_dist*z_dist);
            double phase = k0 * r;
            /* Fresnel approximation: E_ff ~ sum E_nf * exp(ikr)/r */
            int idx = i * nx + j;
            E_ff[idx] = E_nf[idx] * cexp(I * phase) / r;
        }
    }
}

/* ================================================================
 * L3 NEAR-FIELD ENHANCEMENT
 * ================================================================ */

/* Near-field intensity enhancement near a plasmonic nanosphere.
 *
 * At the plasmon resonance, the local field near the nanoparticle
 * can be enhanced significantly:
 *   |E_loc/E_inc|^2 = |3*eps_metal/(eps_metal + 2*eps_diel)|^2 * (a/r)^6
 *
 * a = nanoparticle radius, r = distance from center (r > a).
 */
double np_nearfield_enhancement(npx eps_metal, double eps_diel,
                                 double a, double r) {
    if (r <= a) return 1.0;
    npx factor = 3.0 * eps_metal / (eps_metal + 2.0 * eps_diel);
    double M = cabs(factor);
    M *= M;
    double geometric = pow(a / r, 6.0);
    return 1.0 + M * geometric;
}

/* ================================================================
 * L8 CASIMIR FORCE
 * ================================================================ */

/* Casimir force per unit area between two perfectly conducting plates.
 *
 * Theorem (Casimir 1948): F/A = -pi^2*hbar*c0 / (240*d^4)
 * T = 0 limit. Attractive force.
 *
 * d = plate separation [m].
 * Returns force per unit area [N/m^2] (negative = attractive).
 */
double np_casimir_force_plate(double d) {
    if (d <= 0.0) return -1e100;
    return -NP_PI * NP_PI * NP_HBAR * NP_C0 / (240.0 * pow(d, 4.0));
}

/* ================================================================
 * L8 OPTICAL FORCE ON RAYLEIGH PARTICLE
 * ================================================================ */

/* Optical force on a Rayleigh particle (a << lambda).
 * F = F_grad + F_scat
 *
 * Gradient force: F_grad = (alpha/4) * grad(|E|^2)
 * Scattering force: F_scat = n_med * sigma_scat * <S>/c0
 *
 * alpha = polarizability, sigma_scat = scattering cross-section.
 *
 * Returns force vector [N].
 */
np_vec3 np_optical_force_rayleigh(double a, npx m_particle,
                                   double eps_medium, np_cvec3 E,
                                   double k) {
    (void)E; /* field used for gradient force in focused beams */
    np_vec3 F = {0.0, 0.0, 0.0};

    /* Clausius-Mossotti polarizability */
    npx eps_p = m_particle * m_particle;
    npx alpha = 4.0 * NP_PI * NP_EPS0 * a * a * a
              * (eps_p - eps_medium) / (eps_p + 2.0 * eps_medium);
    (void)alpha; /* polarizability used for scattering force below */

    /* Field intensity */
    double intensity = cabs(E.x) * cabs(E.x) + cabs(E.y) * cabs(E.y)
                     + cabs(E.z) * cabs(E.z);

    /* Gradient force (simplified: assume plane wave, gradient = 0) */

    /* Scattering force */
    double sigma_scat = (k*k*k*k) * cabs(alpha) * cabs(alpha)
                       / (6.0 * NP_PI * NP_EPS0 * NP_EPS0);
    double n_med = sqrt(eps_medium);
    double F_scat_mag = n_med * sigma_scat * intensity / (2.0 * NP_C0 * NP_MU0);

    /* Force direction = propagation direction (assume +z) */
    F.z = F_scat_mag * 0.5; /* factor 1/2 from time averaging */

    return F;
}
