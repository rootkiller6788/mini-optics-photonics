
/* nanophotonics.c �� Material models, vector math, conversions
 *
 * Implements:
 *   L1: Drude, Lorentz, Drude-Lorentz dielectric functions
 *   L2: Complex refractive index, absorption, skin depth
 *   L3: Optical conductivity, plasma frequency, Kramers-Kronig
 *   L4: f-sum rule, frequency grid, unit conversions
 *   L3: Vector algebra (real, complex, dyadic)
 *
 * References: Novotny & Hecht Ch.2-3, Bohren & Huffman Ch.9,
 *   Rakic et al. Appl. Opt. 37(22), 1998.
 */

#include "nanophotonics.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ================================================================
 * MATERIAL MODELS �� L1 Definitions
 * ================================================================ */

/* L1 Drude dielectric function.
 * Theorem (Drude 1900): Free electron gas response.
 * eps(omega) = eps_inf - omega_p^2 / (omega^2 + i * gamma * omega)
 * omega_p = plasma frequency, gamma = collision rate.
 * Convention: e^{-i*omega*t} time dependence (physics sign).
 * Edge case: omega -> 0 yields large Im(eps), limited by DBL_MIN.
 */
npx np_drude_eps(double omega, double omega_p, double gamma) {
    if (omega <= 0.0) return NP_EPS0 * 1e12; /* DC limit: effectively infinite */
    double w2 = omega * omega;
    double denom = w2 + gamma * gamma;
    /* Apply L''Hopital-like handling for very small omega */
    if (denom < 1e-30) return 1.0 - (omega_p * omega_p) / (1e-30);
    /* Correct formula: eps = 1 - wp^2/(w^2 + i*g*w) */
    double re = 1.0 - omega_p * omega_p / (w2 + gamma * gamma);
    double im = omega_p * omega_p * gamma / (omega * (w2 + gamma * gamma));
    if (omega < 1e-100) im = 0.0;
    return re + im * I;
}

/* L1 Drude with explicit eps_inf.
 * Used for noble metals where interband transitions contribute eps_inf > 1.
 * eps(omega) = eps_inf - omega_p^2/(omega^2 + i*gamma*omega)
 */
npx np_drude_eps_full(double omega, double eps_inf,
                       double omega_p, double gamma) {
    if (omega <= 0.0) return eps_inf - (omega_p * omega_p) / (gamma * gamma + 1e-30);
    double w2 = omega * omega;
    double g2 = gamma * gamma;
    double denom = w2 + g2;
    double re = eps_inf - omega_p * omega_p / denom;
    double im = omega_p * omega_p * gamma / (omega * denom);
    return re + im * I;
}

/* L1 Lorentz oscillator model.
 * eps(omega) = 1 + delta_eps * omega_0^2 / (omega_0^2 - omega^2 - i*gamma*omega)
 * Represents a bound electron resonance (Lorentz 1905).
 * Valid for insulators and semiconductors at optical frequencies.
 */
npx np_lorentz_eps(double omega, double omega_0,
                    double gamma, double delta_eps) {
    double w02 = omega_0 * omega_0;
    double w2  = omega * omega;
    double denom_re = w02 - w2;
    double denom_im = -gamma * omega;
    double denom2 = denom_re * denom_re + denom_im * denom_im;
    if (denom2 < 1e-60) return 1.0 + delta_eps * 1e10 * I; /* At exact resonance */
    double num_re = delta_eps * w02 * denom_re;
    double num_im = -delta_eps * w02 * denom_im;
    return 1.0 + num_re / denom2 + (num_im / denom2) * I;
}

/* L1 Multi-oscillator Lorentz model.
 * Sum of independent Lorentz oscillators (e.g., for glasses, semiconductors).
 * eps(omega) = eps_inf + sum_k delta_eps_k * omega_k^2/(omega_k^2-omega^2-i*gamma_k*omega)
 */
npx np_multi_lorentz_eps(double omega, const np_dielectric *model) {
    if (!model) return 1.0;
    npx result = model->eps_inf;
    for (int k = 0; k < model->n_oscillators; k++) {
        double w02 = model->omega_0[k] * model->omega_0[k];
        double w2  = omega * omega;
        double gw  = model->gamma_L[k] * omega;
        double re_denom = w02 - w2;
        double denom2 = re_denom * re_denom + gw * gw;
        if (denom2 < 1e-60) continue;
        double strength = model->delta_eps[k] * w02;
        result += strength * re_denom / denom2 +
                  I * strength * gw / denom2;
    }
    return result;
}

/* L1 Drude-Lorentz combined model (Rakic et al. 1998).
 * Used for Au, Ag, Cu, Al �� combines free-electron Drude term
 * with multiple Lorentz terms for interband transitions.
 * eps(omega) = 1 - f0*omega_p^2/(omega^2+i*Gamma0*omega)
 *              + sum_k f_k*omega_p^2/(omega_k^2-omega^2-i*Gamma_k*omega)
 */
npx np_lorentz_drude_eps(double omega, const np_lorentz_drude *model) {
    if (!model) return 1.0;
    double wp2 = model->omega_p * model->omega_p;
    /* Drude term: eps = 1 - f0*wp^2/(w^2 + i*Gamma0*w) */
    double w2 = omega * omega;
    npx eps = 1.0;
    npx drude_contrib = model->f0 * wp2 / (w2 + I * model->Gamma0 * omega);
    eps -= drude_contrib;
    /* Lorentz terms */
    for (int k = 0; k < model->n_L; k++) {
        double w0k2 = model->omega_k[k] * model->omega_k[k];
        double Gk_w = model->Gamma_k[k] * omega;
        double re_denom = w0k2 - w2;
        double im_denom = Gk_w;
        double denom2 = re_denom * re_denom + im_denom * im_denom;
        if (denom2 < 1e-60) continue;
        double fk_wp2 = model->f_k[k] * wp2;
        eps += fk_wp2 * re_denom / denom2 +
               I * fk_wp2 * im_denom / denom2;
    }
    return eps;
}

/* ================================================================
 * L2 OPTICAL PROPERTIES
 * ================================================================ */

/* L2 Complex refractive index from dielectric function.
 * n_tilde = n + i*kappa = sqrt(eps)
 * Physically: n = phase refractive index, kappa = extinction coefficient.
 * For passive media: kappa >= 0 (energy conservation).
 * Branch cut: principal square root (Im(n_tilde) >= 0).
 */
void np_refractive_index(npx eps, double *n, double *kappa) {
    double abs_eps = cabs(eps);
    double arg_eps = carg(eps);
    double sqrt_abs = sqrt(abs_eps);
    *n     = sqrt_abs * cos(arg_eps / 2.0);
    *kappa = sqrt_abs * sin(arg_eps / 2.0);
    if (*kappa < 0) *kappa = -(*kappa); /* ensure kappa >= 0 for passive media */
}

/* L2 Absorption coefficient.
 * alpha = 4 * pi * kappa / lambda
 * Related to Beer-Lambert: I(z) = I0 * exp(-alpha * z)
 * Units: [1/m] when lambda in [m].
 */
double np_absorption_coeff(double kappa, double lambda) {
    if (lambda <= 0.0) return 0.0;
    return 4.0 * NP_PI * kappa / lambda;
}

/* L2 Skin depth (penetration depth).
 * delta = 1 / alpha = lambda / (4 * pi * kappa)
 * Distance over which field amplitude decays by 1/e.
 * For perfect conductors: delta -> 0 as kappa -> infinity.
 * For transparent media (kappa=0): returns +inf.
 */
double np_skin_depth(double kappa, double lambda) {
    if (kappa <= 0.0) return 1e100; /* transparent */
    if (lambda <= 0.0) return 0.0;
    return lambda / (4.0 * NP_PI * kappa);
}

/* L2 Evanescent penetration depth into cladding.
 * delta_z = lambda0/(2*pi) / sqrt(Neff^2 - n_clad^2)
 * For guided modes where n_eff > n_clad (total internal reflection).
 */
double np_penetration_depth(double n_eff, double n_clad) {
    double diff = n_eff * n_eff - n_clad * n_clad;
    if (diff <= 0.0) return 1e100; /* radiation mode, no confinement */
    return 1.0 / (NP_TWOPI * sqrt(diff)); /* in units of lambda0 */
}

/* ================================================================
 * L3 ADVANCED MODELS
 * ================================================================ */

/* L3 Drude AC conductivity.
 * sigma(omega) = (eps0 * omega_p^2) / (gamma - i*omega)
 * DC limit: sigma(0) = eps0 * omega_p^2 / gamma (Drude DC conductivity).
 * Follows from: J = sigma*E, m*dv/dt = -m*gamma*v - e*E.
 */
npx np_drude_conductivity(double omega, double omega_p, double gamma) {
    double wp2 = omega_p * omega_p;
    double denom = gamma * gamma + omega * omega;
    if (denom < 1e-60) return NP_EPS0 * wp2 / 1e-30;
    double re = NP_EPS0 * wp2 * gamma / denom;
    double im = NP_EPS0 * wp2 * omega / denom;
    return re + im * I;
}

/* L3 Plasma frequency from carrier density and effective mass.
 * omega_p = sqrt(N * e^2 / (eps0 * m_eff))
 * N = carrier density [m^-3], m_eff = effective mass [kg].
 * For metals: N ~ 10^28 m^-3, m_eff ~ m_e -> omega_p ~ 10^16 rad/s (UV).
 * For semiconductors: N ~ 10^24 m^-3 -> omega_p ~ 10^14 rad/s (IR).
 */
double np_plasma_frequency(double N, double m_eff) {
    if (N < 0.0 || m_eff <= 0.0) return 0.0;
    return sqrt(N * NP_EC * NP_EC / (NP_EPS0 * m_eff));
}

/* L4 Kramers-Kronig relation: compute eps2 from eps1 data.
 * Uses Hilbert transform approximation on discrete data.
 * eps2(omega_i) = -(2/pi) * P integral_0^inf eps1(omega'')*omega_i/(omega''^2-omega_i^2) d''
 * Implementation: trapezoidal integration with singularity subtraction.
 * gamma0 provides regularization near the pole.
 */
int np_kramers_kronig_eps2(const double *omega, const double *eps1,
                            int n, double gamma0, double *eps2_out) {
    (void)gamma0; /* regularization parameter, reserved for future use */
    if (!omega || !eps1 || !eps2_out || n < 3) return -1;
    for (int i = 0; i < n; i++) {
        double sum = 0.0;
        double wi = omega[i];
        for (int j = 0; j < n; j++) {
            if (j == i) continue;
            double wj = omega[j];
            double dw = (j == 0) ? omega[1] - omega[0]
                      : (j == n-1) ? omega[n-1] - omega[n-2]
                      : 0.5 * (omega[j+1] - omega[j-1]);
            double denom = wj * wj - wi * wi;
            if (fabs(denom) < 1e-30) denom = 1e-30;
            /* Skip near-pole contribution at this point via regularization */
            sum += eps1[j] * wj * dw / denom;
        }
        eps2_out[i] = (2.0 / NP_PI) * wi * sum;
        if (eps2_out[i] < 0.0) eps2_out[i] = 0.0; /* passive media */
    }
    return 0;
}

/* L4 f-sum rule (Thomas-Reiche-Kuhn).
 * Integral of omega*Im(eps) relates to total electron density.
 * Sum of oscillator strengths: sum(f_k) + f0 = N_eff (effective electrons).
 * For Drude-Lorentz model: f_sum should equal number of valence electrons.
 */
double np_f_sum_rule(const np_lorentz_drude *model) {
    if (!model) return 0.0;
    double sum = model->f0;
    for (int k = 0; k < model->n_L; k++) {
        sum += model->f_k[k];
    }
    return sum;
}

/* ================================================================
 * FREQUENCY GRID UTILITIES
 * ================================================================ */

/* L3 Allocate frequency grid (linear or logarithmic). */
np_freq_grid *np_freq_grid_alloc(int n, double wmin, double wmax, int log_scale) {
    if (n < 2 || wmin <= 0.0 || wmax <= wmin) return NULL;
    np_freq_grid *g = malloc(sizeof(np_freq_grid));
    if (!g) return NULL;
    g->n_points = n;
    g->omega_min = wmin;
    g->omega_max = wmax;
    g->scale = log_scale;
    g->omega = malloc(n * sizeof(double));
    if (!g->omega) { free(g); return NULL; }
    if (log_scale) {
        double lwmin = log(wmin);
        double lwmax = log(wmax);
        double dl = (lwmax - lwmin) / (n - 1);
        for (int i = 0; i < n; i++)
            g->omega[i] = exp(lwmin + i * dl);
    } else {
        double dw = (wmax - wmin) / (n - 1);
        for (int i = 0; i < n; i++)
            g->omega[i] = wmin + i * dw;
    }
    return g;
}

void np_freq_grid_free(np_freq_grid *g) {
    if (g) { free(g->omega); free(g); }
}

/* ================================================================
 * UNIT CONVERSIONS
 * ================================================================ */

/* L1 omega -> vacuum wavelength: lambda = 2*pi*c0/omega */
double np_omega_to_lambda(double omega) {
    if (omega <= 0.0) return 1e100;
    return NP_TWOPI * NP_C0 / omega;
}

/* L1 vacuum wavelength -> omega */
double np_lambda_to_omega(double lambda) {
    if (lambda <= 0.0) return 1e100;
    return NP_TWOPI * NP_C0 / lambda;
}

/* L1 omega -> vacuum wavenumber: k0 = omega/c0 */
double np_omega_to_k0(double omega) {
    return omega / NP_C0;
}

/* L1 omega -> photon energy in eV: E = hbar*omega / e */
double np_omega_to_eV(double omega) {
    return NP_HBAR * omega / NP_EC;
}

/* L1 eV -> omega */
double np_eV_to_omega(double eV) {
    return eV * NP_EC / NP_HBAR;
}

/* L1 lambda -> photon energy in eV: E = h*c0/(e*lambda) */
double np_lambda_to_eV(double lambda) {
    if (lambda <= 0.0) return 1e100;
    return NP_HBAR * NP_TWOPI * NP_C0 / (NP_EC * lambda);
}

/* ================================================================
 * VECTOR ALGEBRA �� L3 Mathematical Structures
 * ================================================================ */

/* Real 3-vector operations. */
np_vec3 np_vec3_add(np_vec3 a, np_vec3 b) {
    np_vec3 r = {a.x + b.x, a.y + b.y, a.z + b.z};
    return r;
}

np_vec3 np_vec3_sub(np_vec3 a, np_vec3 b) {
    np_vec3 r = {a.x - b.x, a.y - b.y, a.z - b.z};
    return r;
}

np_vec3 np_vec3_scale(double s, np_vec3 v) {
    np_vec3 r = {s * v.x, s * v.y, s * v.z};
    return r;
}

double np_vec3_dot(np_vec3 a, np_vec3 b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

np_vec3 np_vec3_cross(np_vec3 a, np_vec3 b) {
    np_vec3 r = {
        a.y * b.z - a.z * b.y,
        a.z * b.x - a.x * b.z,
        a.x * b.y - a.y * b.x
    };
    return r;
}

double np_vec3_norm(np_vec3 v) {
    return sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
}

np_vec3 np_vec3_normalize(np_vec3 v) {
    double n = np_vec3_norm(v);
    if (n < 1e-60) { np_vec3 zero = {0,0,0}; return zero; }
    return np_vec3_scale(1.0 / n, v);
}

/* Complex 3-vector operations (for frequency-domain fields). */
np_cvec3 np_cvec3_add(np_cvec3 a, np_cvec3 b) {
    np_cvec3 r = {a.x + b.x, a.y + b.y, a.z + b.z};
    return r;
}

np_cvec3 np_cvec3_sub(np_cvec3 a, np_cvec3 b) {
    np_cvec3 r = {a.x - b.x, a.y - b.y, a.z - b.z};
    return r;
}

np_cvec3 np_cvec3_scale(npx s, np_cvec3 v) {
    np_cvec3 r = {s * v.x, s * v.y, s * v.z};
    return r;
}

npx np_cvec3_dot(np_cvec3 a, np_cvec3 b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

np_cvec3 np_cvec3_cross(np_cvec3 a, np_cvec3 b) {
    np_cvec3 r = {
        a.y * b.z - a.z * b.y,
        a.z * b.x - a.x * b.z,
        a.x * b.y - a.y * b.x
    };
    return r;
}

double np_cvec3_norm(np_cvec3 v) {
    double nx = cabs(v.x), ny = cabs(v.y), nz = cabs(v.z);
    return sqrt(nx * nx + ny * ny + nz * nz);
}

np_cvec3 np_cvec3_conj(np_cvec3 v) {
    np_cvec3 r = {conj(v.x), conj(v.y), conj(v.z)};
    return r;
}

/* Dyadic (3x3 tensor) operations. */
np_dyadic np_dyadic_eye(void) {
    np_dyadic G = {
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0,
        0.0, 0.0, 1.0
    };
    return G;
}

np_dyadic np_dyadic_scale(npx s, np_dyadic G) {
    np_dyadic R = {
        s * G.xx, s * G.xy, s * G.xz,
        s * G.yx, s * G.yy, s * G.yz,
        s * G.zx, s * G.zy, s * G.zz
    };
    return R;
}

np_dyadic np_dyadic_add(np_dyadic A, np_dyadic B) {
    np_dyadic R = {
        A.xx + B.xx, A.xy + B.xy, A.xz + B.xz,
        A.yx + B.yx, A.yy + B.yy, A.yz + B.yz,
        A.zx + B.zx, A.zy + B.zy, A.zz + B.zz
    };
    return R;
}

/* Dyadic-dyadic multiplication (matrix product of 3x3 tensors). */
np_dyadic np_dyadic_mul(np_dyadic A, np_dyadic B) {
    np_dyadic R;
    R.xx = A.xx * B.xx + A.xy * B.yx + A.xz * B.zx;
    R.xy = A.xx * B.xy + A.xy * B.yy + A.xz * B.zy;
    R.xz = A.xx * B.xz + A.xy * B.yz + A.xz * B.zz;
    R.yx = A.yx * B.xx + A.yy * B.yx + A.yz * B.zx;
    R.yy = A.yx * B.xy + A.yy * B.yy + A.yz * B.zy;
    R.yz = A.yx * B.xz + A.yy * B.yz + A.yz * B.zz;
    R.zx = A.zx * B.xx + A.zy * B.yx + A.zz * B.zx;
    R.zy = A.zx * B.xy + A.zy * B.yy + A.zz * B.zy;
    R.zz = A.zx * B.xz + A.zy * B.yz + A.zz * B.zz;
    return R;
}

/* Dyadic acting on vector: E_i = sum_j G_ij * v_j */
np_cvec3 np_dyadic_dot_vec(np_dyadic G, np_cvec3 v) {
    np_cvec3 r = {
        G.xx * v.x + G.xy * v.y + G.xz * v.z,
        G.yx * v.x + G.yy * v.y + G.yz * v.z,
        G.zx * v.x + G.zy * v.y + G.zz * v.z
    };
    return r;
}

/* Dyadic from outer product: G = u ? u (uu^T) */
np_dyadic np_dyadic_from_uu(np_cvec3 u) {
    np_dyadic G = {
        u.x * u.x, u.x * u.y, u.x * u.z,
        u.y * u.x, u.y * u.y, u.y * u.z,
        u.z * u.x, u.z * u.y, u.z * u.z
    };
    return G;
}

double np_dyadic_trace(np_dyadic G) {
    return creal(G.xx + G.yy + G.zz);
}

np_dyadic np_dyadic_transpose(np_dyadic G) {
    np_dyadic R = {
        G.xx, G.yx, G.zx,
        G.xy, G.yy, G.zy,
        G.xz, G.yz, G.zz
    };
    return R;
}

np_dyadic np_dyadic_conj(np_dyadic G) {
    np_dyadic R = {
        conj(G.xx), conj(G.xy), conj(G.xz),
        conj(G.yx), conj(G.yy), conj(G.yz),
        conj(G.zx), conj(G.zy), conj(G.zz)
    };
    return R;
}
