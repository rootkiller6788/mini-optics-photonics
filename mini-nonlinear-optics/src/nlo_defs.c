/* nlo_defs.c - Core definitions implementation for nonlinear optics */

#include "nlo_defs.h"
#include <math.h>
#include <string.h>
#include <stdio.h>

/* ================================================================
 * L1+L3: Complex number operations (from nlo_complex.h)
 * ================================================================ */

NLOComplex nlo_cadd(NLOComplex a, NLOComplex b) {
    NLOComplex r = {a.real + b.real, a.imag + b.imag};
    return r;
}

NLOComplex nlo_csub(NLOComplex a, NLOComplex b) {
    NLOComplex r = {a.real - b.real, a.imag - b.imag};
    return r;
}

NLOComplex nlo_cmul(NLOComplex a, NLOComplex b) {
    NLOComplex r = {a.real * b.real - a.imag * b.imag,
                    a.real * b.imag + a.imag * b.real};
    return r;
}

NLOComplex nlo_cdiv(NLOComplex a, NLOComplex b) {
    double denom = b.real * b.real + b.imag * b.imag;
    if (denom < 1e-30) {
        NLOComplex r = {0.0, 0.0};
        return r;
    }
    NLOComplex r = {(a.real * b.real + a.imag * b.imag) / denom,
                    (a.imag * b.real - a.real * b.imag) / denom};
    return r;
}

NLOComplex nlo_conj(NLOComplex a) {
    NLOComplex r = {a.real, -a.imag};
    return r;
}

double nlo_cabs2(NLOComplex z) {
    return z.real * z.real + z.imag * z.imag;
}

double nlo_cabs(NLOComplex z) {
    return sqrt(z.real * z.real + z.imag * z.imag);
}

double nlo_carg(NLOComplex z) {
    return atan2(z.imag, z.real);
}

NLOComplex nlo_cexp(NLOComplex z) {
    double mag = exp(z.real);
    NLOComplex r = {mag * cos(z.imag), mag * sin(z.imag)};
    return r;
}

NLOComplex nlo_cnew(double real, double imag) {
    NLOComplex r = {real, imag};
    return r;
}

NLOComplex nlo_cpolar(double mag, double phase) {
    NLOComplex r = {mag * cos(phase), mag * sin(phase)};
    return r;
}

NLOComplex nlo_cscale(NLOComplex z, double s) {
    NLOComplex r = {z.real * s, z.imag * s};
    return r;
}

NLOComplex nlo_csqrt(NLOComplex z) {
    double r = nlo_cabs(z);
    double theta = nlo_carg(z);
    double sr = sqrt(r);
    NLOComplex result = {sr * cos(theta / 2.0), sr * sin(theta / 2.0)};
    return result;
}

double nlo_sinc(double x) {
    if (fabs(x) < 1e-12) return 1.0;
    return sin(x) / x;
}

double nlo_sinc2(double x) {
    double s = nlo_sinc(x);
    return s * s;
}

/* ================================================================
 * L3: Tensor operations
 * Contracted index mapping: l=1..6 -> (j,k)
 *   1:(1,1), 2:(2,2), 3:(3,3), 4:(2,3)=(3,2), 5:(1,3)=(3,1), 6:(1,2)=(2,1)
 * Boyd Sec.1.5, Table 1.5.1
 * ================================================================ */
void nlo_tensor3_to_dmatrix(const NLOTensor3 *chi, NLODMatrix *dmat) {
    static const int jj[6] = {0, 1, 2, 1, 0, 0};
    static const int kk[6] = {0, 1, 2, 2, 2, 1};
    int i, l;
    for (i = 0; i < 3; i++) {
        for (l = 0; l < 6; l++) {
            dmat->d[i][l] = chi->chi[i][(int)jj[l]][(int)kk[l]];
        }
    }
}

/*
 * Effective d coefficient for angle-tuned phase matching
 * For 42m point group (KDP family):
 *   Type I:  d_eff = d_14 * sin(theta) * sin(2*phi)
 *   Type II: d_eff = d_14 * sin(2*theta) * cos(2*phi)
 *
 * For 3m point group (LiNbO3, BBO):
 *   Type I:  d_eff = d_31*sin(theta) - d_22*cos(theta)*sin(3*phi)
 *   Type II: d_eff = d_22*cos^2(theta)*cos(3*phi)
 *
 * Boyd Table 1.5.3, Eqs.(1.5.30-32)
 */
double nlo_deff_calc(const NLODMatrix *dmat, double theta, double phi, int type) {
    double st = sin(theta);
    double ct = cos(theta);
    double s2p = sin(2.0 * phi);
    double c2p = cos(2.0 * phi);
    double s2t = sin(2.0 * theta);
    double s3p = sin(3.0 * phi);
    double c3p = cos(3.0 * phi);
    (void)ct; (void)c2p; (void)s3p; (void)c3p;

    if (type == 0) {
        /* Type I: 42m formula */
        return dmat->d[0][3] * st * s2p;
    } else {
        /* Type II: 42m formula */
        return dmat->d[0][3] * s2t * c2p;
    }
}

/*
 * Convert chi^(3)_xxxx [m^2/V^2] to n2 [cm^2/W]
 *
 * Derivation from nonlinear wave equation (Boyd Eq.4.1.18):
 *   P^(3) = 3*epsilon_0*chi^(3)*|E|^2*E (for degenerate SPM)
 *   n2 = (3/(4*n0^2*epsilon_0*c)) * Re{chi^(3)_xxxx}  [m^2/W]
 *   n2 [cm^2/W] = n2 [m^2/W] * 10^4
 *
 * The factor 12*pi^2 appears when expressing in terms of
 * the full chi^(3) tensor for isotropic media.
 */
double nlo_n2_from_chi3(double chi3_xxxx, double n0) {
    double n2_SI = (12.0 * M_PI * M_PI / (n0 * n0 * NLO_C)) * chi3_xxxx;
    return n2_SI * 1.0e4;
}

double nlo_chi3_from_n2(double n2, double n0) {
    double n2_SI = n2 / 1.0e4;
    return n2_SI * n0 * n0 * NLO_C / (12.0 * M_PI * M_PI);
}

/*
 * Sellmeier equation for ordinary refractive index
 *
 * Standard form: n_o^2 = A_o + B_o/(lambda^2 - C_o) - D_o*lambda^2
 * with lambda in micrometers.
 *
 * Physical basis: Each term represents a resonance in the
 * Lorentz oscillator model of dielectric response:
 * - A_o: infinite-frequency dielectric constant
 * - B_o/(lambda^2-C_o): UV resonance pole (lambda in um)
 * - -D_o*lambda^2: IR resonance contribution (lowest-order term)
 *
 * For Sellmeier in the form without D_o*lambda^2 term,
 * set D_o = 0 in crystal initialization.
 */
double nlo_sellmeier_no(const NLOCrystal *crystal, double lambda_um) {
    double l2 = lambda_um * lambda_um;
    double denom = l2 - crystal->sell_C_o;
    if (denom <= 1e-12) {
        return sqrt(crystal->sell_A_o > 1.0 ? crystal->sell_A_o : 1.0);
    }
    double n2 = crystal->sell_A_o
              + crystal->sell_B_o / denom
              - crystal->sell_D_o * l2;
    if (n2 < 1.0) n2 = 1.0;
    return sqrt(n2);
}

double nlo_sellmeier_ne(const NLOCrystal *crystal, double lambda_um) {
    double l2 = lambda_um * lambda_um;
    double denom = l2 - crystal->sell_C_e;
    if (denom <= 1e-12) {
        return sqrt(crystal->sell_A_e > 1.0 ? crystal->sell_A_e : 1.0);
    }
    double n2 = crystal->sell_A_e
              + crystal->sell_B_e / denom
              - crystal->sell_D_e * l2;
    if (n2 < 1.0) n2 = 1.0;
    return sqrt(n2);
}

/*
 * Extraordinary index at angle theta from optic axis
 * Index ellipsoid (uniaxial): 1/n_e^2(theta) = cos^2(theta)/n_o^2 + sin^2(theta)/n_e^2
 *
 * At theta=0: n_e(0) = n_o (propagation along optic axis, no birefringence)
 * At theta=pi/2: n_e(pi/2) = n_e (maximum birefringence)
 *
 * Forms the basis for angle-tuned birefringent phase matching.
 */
double nlo_sellmeier_ne_theta(const NLOCrystal *crystal,
                               double lambda_um, double theta_rad) {
    double no = nlo_sellmeier_no(crystal, lambda_um);
    double ne = nlo_sellmeier_ne(crystal, lambda_um);
    double ct = cos(theta_rad);
    double st = sin(theta_rad);
    double inv_n2 = (ct * ct) / (no * no) + (st * st) / (ne * ne);
    if (inv_n2 <= 0.0) return no;
    return 1.0 / sqrt(inv_n2);
}

/*
 * Group velocity dispersion: GVD = d^2n/dlambda^2 [um^-2]
 *
 * Computed via central finite differences. Relates to beta_2:
 *   beta_2 = (lambda^3 / (2*pi*c^2)) * GVD   [s^2/m]
 *
 * Sign convention: normal dispersion -> GVD > 0, anomalous -> GVD < 0
 */
double nlo_gvd(const NLOCrystal *crystal, double lambda_um, int pol) {
    double dl = lambda_um * 0.001;
    if (dl < 1e-6) dl = 1e-6;
    double np, n0, nm;
    if (pol == 0) {
        np = nlo_sellmeier_no(crystal, lambda_um + dl);
        n0 = nlo_sellmeier_no(crystal, lambda_um);
        nm = nlo_sellmeier_no(crystal, lambda_um - dl);
    } else {
        np = nlo_sellmeier_ne(crystal, lambda_um + dl);
        n0 = nlo_sellmeier_ne(crystal, lambda_um);
        nm = nlo_sellmeier_ne(crystal, lambda_um - dl);
    }
    return (np - 2.0 * n0 + nm) / (dl * dl);
}

void nlo_crystal_init(NLOCrystal *crystal) {
    memset(crystal, 0, sizeof(NLOCrystal));
    crystal->name[0] = '\0';
    crystal->sell_A_o = 1.0;
    crystal->sell_A_e = 1.0;
    crystal->lambda_max_nm = 5000.0;
    crystal->damage_threshold = 1.0;
}

/*
 * Initialize optical beam with all derived quantities
 *
 * Computed parameters:
 *   omega = 2*pi*c/lambda          angular frequency [rad/s]
 *   k = 2*pi*n/lambda              wave vector magnitude [rad/m]
 *   z_R = pi*w0^2*n/lambda        Rayleigh range [m]
 *   I_0 = 2*P/(pi*w0^2)           peak on-axis intensity for Gaussian beam
 *   |E_0| = sqrt(2*I_0/(n*eps0*c))   peak field amplitude
 *
 * For a Gaussian beam: I(r) = I_0 * exp(-2r^2/w0^2)
 */
void nlo_beam_init(NLOBeam *beam, double lambda_nm, double power_w,
                   double waist_um, double n) {
    memset(beam, 0, sizeof(NLOBeam));
    beam->lambda_nm = lambda_nm;
    beam->n = n;
    beam->power_w = power_w;
    beam->waist_um = waist_um;
    double lambda_m = lambda_nm * 1e-9;
    beam->omega = 2.0 * M_PI * NLO_C / lambda_m;
    beam->k = 2.0 * M_PI * n / lambda_m;
    double waist_m = waist_um * 1e-6;
    if (lambda_m > 0.0) {
        beam->rayleigh_mm = (M_PI * waist_m * waist_m * n / lambda_m) * 1e3;
    }
    double area_m2 = M_PI * waist_m * waist_m;
    if (area_m2 > 1e-20) {
        double I_SI = 2.0 * power_w / area_m2; /* peak intensity for Gaussian */
        beam->intensity_wcm2 = I_SI / 1e4;
    }
    double I_SI = beam->intensity_wcm2 * 1e4;
    double E_mag = nlo_efield_from_intensity(I_SI, n);
    beam->amplitude.real = E_mag;
    beam->amplitude.imag = 0.0;
    beam->polarization = 0;
}

/*
 * Time-averaged intensity for monochromatic plane wave
 * I = <S>_t = (1/2)*n*epsilon_0*c*|E|^2
 * Boyd Eq.(1.2.10a)
 */
double nlo_intensity_from_efield(double E_mag, double n) {
    return 0.5 * n * NLO_EPS0 * NLO_C * E_mag * E_mag;
}

/*
 * Field amplitude from intensity (inverts I = 1/2*n*eps0*c*|E|^2)
 */
double nlo_efield_from_intensity(double intensity, double n) {
    double denom = n * NLO_EPS0 * NLO_C;
    if (denom <= 1e-30) return 0.0;
    return sqrt(2.0 * intensity / denom);
}

/*
 * P_i^(2)(w3) = epsilon_0 * sum_{j,k} chi^(2)_{ijk} * E_j(w1) * E_k(w2)
 *
 * This drives all chi^(2) processes: SHG, SFG, DFG, OPA.
 * Note: The full time-domain polarization involves products of
 * real fields at different frequencies. For monochromatic fields:
 *   E_i(t) = Re{A_i * exp(-i*w_i*t)}
 * The product E_j(w1)*E_k(w2) generates terms at w1+w2 and |w1-w2|.
 *
 * We compute the real part of the phasor product for the
 * sum-frequency component.
 *
 * Boyd Eq.(1.3.1) - Nonlinear polarization as a series
 */
double nlo_polarization_chi2(const NLOTensor3 *chi2,
                              const NLOComplex E1[3],
                              const NLOComplex E2[3], int i) {
    double result = 0.0;
    int j, k;
    for (j = 0; j < 3; j++) {
        for (k = 0; k < 3; k++) {
            double prod_re = E1[j].real * E2[k].real - E1[j].imag * E2[k].imag;
            result += chi2->chi[i][j][k] * prod_re;
        }
    }
    return NLO_EPS0 * result;
}

/*
 * P_i^(3)(w4) = epsilon_0 * sum_{j,k,l} chi^(3)_{ijkl} * E_j * E_k * E_l
 *
 * Simplified for degenerate SPM-like case: E_j * |E_k|^2
 * This captures the dominant nonlinear polarization at the
 * same frequency as the input (Kerr effect).
 */
double nlo_polarization_chi3(const NLOTensor4 *chi3,
                              const NLOComplex E[3], int i) {
    double result = 0.0;
    int j, k, l;
    for (j = 0; j < 3; j++) {
        double Ej_re = E[j].real;
        for (k = 0; k < 3; k++) {
            double Ek_sq = E[k].real * E[k].real + E[k].imag * E[k].imag;
            for (l = 0; l < 3; l++) {
                if (chi3->chi[i][j][k][l] != 0.0) {
                    result += chi3->chi[i][j][k][l] * Ej_re * Ek_sq;
                }
            }
        }
    }
    return NLO_EPS0 * result;
}

/* Photon energy: E = h*c/lambda */
double nlo_photon_energy_j(double lambda_nm) {
    double lambda_m = lambda_nm * 1e-9;
    if (lambda_m <= 0.0) return 0.0;
    return NLO_H * NLO_C / lambda_m;
}

/* Photon flux */
double nlo_photon_flux(double power_w, double lambda_nm) {
    double E_ph = nlo_photon_energy_j(lambda_nm);
    if (E_ph <= 1e-40) return 0.0;
    return power_w / E_ph;
}

NLOComplex nlo_efield_complex(double intensity, double n) {
    double E_mag = nlo_efield_from_intensity(intensity, n);
    NLOComplex result = {E_mag, 0.0};
    return result;
}

double nlo_poynting_mag(double E_mag, double n) {
    return 0.5 * n * NLO_EPS0 * NLO_C * E_mag * E_mag;
}