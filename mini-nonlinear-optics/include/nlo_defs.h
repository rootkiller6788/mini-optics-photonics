#ifndef NLO_DEFS_H
#define NLO_DEFS_H

#include "nlo_complex.h"
#include <stddef.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/*
 * nlo_defs.h - Core definitions for nonlinear optics
 * Physical constants, tensor types, crystal/beam structures
 * Course: MIT 8.07, Boyd Nonlinear Optics 4th ed.
 */

/* === Physical Constants (CODATA 2018) === */
#define NLO_C      2.99792458e8
#define NLO_EPS0   8.8541878128e-12
#define NLO_MU0    1.25663706212e-6
#define NLO_H      6.62607015e-34
#define NLO_HBAR   1.054571817e-34
#define NLO_KB     1.380649e-23
#define NLO_EC     1.602176634e-19
#define NLO_ME     9.1093837015e-31
#define NLO_Z0     376.730313668

/*
 * L1: Tensor Rank-3 for chi^(2) (3x3x3 tensor)
 * Contracted notation d_il: 3x6 matrix
 * l=1..6 maps (j,k): 1=xx,2=yy,3=zz,4=yz=zy,5=xz=zx,6=xy=yx
 * Full Kleinman symmetry reduces independent components
 */
#define NLO_TENSOR_R3_SIZE 27

typedef struct {
    double chi[3][3][3];
} NLOTensor3;

typedef struct {
    double d[3][6];
} NLODMatrix;

void nlo_tensor3_to_dmatrix(const NLOTensor3 *chi, NLODMatrix *dmat);
double nlo_deff_calc(const NLODMatrix *dmat, double theta, double phi, int type);

/*
 * L1: Tensor Rank-4 for chi^(3) (3x3x3x3 tensor)
 * Isotropic media: chi^(3)_{xxxx}, chi^(3)_{xxyy}=chi^(3)_{xxxx}/3
 * Relation to n2: n2 = (12*pi^2/(n0^2*c)) * chi^(3)_{xxxx} * 10^4
 */
typedef struct {
    double chi[3][3][3][3];
} NLOTensor4;

double nlo_n2_from_chi3(double chi3_xxxx, double n0);
double nlo_chi3_from_n2(double n2, double n0);

/* L1: NLOCrystal - anisotropic crystal data */
typedef struct {
    char  name[32];
    int   crystal_system;
    int   crystal_class;
    int   symmetry_ops;
    NLOTensor3 chi2;
    NLODMatrix dmat;
    double sell_A_o, sell_B_o, sell_C_o, sell_D_o, sell_E_o;
    double sell_A_e, sell_B_e, sell_C_e, sell_D_e, sell_E_e;
    double lambda_min_nm, lambda_max_nm;
    double damage_threshold;
    double thermal_cond;
    double dn_dT_o, dn_dT_e;
} NLOCrystal;

double nlo_sellmeier_no(const NLOCrystal *crystal, double lambda_um);
double nlo_sellmeier_ne(const NLOCrystal *crystal, double lambda_um);
double nlo_sellmeier_ne_theta(const NLOCrystal *crystal, double lambda_um, double theta_rad);
double nlo_gvd(const NLOCrystal *crystal, double lambda_um, int pol);
void nlo_crystal_init(NLOCrystal *crystal);

/* L1: NLOBeam - optical beam parameters */
typedef struct {
    double lambda_nm;
    double omega;
    double k;
    double n;
    double power_w;
    double intensity_wcm2;
    double waist_um;
    double rayleigh_mm;
    double pulse_duration_fs;
    double pulse_energy_j;
    double rep_rate_hz;
    NLOComplex amplitude;
    int    polarization;
} NLOBeam;

void nlo_beam_init(NLOBeam *beam, double lambda_nm, double power_w,
                   double waist_um, double n);
double nlo_intensity_from_efield(double E_mag, double n);
double nlo_efield_from_intensity(double intensity, double n);

/* L2: Nonlinear polarization */
double nlo_polarization_chi2(const NLOTensor3 *chi2,
                              const NLOComplex E1[3],
                              const NLOComplex E2[3], int i);
double nlo_polarization_chi3(const NLOTensor4 *chi3,
                              const NLOComplex E[3], int i);

/* L2: Photonic utilities */
double nlo_photon_energy_j(double lambda_nm);
double nlo_photon_flux(double power_w, double lambda_nm);
NLOComplex nlo_efield_complex(double intensity, double n);
double nlo_poynting_mag(double E_mag, double n);

#endif /* NLO_DEFS_H */
