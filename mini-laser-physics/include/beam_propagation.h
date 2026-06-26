/**
 * beam_propagation.h - ABCD Matrix Optics & Beam Propagation Methods
 * ==================================================================
 * References:
 *   - Kogelnik & Li (1966), Proc. IEEE 54, 1312-1329
 *   - Siegman Ch. 15 (ABCD matrices), Ch. 16-17 (beam propagation)
 *   - Fox & Li (1961), Bell Syst. Tech. J. 40, 453
 *   - Feit & Fleck (1978), Appl. Opt. 17, 3990 (BPM)
 *
 * Knowledge:
 *   L1: ABCD elements, free-space, lens, mirror matrices
 *   L2: Paraxial ray optics, q-parameter transformation
 *   L3: Matrix group structure (symplectic), cascadability
 *   L4: Fresnel diffraction integral, paraxial wave equation
 *   L5: Fox-Li iteration, split-step BPM, FFT propagation
 */

#ifndef BEAM_PROPAGATION_H
#define BEAM_PROPAGATION_H

#include "laser_physics.h"

/* ===== L1: ABCD Matrix Construction ===== */

/* abcd_identity: returns [[1,0],[0,1]] */
ABCDMatrix abcd_identity(void);

/* abcd_free_space: M = [[1, d/n], [0, 1]]
 * Propagation through homogeneous medium of index n. */
ABCDMatrix abcd_free_space(double d, double n);

/* abcd_thin_lens: M = [[1, 0], [-1/f, 1]]
 * f>0 converging, f<0 diverging. */
ABCDMatrix abcd_thin_lens(double f);

/* abcd_curved_mirror: M = [[1, 0], [-2/R, 1]]
 * R>0 concave (toward cavity), R<0 convex. */
ABCDMatrix abcd_curved_mirror(double R);

/* abcd_curved_mirror_sagittal: M_sag = [[1, 0], [-2*cos(theta)/R, 1]]
 * For off-axis reflection at angle theta. */
ABCDMatrix abcd_curved_mirror_sagittal(double R, double theta);

/* abcd_dielectric_interface: M = [[1, 0], [0, n1/n2]]
 * Refraction at flat interface (Snell law linearized). */
ABCDMatrix abcd_dielectric_interface(double n1, double n2);

/* abcd_spherical_interface: M = [[1, 0], [(n1-n2)/(R*n2), n1/n2]]
 * R>0 if center of curvature is to the right of the interface. */
ABCDMatrix abcd_spherical_interface(double R, double n1, double n2);

/* abcd_duct: GRIN medium with n(r) = n0*(1 - 0.5*alpha^2*r^2)
 * M = [[cos(alpha*d), sin(alpha*d)/alpha],
 *      [-alpha*sin(alpha*d), cos(alpha*d)]]
 * alpha: gradient parameter. */
ABCDMatrix abcd_duct(double alpha, double d);

/* abcd_gaussian_aperture: complex ABCD for soft aperture
 * M = [[1, 0], [-i*lambda/(pi*a^2), 1]]
 * Accounts for diffractive loss at Gaussian aperture. */
ABCDMatrix abcd_gaussian_aperture(double wavelength, double a);

/* abcd_thermal_lens: approximate lens from pump-induced thermal gradient
 * f_th = 2*pi*K*(w_p^2) / (P_pump * dn/dT * L)
 * K: thermal conductivity, w_p: pump spot radius. */
ABCDMatrix abcd_thermal_lens(double P_pump, double w_pump, double K,
                             double dndT, double L_gain);

/* ===== L3: ABCD Matrix Algebra ===== */

/* abcd_multiply: M3 = M2 * M1 (non-commutative) */
ABCDMatrix abcd_multiply(ABCDMatrix M2, ABCDMatrix M1);

/* abcd_multiply_n: M = Mn * ... * M2 * M1 (rightmost acts first) */
ABCDMatrix abcd_multiply_n(const ABCDMatrix *matrices, int n);

/* abcd_determinant: det = A*D - B*C */
double abcd_determinant(ABCDMatrix M);

/* abcd_inverse: M^{-1} = (1/det)*[[D, -B], [-C, A]] */
ABCDMatrix abcd_inverse(ABCDMatrix M);

/* abcd_is_lossless: returns 1 if |det-1| < tol */
int abcd_is_lossless(ABCDMatrix M, double tol);

/* abcd_trace: Tr(M) = A + D. Stability: |Tr| < 2 for periodic systems. */
double abcd_trace(ABCDMatrix M);

/* ===== L3: Gaussian Beam q-Parameter Laws ===== */

/* abcd_transform_q: q2 = (A*q1 + B)/(C*q1 + D)
 * The ABCD law (Kogelnik transformation) for Gaussian beams. */
void abcd_transform_q(ABCDMatrix M, double q1_real, double q1_imag,
                      double *q2_real, double *q2_imag);

/* abcd_cavity_round_trip: M_rt from mirror 1
 * M_rt = M_prop(L,n) * M_mirror(R2) * M_prop(L,n) * M_mirror(R1) */
ABCDMatrix abcd_cavity_round_trip(double L, double R1, double R2, double n);

/* abcd_cavity_eigenmode: solve self-consistency q = (Aq+B)/(Cq+D)
 * Returns 1 if stable (has non-zero positive w solution), 0 otherwise. */
int abcd_cavity_eigenmode(ABCDMatrix M_rt, double wavelength,
                          double *q_real, double *q_imag);

/* ===== L5: Numerical Beam Propagation ===== */

/* fox_li_iteration: Huygens-Fresnel round-trip for cavity modes
 * Iteratively finds resonator eigenmodes by repeated propagation.
 * Converges to lowest-loss mode (fundamental or higher order). */
void fox_li_iteration(Field2D *field, double wavelength, double L,
                      double a1, double a2, int grid_size);

/* fresnel_diffraction: propagate by angular spectrum method
 * Uses FFT: U(z) = F^{-1}{ F{U(0)} * H(fx, fy) }
 * where H = exp(i*k*z*sqrt(1 - lambda^2*(fx^2+fy^2))) */
int fresnel_diffraction_propagate(Field2D *field, double wavelength,
                                  double z, double n);

/* split_step_bpm: nonlinear beam propagation
 * U(z+dz) ~ exp(-i*dz*k0*Delta_n/2) * F^{-1}{exp(-i*dz*fx^2/(2*k0)) * F{...}}
 * Alternating real-space (nonlinear) and k-space (diffraction) steps. */
void split_step_bpm(Field2D *field, double wavelength, double dz,
                    int n_steps, double *refractive_index_map);

/* ===== L2: Talbot Effect and Fresnel Number ===== */

/* talbot_distance: Z_T = 2*a^2/lambda
 * Self-imaging distance for periodic field of period a. */
double talbot_distance(double period, double wavelength);

/* fresnel_number: N_f = a^2/(lambda*L)
 * Characteristic parameter for diffraction regime. */
double fresnel_number(double aperture, double wavelength, double distance);

#endif /* BEAM_PROPAGATION_H */
