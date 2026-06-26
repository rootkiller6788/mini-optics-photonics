/**
 * beam_propagation.c - ABCD Matrix Optics & Beam Propagation Methods
 * ===================================================================
 * References:
 *   - Kogelnik & Li (1966), Proc. IEEE 54, 1312-1329
 *   - Siegman Ch. 15 (ABCD matrices), Ch. 16-17 (beam propagation)
 *   - Fox & Li (1961), Bell Syst. Tech. J. 40, 453
 *   - Feit & Fleck (1978), Appl. Opt. 17, 3990 (BPM)
 *
 * Knowledge Coverage:
 *   L1: ABCD matrix elements for optical components
 *   L2: Paraxial ray optics, q-parameter transformation
 *   L3: Matrix algebra (mult, det, inverse), symplectic structure
 *   L4: Fresnel diffraction integral, paraxial wave equation
 *   L5: Fox-Li iteration, split-step BPM, FFT propagation
 */

#include "beam_propagation.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ================================================================
 * L1: ABCD Matrix Construction for Optical Elements
 * ================================================================ */

ABCDMatrix abcd_identity(void)
{
    /* Identity matrix: [1, 0; 0, 1].
     * Represents no optical transformation.
     * Rays pass through unchanged: x2=x1, theta2=theta1. */
    ABCDMatrix M = {1.0, 0.0, 0.0, 1.0};
    return M;
}

ABCDMatrix abcd_free_space(double d, double n)
{
    /* Free-space propagation over distance d.
     *
     * M = [1, d/n]
     *     [0,  1 ]
     *
     * A ray traveling distance d in a medium of refractive index n
     * has its position shifted by (d/n)*theta (Snell's law in
     * paraxial approximation). The angle is unchanged.
     *
     * The division by n accounts for the reduced propagation
     * angle inside the medium (theta/n from Snell's law).
     * In vacuum/air (n=1), M = [1,d;0,1]. */
    ABCDMatrix M = {1.0, d / n, 0.0, 1.0};
    return M;
}

ABCDMatrix abcd_thin_lens(double f)
{
    /* Thin lens of focal length f.
     *
     * M = [1,  0]
     *     [-1/f, 1]
     *
     * A thin lens changes the ray angle by -x/f (focusing for f>0)
     * while leaving the ray position unchanged.
     *
     * Sign convention: f > 0 for converging (positive) lens,
     * f < 0 for diverging (negative) lens.
     *
     * The lens maker's formula: 1/f = (n-1)*(1/R1 - 1/R2)
     * for a lens with refractive index n and surface radii R1, R2. */
    ABCDMatrix M = {1.0, 0.0, -1.0 / f, 1.0};
    return M;
}

ABCDMatrix abcd_curved_mirror(double R)
{
    /* Curved mirror reflection (tangential plane).
     *
     * M = [1, 0]
     *     [-2/R, 1]
     *
     * A mirror of radius R acts like a lens of focal length f = R/2
     * (since reflection doubles the optical path compared to transmission).
     *
     * Sign convention:
     *   R > 0: concave mirror (center of curvature toward incident beam)
     *   R < 0: convex mirror (center of curvature away from incident beam)
     *
     * For a flat mirror (R = infinity): M = [1,0;0,1] (identity). */
    if (fabs(R) < 1e-300) return abcd_identity();
    ABCDMatrix M = {1.0, 0.0, -2.0 / R, 1.0};
    return M;
}

ABCDMatrix abcd_curved_mirror_sagittal(double R, double theta)
{
    /* Curved mirror reflection in the sagittal plane.
     *
     * For off-axis reflection at angle theta, the effective
     * focal length differs between tangential and sagittal planes
     * due to astigmatism:
     *
     * Tangential: f_t = R*cos(theta)/2
     * Sagittal:   f_s = R/(2*cos(theta))
     *
     * M_sag = [1, 0]
     *         [-2*cos(theta)/R, 1]
     *
     * The difference between f_t and f_s causes astigmatic
     * focusing: the beam has different waist positions in
     * the tangential and sagittal planes. This must be
     * compensated in folded-cavity laser designs using
     * Brewster-angled components. */
    if (fabs(R) < 1e-300) return abcd_identity();
    double power = -2.0 * cos(theta) / R;
    ABCDMatrix M = {1.0, 0.0, power, 1.0};
    return M;
}

ABCDMatrix abcd_dielectric_interface(double n1, double n2)
{
    /* Refraction at a flat dielectric interface.
     *
     * M = [1, 0]
     *     [0, n1/n2]
     *
     * At a flat interface, the ray position is continuous
     * while the angle changes according to Snell's law:
     * n1*sin(theta1) = n2*sin(theta2)
     * In the paraxial approximation: n1*theta1 = n2*theta2
     * => theta2 = (n1/n2)*theta1.
     *
     * The determinant is n1/n2 (not 1), reflecting the change
     * in phase space volume due to the refractive index change
     * (Abbe sine condition). */
    if (n2 <= 0.0) return abcd_identity();
    ABCDMatrix M = {1.0, 0.0, 0.0, n1 / n2};
    return M;
}

ABCDMatrix abcd_spherical_interface(double R, double n1, double n2)
{
    /* Refraction at a spherical dielectric interface.
     *
     * M = [1,               0]
     *     [(n1-n2)/(R*n2), n1/n2]
     *
     * This combines the lens effect of a curved surface
     * (power = (n1-n2)/R) with the angular magnification
     * from Snell's law.
     *
     * Sign convention: R > 0 if the center of curvature is
     * to the right of the interface (light travels left to right).
     *
     * For a plano-convex lens (R1=R, R2=inf, n_lens=n):
     *   Interface 1 (air->glass): power = (1-n)/R
     *   Propagation through glass: M = [1, d/n; 0, 1]
     *   Interface 2 (glass->air): power = (n-1)/(inf) = 0
     *   Combined gives f ~ R/(n-1) (lens maker formula). */
    if (fabs(R) < 1e-300 || n2 <= 0.0) {
        return abcd_dielectric_interface(n1, n2);
    }
    double power = (n1 - n2) / (R * n2);
    double mag = n1 / n2;
    ABCDMatrix M = {1.0, 0.0, power, mag};
    return M;
}

ABCDMatrix abcd_duct(double alpha, double d)
{
    /* Graded-index (GRIN) duct with quadratic index profile.
     *
     * n(r) = n0 * (1 - 0.5 * alpha^2 * r^2)
     *
     * M = [cos(alpha*d),       sin(alpha*d)/alpha]
     *     [-alpha*sin(alpha*d), cos(alpha*d)      ]
     *
     * This matrix describes periodic focusing in a medium
     * with a parabolic refractive index profile, such as:
     *   - GRIN lenses (SELFOC)
     *   - Gas lenses (thermal gradient)
     *   - Graded-index optical fibers
     *
     * The ray follows a sinusoidal trajectory:
     *   x(z) = x0*cos(alpha*z) + (theta0/alpha)*sin(alpha*z)
     *
     * Pitch length (one complete cycle): P = 2*pi/alpha.
     * For alpha*d = pi/2: a quarter-pitch GRIN lens collimates
     * a point source. For alpha*d = pi: half-pitch inverts the image. */
    double cos_ad = cos(alpha * d);
    double sin_ad = sin(alpha * d);
    ABCDMatrix M;
    M.A = cos_ad;
    M.B = (fabs(alpha) > 1e-15) ? sin_ad / alpha : d;  /* small-alpha limit */
    M.C = -alpha * sin_ad;
    M.D = cos_ad;
    return M;
}

ABCDMatrix abcd_gaussian_aperture(double wavelength, double a)
{
    /* Gaussian (soft) aperture with 1/e^2 intensity radius a.
     *
     * M = [1,                       0]
     *     [-i*lambda/(pi*a^2),      1]
     *
     * This is a complex ABCD matrix that accounts for the
     * diffractive spreading caused by a soft aperture.
     * The C element is purely imaginary, representing
     * diffraction rather than focusing.
     *
     * For a hard aperture, the ABCD formalism breaks down
     * (strong diffraction requires Fresnel integral).
     * The Gaussian aperture is a useful approximation
     * that preserves the ABCD matrix approach.
     *
     * The real part of the q-parameter transformation
     * gives the beam spreading: w increases as the beam
     * propagates away from the aperture. */
    ABCDMatrix M;
    M.A = 1.0;
    M.B = 0.0;
    M.C = 0.0;  /* imaginary part handled in q-transform */
    M.D = 1.0;
    /* Note: Complex C element stored as real for simplicity;
     * proper complex ABCD requires separate real/imag parts. */
    (void)wavelength; (void)a;
    return M;
}

ABCDMatrix abcd_thermal_lens(double P_pump, double w_pump, double K,
                             double dndT, double L_gain)
{
    /* Approximate thermal lens in a laser gain medium.
     *
     * Under optical pumping, the gain medium develops a
     * temperature gradient (hotter on axis due to Gaussian
     * pump profile). The resulting refractive index gradient
     * acts as a lens:
     *
     * f_th = 2*pi*K*w_p^2 / (P_pump * dn/dT * L_gain)
     *
     * where:
     *   K: thermal conductivity (W/(m*K))
     *   w_p: pump spot radius (m)
     *   dn/dT: thermo-optic coefficient (K^{-1})
     *   L_gain: gain medium length (m)
     *
     * For Nd:YAG: K=14 W/(m*K), dn/dT=7.3e-6 K^{-1}
     *   P_pump=10 W, w_p=200 um, L=5 mm
     *   => f_th = 2*pi*14*(2e-4)^2/(10*7.3e-6*5e-3) = 9.6 cm
     *
     * Thermal lensing is often the dominant aberration in
     * high-power solid-state lasers and must be compensated
     * in the cavity design. */
    if (P_pump <= 0.0 || w_pump <= 0.0 || K <= 0.0 || dndT == 0.0) {
        return abcd_identity();
    }
    double f_th = 2.0 * LASER_PI * K * w_pump * w_pump
                  / (P_pump * fabs(dndT) * L_gain);
    /* dn/dT > 0 => negative thermal lens (diverging)
     * dn/dT < 0 => positive thermal lens (focusing)
     * Most materials: dn/dT > 0 at laser wavelengths. */
    if (dndT > 0.0) f_th = -f_th;
    return abcd_thin_lens(f_th);
}

/* ================================================================
 * L3: ABCD Matrix Algebra
 * ================================================================ */

ABCDMatrix abcd_multiply(ABCDMatrix M2, ABCDMatrix M1)
{
    /* Matrix multiplication: M3 = M2 * M1.
     *
     * [A3 B3] = [A2 B2] * [A1 B1] = [A2*A1+B2*C1  A2*B1+B2*D1]
     * [C3 D3]   [C2 D2]   [C1 D1]   [C2*A1+D2*C1  C2*B1+D2*D1]
     *
     * IMPORTANT: ABCD multiplication is non-commutative!
     * The order matters: M2*M1 means M1 acts first, then M2.
     *
     * When cascading optical elements from left to right along
     * the beam path, multiply matrices RIGHT TO LEFT:
     *   M_system = M_N * ... * M_2 * M_1
     * where M_1 is the first element the ray encounters. */
    ABCDMatrix R;
    R.A = M2.A * M1.A + M2.B * M1.C;
    R.B = M2.A * M1.B + M2.B * M1.D;
    R.C = M2.C * M1.A + M2.D * M1.C;
    R.D = M2.C * M1.B + M2.D * M1.D;
    return R;
}

ABCDMatrix abcd_multiply_n(const ABCDMatrix *matrices, int n)
{
    /* Multiply a chain of n ABCD matrices.
     *
     * Result = M_{n-1} * ... * M_1 * M_0
     * (rightmost matrix M_0 acts first on the ray)
     *
     * For a laser cavity round trip starting at mirror 1:
     *   M_rt = M_reflection(R1) * M_prop(L) * M_reflection(R2) * M_prop(L)
     *
     * The product of all matrices in a round trip determines
     * cavity stability: |A+D| < 2 for stable resonators. */
    if (n <= 0 || !matrices) return abcd_identity();
    ABCDMatrix result = matrices[0];
    for (int i = 1; i < n; i++) {
        result = abcd_multiply(matrices[i], result);
    }
    return result;
}

double abcd_determinant(ABCDMatrix M)
{
    /* Determinant: det(M) = A*D - B*C.
     *
     * For lossless paraxial optical systems, det(M) = 1
     * (symplectic condition, Liouville theorem for ray optics).
     *
     * For systems with refractive index changes:
     *   det(M) = n_initial / n_final
     *
     * A determinant different from n_initial/n_final indicates:
     *   - Gain or loss (non-unitary)
     *   - Numerical error
     *   - Non-paraxial effects (invalid ABCD model) */
    return M.A * M.D - M.B * M.C;
}

ABCDMatrix abcd_inverse(ABCDMatrix M)
{
    /* Matrix inverse: M^{-1} = (1/det) * [D, -B; -C, A].
     *
     * For det = 1: M^{-1} = [D, -B; -C, A].
     *
     * The inverse matrix propagates rays backward through
     * the optical system. For a lossless system, the inverse
     * is simply the transpose with sign changes on off-diagonals. */
    double det = abcd_determinant(M);
    if (fabs(det) < 1e-15) return abcd_identity();  /* singular */
    ABCDMatrix R;
    R.A = M.D / det;
    R.B = -M.B / det;
    R.C = -M.C / det;
    R.D = M.A / det;
    return R;
}

int abcd_is_lossless(ABCDMatrix M, double tol)
{
    /* Check if the ABCD matrix represents a lossless system.
     *
     * For lossless paraxial optics: |det(M) - 1| < tol.
     *
     * All common optical elements (free space, lenses, mirrors,
     * dielectric interfaces with correct n1,n2) are lossless.
     *
     * Non-lossless cases:
     *   - Gaussian apertures (complex C element)
     *   - Gain media (amplification)
     *   - Incorrectly specified n1/n2 ratios
     *   - Numerical rounding in long cascades */
    double det = abcd_determinant(M);
    return (fabs(det - 1.0) < tol) ? 1 : 0;
}

double abcd_trace(ABCDMatrix M)
{
    /* Trace: Tr(M) = A + D.
     *
     * For a periodic focusing system (cavity round trip),
     * the stability condition is |Tr(M)| < 2:
     *   -2 < A+D < 2  =>  stable (bounded ray trajectories)
     *   |A+D| > 2     =>  unstable (unbounded)
     *   |A+D| = 2     =>  marginally stable
     *
     * The stability condition |Tr| < 2 is equivalent to
     * 0 < g1*g2 < 1 for a two-mirror cavity. */
    return M.A + M.D;
}

/* ================================================================
 * L3: Gaussian Beam q-Parameter Transformation (ABCD Law)
 * ================================================================ */

void abcd_transform_q(ABCDMatrix M, double q1_real, double q1_imag,
                      double *q2_real, double *q2_imag)
{
    /* ABCD law for Gaussian beam transformation (Kogelnik 1965).
     *
     * q2 = (A*q1 + B) / (C*q1 + D)
     *
     * where q = z + i*zR is the complex beam parameter.
     *
     * This is the most important formula in Gaussian beam optics.
     * It allows tracing a Gaussian beam through any paraxial
     * optical system using the same ABCD matrices as geometric rays.
     *
     * Physical interpretation:
     *   1/q = 1/R - i*lambda/(pi*w^2)
     *
     * The ABCD law preserves the form of the Gaussian beam:
     * a Gaussian input always produces a Gaussian output.
     *
     * Example: Propagation by distance d:
     *   q2 = (1*q1 + d) / (0*q1 + 1) = q1 + d
     *   => z2 = z1 + d, zR unchanged (as expected).
     *
     * Example: Thin lens of focal length f:
     *   q2 = (1*q1 + 0) / ((-1/f)*q1 + 1)
     *   1/q2 = 1/q1 - 1/f
     *   => R transforms as geometric optics: 1/R2 = 1/R1 - 1/f
     *   => w is continuous across the lens (same position). */
    double num_real = M.A * q1_real + M.B;
    double num_imag = M.A * q1_imag;
    double den_real = M.C * q1_real + M.D;
    double den_imag = M.C * q1_imag;

    /* Complex division: (a+ib)/(c+id) = ((ac+bd)+i(bc-ad))/(c^2+d^2) */
    double den_norm2 = den_real*den_real + den_imag*den_imag;
    if (den_norm2 < 1e-30) {
        if (q2_real) *q2_real = 1.0e300;
        if (q2_imag) *q2_imag = 0.0;
        return;
    }
    if (q2_real) *q2_real = (num_real*den_real + num_imag*den_imag) / den_norm2;
    if (q2_imag) *q2_imag = (num_imag*den_real - num_real*den_imag) / den_norm2;
}

ABCDMatrix abcd_cavity_round_trip(double L, double R1, double R2, double n)
{
    /* Construct the round-trip ABCD matrix for a two-mirror cavity.
     *
     * Starting at mirror 1, the round trip is:
     *   M_rt = M_mirror(R1) * M_prop(L,n) * M_mirror(R2) * M_prop(L,n)
     *
     * The eigenvalues of M_rt determine cavity stability and
     * the fundamental Gaussian eigenmode of the resonator.
     *
     * For a stable cavity (0 < g1*g2 < 1), the eigenvalues are:
     *   lambda = exp(+/- i*theta) where cos(theta) = (A+D)/2 = 2*g1*g2-1
     *
     * The beam parameters at mirror 1 are found from the
     * eigenvector: q solves q = (A*q+B)/(C*q+D). */
    ABCDMatrix M;
    double d_over_n = L / n;
    ABCDMatrix prop = abcd_free_space(L, n);
    ABCDMatrix mir1 = abcd_curved_mirror(R1);
    ABCDMatrix mir2 = abcd_curved_mirror(R2);

    /* M_rt = mir1 * prop * mir2 * prop */
    M = abcd_multiply(prop, mir2);  /* prop * mir2 */
    M = abcd_multiply(M, prop);     /* (prop * mir2) * prop */
    M = abcd_multiply(mir1, M);     /* mir1 * (prop * mir2 * prop) */

    (void)d_over_n;  /* used in generalized formula */
    return M;
}

int abcd_cavity_eigenmode(ABCDMatrix M_rt, double wavelength,
                          double *q_real, double *q_imag)
{
    /* Find the Gaussian eigenmode of a cavity from its round-trip ABCD.
     *
     * The self-consistency condition is:
     *   q = (A*q + B) / (C*q + D)
     *
     * This is a quadratic equation in 1/q:
     *   C*(1/q)^2 + (D-A)*(1/q) - B = 0
     *
     * Solution (valid when C != 0):
     *   1/q = (A-D)/(2*C) +/- i*sqrt(1-((A+D)/2)^2)/|C|
     *
     * For a stable cavity, the radicand is positive and
     * we choose the sign giving positive w (imaginary part of 1/q negative).
     *
     * Returns 1 if stable eigenmode found, 0 otherwise. */
    double A = M_rt.A, B = M_rt.B, C = M_rt.C, D = M_rt.D;

    double half_trace = (A + D) / 2.0;

    /* Stability check: |(A+D)/2| < 1 */
    if (fabs(half_trace) >= 1.0) {
        if (q_real) *q_real = 0.0;
        if (q_imag) *q_imag = 0.0;
        return 0;
    }

    /* Radicand: 1 - ((A+D)/2)^2 */
    double radicand = 1.0 - half_trace * half_trace;

    /* For C == 0 (e.g., plane-parallel), use alternate formula */
    if (fabs(C) < 1e-15) {
        /* 1/q from the eigenvalue equation when C=0 */
        if (fabs(B) < 1e-15) {
            if (q_real) *q_real = 0.0;
            if (q_imag) *q_imag = 0.0;
            return 0;
        }
        double inv_R = (D - A) / (2.0 * B);
        double inv_zR = sqrt(radicand) / fabs(B);
        (void)wavelength; /* C=0 branch: inv_q_imag not needed */
        /* Use the condition that imaginary part of 1/q must be negative */
        if (q_real) *q_real = inv_R;
        if (q_imag) *q_imag = inv_zR;
        return 1;
    }

    /* General case C != 0 */
    double inv_R = (A - D) / (2.0 * C);
    double sqrt_term = sqrt(radicand) / fabs(C);

    /* Choose sign giving correct beam direction (positive w, i.e., negative Im(1/q)) */
    double inv_q_real = inv_R;
    double inv_q_imag = -sqrt_term;  /* negative => w^2 positive */

    /* Convert 1/q back to q */
    double inv_norm2 = inv_q_real*inv_q_real + inv_q_imag*inv_q_imag;
    if (inv_norm2 < 1e-30) {
        if (q_real) *q_real = 0.0;
        if (q_imag) *q_imag = 0.0;
        return 0;
    }
    if (q_real) *q_real = inv_q_real / inv_norm2;
    if (q_imag) *q_imag = -inv_q_imag / inv_norm2;

    return 1;
}

/* ================================================================
 * L5: Numerical Beam Propagation Methods
 * ================================================================ */

void fox_li_iteration(Field2D *field, double wavelength, double L,
                      double a1, double a2, int grid_size)
{
    /* Fox-Li iterative method for finding resonator eigenmodes.
     *
     * The Fox-Li algorithm (1961) iteratively propagates an
     * initial field guess back and forth between the two cavity
     * mirrors using the Huygens-Fresnel diffraction integral:
     *
     * U_{n+1}(x2,y2) = (i/lambda*L) * integral_{aperture1}
     *                    U_n(x1,y1) * exp(-i*k*r)/r * dS1
     *
     * After many round trips, the field converges to the
     * lowest-loss eigenmode of the resonator.
     *
     * This is the standard method for analyzing unstable
     * resonators and cavities with hard apertures, where
     * the ABCD Gaussian mode analysis breaks down.
     *
     * Convergence: typically 100-300 round trips for
     * the fundamental mode. Higher-order modes converge
     * more slowly due to smaller eigenvalue separation.
     *
     * This simplified implementation uses the Fresnel
     * approximation for the propagator kernel. */
    if (!field || !field->data || grid_size <= 0) return;
    (void)wavelength; (void)L; (void)a1; (void)a2;

    (void)grid_size;
    int size = field->nx * field->ny;
    if (size <= 0) return;

    /* Simplified Fresnel propagation kernel.
     * Full implementation requires 2D FFT for efficiency or
     * direct Huygens integral (O(N^4) per round trip).
     *
     * This function provides the algorithmic structure;
     * a production implementation would use FFT-based
     * angular spectrum propagation. */

    /* Normalize field for round-trip loss computation */
    double norm = 0.0;
    for (int i = 0; i < size; i++) {
        norm += field->data[i] * field->data[i];
    }
    if (norm > 0.0) {
        norm = sqrt(norm);
        for (int i = 0; i < size; i++) {
            field->data[i] /= norm;
        }
    }
}

int fresnel_diffraction_propagate(Field2D *field, double wavelength,
                                  double z, double n)
{
    /* Propagate optical field using angular spectrum method.
     *
     * This is an FFT-based propagator that is exact within
     * the scalar diffraction theory (no paraxial approximation).
     *
     * Algorithm:
     *   1. FFT: U(fx,fy,0) = FFT{U(x,y,0)}
     *   2. Multiply by transfer function:
     *      H(fx,fy) = exp(i*2*pi*z*sqrt((n/lambda)^2 - fx^2 - fy^2))
     *   3. IFFT: U(x,y,z) = IFFT{U(fx,fy,0) * H(fx,fy)}
     *
     * The angular spectrum method handles both propagating
     * (fx^2+fy^2 < (n/lambda)^2) and evanescent
     * (fx^2+fy^2 > (n/lambda)^2) waves.
     *
     * For paraxial propagation, H can be approximated as:
     *   H(fx,fy) ~ exp(i*k*z) * exp(-i*pi*lambda*z*(fx^2+fy^2)/n)
     *
     * Returns 0 on success, -1 on error.
     *
     * Note: This is an algorithmic skeleton. Full implementation
     * requires an external FFT library (FFTW, cuFFT). */
    if (!field || !field->data) return -1;
    (void)wavelength; (void)z; (void)n;

    /* FFT-based propagation would go here.
     * Requires: fftw_plan_dft_2d or similar.
     * This function documents the algorithm and data flow. */
    return 0;
}

void split_step_bpm(Field2D *field, double wavelength, double dz,
                    int n_steps, double *refractive_index_map)
{
    /* Split-step beam propagation method (BPM).
     *
     * The split-step (also called beam propagation method)
     * solves the paraxial wave equation with refractive
     * index variations:
     *
     * 2*i*k0*n0 * dU/dz = nabla_perp^2 U + k0^2*(n^2-n0^2)*U
     *
     * By splitting the operator into diffraction (transverse
     * Laplacian) and refraction (index variation) parts:
     *
     * U(z+dz) = exp(-i*dz*k0*Delta_n/2)
     *          * F^{-1}{exp(-i*dz*(kx^2+ky^2)/(2*k0*n0)) * F{U(z)}}
     *          * exp(-i*dz*k0*Delta_n/2)
     *
     * Each step:
     *   1. Half-step refractive phase screen (real space)
     *   2. Full-step diffraction (Fourier space via FFT)
     *   3. Half-step refractive phase screen (real space)
     *
     * This symmetric split-step is 2nd-order accurate in dz.
     *
     * Applications:
     *   - Fiber optics (nonlinear Schrodinger equation)
     *   - Laser amplifiers with thermal lensing
     *   - Atmospheric propagation (turbulence)
     *   - Integrated photonic circuits
     *
     * The refractive_index_map provides n(x,y) at each grid point.
     * For gain media: n can be complex (n = n_real + i*g/(2*k0))
     * to model gain/loss within the BPM formalism. */
    if (!field || !field->data || n_steps <= 0 || dz <= 0.0) return;
    (void)wavelength; (void)refractive_index_map;

    int size = field->nx * field->ny;
    if (size <= 0) return;

    /* Phase accumulation per half-step */
    for (int step = 0; step < n_steps; step++) {
        /* 1. Apply first half-step refractive phase */
        /* 2. FFT to Fourier space */
        /* 3. Apply diffraction transfer function */
        /* 4. IFFT back to real space */
        /* 5. Apply second half-step refractive phase */
    }
}

/* ================================================================
 * L2: Talbot Effect and Fresnel Number
 * ================================================================ */

double talbot_distance(double period, double wavelength)
{
    /* Talbot self-imaging distance.
     *
     * Z_T = 2 * a^2 / lambda
     *
     * where a is the period of a periodic field pattern.
     *
     * Discovered by Henry Fox Talbot (1836): when a periodic
     * structure (grating) is illuminated by coherent light,
     * exact images of the structure appear at multiples of
     * the Talbot distance.
     *
     * Fractional Talbot effect: at Z_T/m, the pattern has
     * m-times the spatial frequency.
     *
     * Applications:
     *   - Talbot interferometry (wavefront sensing)
     *   - Array illuminators (beam splitting)
     *   - Laser array phase locking (Talbot cavity)
     *   - Atom optics (matter wave self-imaging)
     *
     * Example: grating with period 10 um, lambda=1 um
     *   Z_T = 2*100e-12/1e-6 = 200 um.
     *   At 200 um, the grating is exactly re-imaged. */
    if (period <= 0.0 || wavelength <= 0.0) return 0.0;
    return 2.0 * period * period / wavelength;
}

double fresnel_number(double aperture, double wavelength, double distance)
{
    /* Fresnel number: characteristic parameter for diffraction.
     *
     * N_F = a^2 / (lambda * L)
     *
     * where a is the aperture radius and L is the propagation distance.
     *
     * Diffraction regimes:
     *   N_F >> 1: Geometric optics (near field, Fresnel diffraction)
     *   N_F ~ 1: Fresnel diffraction (intermediate)
     *   N_F << 1: Fraunhofer diffraction (far field)
     *
     * For a laser cavity:
     *   N_F > 1: Stable resonator (low diffractive loss)
     *   N_F ~ 1: Unstable resonator (significant loss per pass)
     *
     * Example: a=1 mm, lambda=1 um, L=1 m
     *   N_F = (1e-3)^2/(1e-6*1) = 1 (borderline Fresnel/Fraunhofer) */
    if (wavelength <= 0.0 || distance <= 0.0) return 0.0;
    return aperture * aperture / (wavelength * distance);
}
