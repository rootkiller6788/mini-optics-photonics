/**
 * optical_elements.c - ABCD matrices for common paraxial optical elements
 *
 * L1 Definitions: ABCD ray transfer matrix elements (A, B, C, D),
 *   free-space propagation, thin lens, dielectric interface
 * L3 Mathematical Structures: 2x2 real matrices, matrix multiplication,
 *   determinant det(M) = AD - BC = n1/n2 (for lossless systems)
 * L5 Computational Methods: Cascaded ABCD matrices for compound systems
 *
 * Reference:
 *   Siegman "Lasers" Ch.15 - Ray Optics and Ray Matrices
 *   Saleh & Teich "Fundamentals of Photonics" 3rd ed., sec1.4
 *   Gerrard & Burch "Introduction to Matrix Methods in Optics"
 *   Kogelnik & Li, Proc. IEEE 54, 1312-1329 (1966)
 *   MIT 8.07
 */

#include "wave_optics.h"
#include <math.h>
#include <stdlib.h>

/* ============================================================
 * abcd_free_space - Free-space propagation over distance d
 *
 * @math M_fs = [ 1  d ]
 *              [ 0  1 ]
 *
 * In free space, rays travel in straight lines:
 *   x2 = x1 + d * theta1
 *   theta2 = theta1
 *
 * det(M) = 1 (lossless, same medium)
 *
 * @complexity O(1)
 * ============================================================ */
void abcd_free_space(double d, WO_ABCDMatrix *m)
{
    if (!m) return;
    m->A = 1.0;  m->B = d;
    m->C = 0.0;  m->D = 1.0;
}

/* ============================================================
 * abcd_thin_lens - Thin lens of focal length f
 *
 * @math M_lens = [ 1     0 ]
 *                [ -1/f  1 ]
 *
 * Convention: f > 0 for converging lens, f < 0 for diverging.
 * A ray parallel to the axis (theta1 = 0) at height x1 is bent
 * to cross the axis at distance f: theta2 = -x1/f.
 *
 * The lens only changes the ray angle, not the position:
 *   x2 = x1
 *   theta2 = theta1 - x1/f
 *
 * det(M) = 1
 *
 * @complexity O(1)
 * ============================================================ */
void abcd_thin_lens(double f, WO_ABCDMatrix *m)
{
    if (!m || f == 0.0) return;  /* f=0 is degenerate */
    m->A = 1.0;       m->B = 0.0;
    m->C = -1.0 / f;  m->D = 1.0;
}

/* ============================================================
 * abcd_dielectric_interface - Flat dielectric interface
 *
 * @math M_int = [ 1        0 ]
 *               [ 0   n1/n2  ]
 *
 * Normal incidence on a flat interface between media with
 * refractive indices n1 (incident) and n2 (transmitted).
 *
 * Snell's law in the paraxial approximation: n1 theta1 = n2 theta2
 *   x2 = x1
 *   theta2 = (n1/n2) theta1
 *
 * det(M) = n1/n2 (not 1 unless n1 = n2)
 *
 * @complexity O(1)
 * ============================================================ */
void abcd_dielectric_interface(double n1, double n2, WO_ABCDMatrix *m)
{
    if (!m || n2 <= 0.0) return;
    m->A = 1.0;        m->B = 0.0;
    m->C = 0.0;        m->D = n1 / n2;
}

/* ============================================================
 * abcd_mul - Multiply two ABCD matrices: C = A * B
 *
 * @math [A_C B_C; C_C D_C] = [A_A B_A; C_A D_A] * [A_B B_B; C_B D_B]
 *
 * Order: A * B means rays pass through B first, then A.
 * (Right-to-left multiplication convention, matching the
 *  physical ordering of elements along the optical axis.)
 *
 * @complexity O(8)
 * ============================================================ */
void abcd_mul(const WO_ABCDMatrix *A, const WO_ABCDMatrix *B,
               WO_ABCDMatrix *C)
{
    if (!A || !B || !C) return;

    C->A = A->A * B->A + A->B * B->C;
    C->B = A->A * B->B + A->B * B->D;
    C->C = A->C * B->A + A->D * B->C;
    C->D = A->C * B->B + A->D * B->D;
}

/* ============================================================
 * abcd_magnification - Magnification from ABCD matrix
 *
 * For an imaging system, B = 0 (image condition), and the
 * lateral magnification is given by:
 *
 * @math m = A = x_image / x_object
 *
 * When B = 0, the output position x2 is independent of input
 * angle theta1, which is the definition of an image.
 *
 * For a telescope (afocal system, C = 0):
 * @math m = A = 1/D  (angular magnification = 1/lateral magnification)
 *
 * @complexity O(1)
 * ============================================================ */
double abcd_magnification(const WO_ABCDMatrix *m)
{
    if (!m) return 1.0;
    return m->A;
}
