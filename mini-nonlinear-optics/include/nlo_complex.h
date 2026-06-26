#ifndef NLO_COMPLEX_H
#define NLO_COMPLEX_H

/**
 * @file nlo_complex.h
 * @brief Complex number type and operations for nonlinear optics
 *
 * Defines NLOComplex as a standard double-precision complex type
 * with associated arithmetic operations needed throughout the module.
 * All field calculations in nonlinear optics use complex amplitudes
 * E(ω) = |E| exp(iφ), making complex arithmetic fundamental.
 *
 * Course mapping: MIT 8.07 §1 (EM waves), Boyd §2.1
 * Reference: Nonlinear Optics, Boyd (2020), Chapters 1-2
 */

/* ---------------------------------------------------------------------------
 * L1: Core type definition — complex amplitude representation
 * In nonlinear optics, the electric field is represented as
 *   E(r,t) = (1/2) A(r) exp[i(k·r - ωt)] + c.c.
 * where A(r) is a complex envelope.
 * ------------------------------------------------------------------------- */
typedef struct {
    double real;
    double imag;
} NLOComplex;

/* ---------------------------------------------------------------------------
 * L3: Complex arithmetic operations — the mathematical structure
 * supporting field amplitude calculations in nonlinear wave mixing
 * ------------------------------------------------------------------------- */

/** Complex addition: (a+ib) + (c+id) = (a+c) + i(b+d) */
NLOComplex nlo_cadd(NLOComplex a, NLOComplex b);

/** Complex subtraction: (a-ib) - (c+id) = (a-c) + i(b-d) */
NLOComplex nlo_csub(NLOComplex a, NLOComplex b);

/** Complex multiplication: (a+ib)(c+id) = (ac-bd) + i(ad+bc) */
NLOComplex nlo_cmul(NLOComplex a, NLOComplex b);

/** Complex division: (a+ib)/(c+id) with denom-guard */
NLOComplex nlo_cdiv(NLOComplex a, NLOComplex b);

/** Complex conjugate: (a+ib)* = a - ib */
NLOComplex nlo_conj(NLOComplex a);

/** Complex magnitude squared: |z|² = a² + b² */
double nlo_cabs2(NLOComplex z);

/** Complex magnitude: |z| = sqrt(a² + b²) */
double nlo_cabs(NLOComplex z);

/** Complex argument (phase angle): arg(z) = atan2(b, a) */
double nlo_carg(NLOComplex z);

/** Complex exponential: exp(a+ib) = e^a * [cos(b) + i sin(b)] */
NLOComplex nlo_cexp(NLOComplex z);

/** Construct complex number from real and imaginary parts */
NLOComplex nlo_cnew(double real, double imag);

/** Construct complex number from magnitude and phase: |z| exp(i*phi) */
NLOComplex nlo_cpolar(double mag, double phase);

/** Scale complex number by real scalar: s * (a+ib) */
NLOComplex nlo_cscale(NLOComplex z, double s);

/** Complex square root (principal branch) */
NLOComplex nlo_csqrt(NLOComplex z);

/** sinc function for phase matching: sinc(x) = sin(x)/x with x→0 guard */
double nlo_sinc(double x);

/** sinc² function: sinc²(x) = [sin(x)/x]² with x→0 guard */
double nlo_sinc2(double x);

#endif /* NLO_COMPLEX_H */
