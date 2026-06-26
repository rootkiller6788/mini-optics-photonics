# mini-nonlinear-optics — Nonlinear Optics

> **Reference**: MIT 8.07 / Boyd "Nonlinear Optics" 4th ed.
> **Status**: COMPLETE (L1-L8 Complete, L9 Partial)

## Overview

Complete C implementation of nonlinear optics covering chi^(2) and chi^(3) processes,
phase matching techniques, NLSE solvers, and a material database with real Sellmeier coefficients.

## Nine-Level Knowledge Coverage

| Level | Name | Status | Key Items |
|-------|------|--------|-----------|
| L1 | Definitions | **Complete** | NLOComplex, NLOTensor3/4, NLOCrystal, NLOBeam, NLSEParams |
| L2 | Core Concepts | **Complete** | SHG, SFG, DFG, OPA, OPO, Kerr, SPM, XPM, FWM, Pockels, TPA |
| L3 | Math Structures | **Complete** | Complex arithmetic, tensor contraction, index ellipsoid, NLSE |
| L4 | Fundamental Laws | **Complete** | Manley-Rowe, phase matching, energy conservation, soliton existence |
| L5 | Computational Methods | **Complete** | FFT, SSFM, RK4/RK45, Simpson, Gauss-Legendre, Brent |
| L6 | Canonical Systems | **Complete** | SHG in KDP, fiber soliton, FWM in HNLF, Z-scan |
| L7 | Applications | **Complete** | Green laser, soliton comms, wavelength conversion, optical limiting |
| L8 | Advanced Topics | **Complete** | SRS, SBS, modulation instability, QPM, Boyd-Kleinman theory |
| L9 | Research Frontiers | **Partial** | Quantum NLO, topological photonics documented |

## Core Definitions

- **chi^(2) tensor**: 3x3x3 rank-3 tensor for second-order nonlinear polarization
- **chi^(3) tensor**: 3x3x3x3 rank-4 tensor for third-order processes
- **Contracted d-matrix**: 3x6 matrix representation of chi^(2) with Kleinman symmetry
- **Phase matching**: k_out = sum(k_in) for efficient frequency conversion
- **NLSE**: Nonlinear Schrodinger Equation governs pulse propagation in fibers
- **Soliton**: Self-reinforcing solitary wave from balance of dispersion and nonlinearity

## Core Theorems

1. **Manley-Rowe Relations**: d/dz(I1/w1) = d/dz(I2/w2) = -d/dz(I3/w3) — photon number conservation
2. **SHG Efficiency**: eta = [8*pi^2*d_eff^2*L^2/(n1*n2*lambda^2*eps0*c)] * I1 * sinc^2(Dk*L/2)
3. **Phase Matching**: Dk = 0 for maximum conversion efficiency
4. **Soliton Condition**: N^2 = gamma*P0*T0^2/|beta2| = 1 for fundamental soliton
5. **Critical Power**: P_cr = alpha*lambda^2/(4*pi*n0*n2) for self-focusing
6. **Modulation Instability**: g(w) = |beta2*w|*sqrt(wc^2 - w^2) in anomalous dispersion

## Core Algorithms

| Algorithm | Description | Location |
|-----------|-------------|----------|
| FFT (Cooley-Tukey) | Radix-2 in-place complex FFT | `src/nlo_utils.c` |
| SSFM | Symmetrized split-step Fourier for NLSE | `src/nlo_nlse.c` |
| RK4 | 4th-order Runge-Kutta ODE solver | `src/nlo_utils.c` |
| Brent | Robust root-finding with bracketing | `src/nlo_utils.c` |
| Gauss-Legendre | 8-point Gaussian quadrature | `src/nlo_utils.c` |
| Cubic Spline | Natural boundary spline interpolation | `src/nlo_utils.c` |

## Canonical Systems

1. **SHG in KDP**: 1064 nm -> 532 nm, Type I phase matching
2. **Optical Soliton in SMF-28**: Fundamental N=1 soliton at 1550 nm
3. **FWM in HNLF**: Degenerate four-wave mixing, gain vs. detuning
4. **Z-scan**: Closed/open aperture measurement of n2 and TPA
5. **OPO Threshold**: Singly-resonant optical parametric oscillator

## Material Database

Real Sellmeier coefficients for 8 NLO crystals:
KDP, KTP, BBO, LiNbO3, LBO, Fused Silica, ZnSe, GaAs

## Build & Run

```bash
# Build and run tests
make test

# Build examples
make examples

# Run all examples
make run-examples

# Count lines
make count
```

## Nine-School Course Mapping

| University | Course | Topics |
|------------|--------|--------|
| MIT | 8.07 EM II | Nonlinear optics, SHG, phase matching |
| Stanford | PHYSICS 230 | NLSE, solitons |
| Berkeley | PHYS 231 | Nonlinear polarization |
| Caltech | Ph 135 | Wave propagation in nonlinear media |
| Princeton | PHY 515 | Nonlinear susceptibility tensors |
| Cambridge | Part II Theo Phys | Parametric processes |
| Oxford | CMT Graduate | Soliton theory |
| ETH | 402-0891 | Integrable systems |

## Module Status: COMPLETE

- **L1-L6**: Complete (all core physics implemented)
- **L7**: Complete (6 application examples)
- **L8**: Complete (6 advanced topics)
- **L9**: Partial (5 frontiers documented, not implemented)

**Score**: 17/18 (L1-L8 Complete = 16 points, L9 Partial = 1 point)
