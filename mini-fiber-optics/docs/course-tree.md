# Course Tree — mini-fiber-optics

## Prerequisite Dependencies

```
                      ┌─────────────────────────────┐
                      │   Mini-Fiber-Optics         │
                      │   (Current Module)           │
                      └─────────────┬───────────────┘
                                    │
          ┌─────────────────────────┼─────────────────────────┐
          │                         │                         │
    ┌─────▼──────┐          ┌──────▼───────┐         ┌───────▼──────┐
    │ Classical  │          │  Electro-     │         │  Quantum     │
    │ Mechanics  │          │  magnetism    │         │  Mechanics   │
    │ (module 0) │          │  (module 1)   │         │  (module 3)  │
    └─────┬──────┘          └──────┬────────┘         └───────┬──────┘
          │                        │                          │
    ┌─────▼──────┐          ┌──────▼────────┐         ┌───────▼──────┐
    │ Wave Eq.   │          │ Maxwell Eqs.  │         │ Atomic       │
    │ Hamiltonian│          │ EM waves      │         │ Transitions  │
    │ Action      │          │ Waveguides    │         │ Dipole       │
    └────────────┘          └───────────────┘         └──────────────┘
```

## Internal Knowledge Tree

```
Fiber Optics
│
├── Core Fiber Parameters (L1)
│   ├── NA, n_core, n_clad, Δ
│   ├── V-parameter, cutoff wavelength
│   ├── Effective index, group index
│   └── Acceptance angle, critical angle
│
├── Mode Theory (L1-L3)
│   ├── LP mode designations
│   ├── Characteristic equation (Bessel)
│   ├── Mode count (step, graded)
│   ├── MFD, confinement factor
│   └── Far-field pattern
│
├── Dispersion (L2-L5)
│   ├── Material (Sellmeier)
│   ├── Waveguide
│   ├── Total chromatic
│   ├── Dispersion slope, TOD
│   └── PMD (birefringence, beat length)
│
├── Attenuation (L1-L5)
│   ├── Rayleigh (λ⁻⁴)
│   ├── IR absorption
│   ├── OH⁻ peaks
│   ├── Bend loss (macro, micro)
│   └── Splice, connector loss
│
├── Nonlinear Effects (L1-L8)
│   ├── Kerr effect (γ, n₂)
│   ├── SPM, XPM
│   ├── FWM, MI
│   ├── SRS, SBS
│   └── Supercontinuum, Raman shift
│
├── Pulse Propagation (L1-L5)
│   ├── Dispersion/nonlinear length
│   ├── Linear broadening
│   ├── NLSE (governing equation)
│   ├── SSFM (numerical method)
│   └── Adaptive SSFM
│
├── Solitons (L1-L6)
│   ├── Fundamental soliton (N=1)
│   ├── Higher-order solitons
│   ├── Soliton period
│   └── Soliton power condition
│
├── Amplifiers (L1-L5)
│   ├── EDFA (3-level, Giles model)
│   ├── Gain saturation
│   ├── ASE noise
│   └── Raman amplifier
│
├── Fiber Bragg Gratings (L1-L7)
│   ├── Bragg condition
│   ├── Coupled-mode theory
│   ├── Transfer matrix method
│   ├── Apodization (Gaussian, RC, Hamming)
│   ├── Chirped gratings
│   └── Sensing applications (T, strain)
│
└── Applications (L7)
    ├── Submarine cable link budget
    ├── OSNR analysis
    ├── ASE-limited reach
    ├── FBG temperature/strain sensing
    └── WDM filter design
```

## Dependency Graph (External Modules)

| Depends On | Module | Key Concept Used |
|-----------|--------|-----------------|
| **Hard** | Mini-Electromagnetism (module 1) | Maxwell's equations, wave equation, Snell's law |
| **Hard** | Mini-Classical-Mechanics (module 0) | Hamiltonian, action (for NLSE Lagrangian) |
| **Soft** | Mini-Quantum-Mechanics (module 3) | Atomic transitions (EDFA, gain media) |
| **Soft** | Mini-Computational-Physics (module 17) | FFT, numerical methods |
| **Soft** | Mini-Solid-State (module 4) | Sellmeier (band structure → refractive index) |

## What This Module Provides To

| Feeds Into | Key Export |
|-----------|-----------|
| Mini-Computational-Physics | SSFM as general NLSE solver |
| Mini-Quantum-Field-Theory | Fiber as χ³ nonlinear medium |
| Mini-Interdisciplinary-Physics | Fiber sensing, biomedical optics |
