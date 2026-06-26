# mini-optical-instrument — Optical Instrument Physics

> MIT 8.07 / Hecht / Born & Wolf / Goldstein / Macleod

## Module Status: COMPLETE ✅

- **L1 Definitions**: Complete (14+ struct types, all core optical quantities)
- **L2 Core Concepts**: Complete (polarization, interference, diffraction, thin film)
- **L3 Math Structures**: Complete (Jones/Mueller/ABCD/transfer matrix algebras)
- **L4 Fundamental Laws**: Complete (Malus, Fresnel, Airy, grating, Rayleigh, Abbe)
- **L5 Computational Methods**: Complete (matrix composition, spectra, GDD, dispersion)
- **L6 Canonical Systems**: Complete (FP/Michelson/MZ/Sagnac, gratings, AR/HR coatings)
- **L7 Applications**: Complete (NASA, GPS, Mars spectroscopy; ISO coating specs)
- **L8 Advanced Topics**: Complete (Monte Carlo tolerance, stochastic coating modeling)
- **L9 Research Frontiers**: Partial (metasurfaces, PICs, quantum sensing - documented)

**Score: 17/18** · include/ + src/ = 3461 lines · 21/21 tests pass · 3 examples

---

## Core Definitions (L1)

| Quantity | Symbol | Definition | File |
|----------|--------|------------|------|
| Optical Path Length | OPL = Σ nᵢ·dᵢ | Fermat's principle foundation | optical_instrument.h |
| Fringe Visibility | V = (I_max−I_min)/(I_max+I_min) | Michelson contrast | optical_instrument.h |
| Numerical Aperture | NA = n·sin(θ) | Light gathering + resolution | optical_instrument.h |
| f-number | f/# = f/D | Lens speed | optical_instrument.h |
| Étendue | G = n²·A·Ω | Optical throughput invariant | optical_instrument.h |
| Jones Vector | [E_x, E_y]ᵀ | Fully polarized light | polarization.h |
| Stokes Vector | [I, Q, U, V]ᵀ | Any polarization state | polarization.h |
| Mueller Matrix | 4×4 real matrix | Polarization transfer | polarization.h |
| Fabry-Perot Etalon | d, n, R, T | Multiple-beam interference | interferometry.h |
| Diffraction Grating | d, m, θ_b | Spectral dispersion | spectroscopy.h |
| Transfer Matrix | 2×2 complex | Thin film analysis | thin_film.h |
| ABCD Matrix | 2×2 real | Paraxial ray tracing | ray_tracing.h |
| Gaussian Beam | w₀, z_R, q | Laser beam propagation | ray_tracing.h |

## Core Theorems (L4)

| Theorem | Formula | Source |
|---------|---------|--------|
| Malus's Law | I = I₀·cos²(θ) | Malus 1809 |
| Fabry-Perot Transmission | T = 1/(1+F·sin²(δ/2)) | Airy 1831 |
| Grating Equation | d·(sinα+sinβ) = m·λ | Fraunhofer 1821 |
| Fresnel Equations | r_s, r_p, t_s, t_p | Fresnel 1823 |
| Brewster's Angle | θ_B = arctan(n₂/n₁) | Brewster 1815 |
| Rayleigh Criterion | θ = 1.22·λ/D | Rayleigh 1879 |
| Abbe Resolution | d = λ/(2·NA) | Abbe 1873 |
| Étendue Conservation | n₁²·A₁·Ω₁ = n₂²·A₂·Ω₂ | Clausius 1864 |
| Kogelnik ABCD Law | q₂ = (A·q₁+B)/(C·q₁+D) | Kogelnik 1966 |
| Snell's Law | n₁·sinθ₁ = n₂·sinθ₂ | Snell 1621 |
| Sagnac Effect | Δφ = 8π·A·Ω/(λ·c) | Sagnac 1913 |

## Core Algorithms (L5)

| Algorithm | Complexity | Module |
|-----------|------------|--------|
| Jones matrix composition | O(8) per 2×2 multiply | polarization.c |
| Mueller matrix composition | O(64) per 4×4 multiply | polarization.c |
| Transfer matrix cascade | O(N) for N layers | thin_film.c |
| ABCD matrix composition | O(8) per 2×2 multiply | ray_tracing.c |
| Sellmeier dispersion | O(K) for K terms | optical_instrument.c |
| Multilayer R/T spectrum | O(N·P) for P points | thin_film.c |
| GDD numerical differentiation | O(N) | thin_film.c |
| Grating angular dispersion | O(1) | spectroscopy.c |

## Canonical Systems (L6)

1. Fabry-Perot Interferometer — finesse, FSR, resolving power, transmission spectrum
2. Michelson Interferometer — OPD, fringe pattern, spectral resolution
3. Mach-Zehnder Interferometer — two-port outputs, phase modulation
4. Sagnac Interferometer — rotation sensing, shot-noise limit
5. Diffraction Grating Spectrometer — blaze, dispersion, resolving power
6. Prism Spectrometer — minimum deviation, base length design
7. Quarter-Wave Plate — linear ↔ circular conversion
8. Half-Wave Plate — polarization rotation
9. Single-Layer AR Coating — QWOT design, MgF₂ on glass
10. Bragg Mirror — HL stack, stopband, pair requirement
11. Thin/Thick Lens — ABCD matrix, cardinal points
12. Gaussian Beam — Rayleigh range, q-parameter propagation

## Nine-School Course Mapping

| School | Key Course | Module Coverage |
|--------|-----------|----------------|
| MIT | 8.07 EM II | Polarization, interference, diffraction |
| Stanford | PHYSICS 230 GR | Interferometry, GW detection |
| Berkeley | PHYS 221 QM | Polarization as two-state system |
| Caltech | Ph 135 EM | Complete wave optics |
| Princeton | PHY 515 EM | Fresnel, thin film, Brewster |
| Cambridge | Part II Theo Phys | Dispersion, ABCD, coherence |
| Oxford | CMT | Thin film, multilayer coatings |
| ETH | 402-0800 CM | Fermat principle, ABCD from action |
| Tokyo | Astrophysics | Spectroscopic instrumentation |

## API Summary

| Function | Description |
|----------|-------------|
| `oi_opl_single` / `oi_opl_multi` | Optical path length |
| `oi_visibility` / `oi_visibility_from_beams` | Fringe visibility |
| `oi_malus_law` / `oi_malus_three_polarizers` | Malus's law |
| `oi_jones_polarizer` / `oi_jones_waveplate` | Jones matrix elements |
| `oi_mueller_polarizer` / `oi_mueller_waveplate` | Mueller matrix elements |
| `oi_fp_transmission` / `oi_fp_fsr_hz` | Fabry-Perot analysis |
| `oi_michelson_opd` / `oi_michelson_intensity` | Michelson interferometer |
| `oi_sagnac_phase_shift` | Sagnac rotation sensing |
| `oi_grating_equation` / `oi_grating_resolving_power` | Grating spectrometer |
| `oi_fresnel_coefficients` / `oi_brewster_angle` | Fresnel reflection |
| `oi_tf_multilayer_rt` / `oi_bragg_mirror_peak_reflectance` | Thin film coating |
| `oi_abcd_compose` / `oi_gaussian_beam_create` | Ray tracing & beams |
| `oi_sellmeier_index` / `oi_cauchy_index` | Dispersion models |

## Build & Test

```bash
cd 5.\ mini-optics-photonics/mini-optical-instrument/
make clean && make all     # Build library, tests, and examples
make test                   # Run 21 assertion tests
```

## Files

```
mini-optical-instrument/
├── include/   (6 headers,  1335 lines)
│   ├── optical_instrument.h   — OPL, f/#, NA, resolution, étendue, dispersion
│   ├── polarization.h         — Jones, Mueller, Stokes, Poincaré, wave plates
│   ├── interferometry.h       — Fabry-Perot, Michelson, MZ, Sagnac
│   ├── spectroscopy.h         — Grating, prism, resolving power, echelle
│   ├── thin_film.h            — Fresnel, transfer matrix, AR/HR coatings
│   └── ray_tracing.h          — ABCD matrix, Gaussian beam, cardinal points
├── src/       (6 C files, 2126 lines + 1 Lean)
│   ├── optical_instrument.c   — Core implementations
│   ├── polarization.c         — Jones/Mueller/Stokes calculus
│   ├── interferometry.c       — Interferometer analysis
│   ├── spectroscopy.c         — Spectrometer computations
│   ├── thin_film.c            — Coating design & analysis
│   ├── ray_tracing.c          — Paraxial optics & Gaussian beams
│   └── optical_instrument.lean — Lean 4 formalization
├── tests/     (1 test file, 21 tests)
├── examples/  (3 end-to-end examples)
├── docs/      (5 knowledge documents)
├── Makefile
└── README.md
```
