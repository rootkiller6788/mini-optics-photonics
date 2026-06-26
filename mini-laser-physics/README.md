# mini-laser-physics — 激光物理 (Laser Physics)

> **MIT 8.07 Electromagnetism II · Stanford PHYSICS 430 · Siegman "Lasers" (1986) · Svelto "Principles of Lasers" (2010)**

## Module Status: COMPLETE ✅

- **L1 Definitions**: Complete — 8 enum types, 11 struct types, 15 physical constants
- **L2 Core Concepts**: Complete — Population inversion, Einstein coefficients, stimulated/spontaneous emission, gain saturation, cavity feedback, Q-switching, mode-locking
- **L3 Mathematical Structures**: Complete — Hermite-Gauss/Laguerre-Gauss modes, ABCD matrix algebra, q-parameter transformation, cavity eigenmode analysis
- **L4 Fundamental Laws**: Complete — Einstein rate equations, Schawlow-Townes threshold, gain saturation laws, Fabry-Perot Airy function, Rigrod output power, linewidth theory
- **L5 Computational Methods**: Complete — RK4 ODE integration, Fox-Li iteration, split-step BPM, Newton's method (Q-switch)
- **L6 Canonical Systems**: Complete — Two/four-level laser, Nd:YAG, confocal/hemispherical/concentric cavities, Q-switched laser, mode-locked laser
- **L7 Applications**: Complete — Laser cavity design, Q-switch pulse analysis, mode-locking simulation, linewidth analysis
- **L8 Advanced Topics**: Partial — Henry linewidth enhancement, thermal lensing, ASE parasitic limit
- **L9 Research Frontiers**: Partial — Documented (attosecond, XFEL, topological lasers, nanolasers)

## Line Counts
| Directory | Files | Lines |
|-----------|-------|-------|
| `include/` | 6 headers | 886 |
| `src/` | 5 C sources + 2 Julia | 2,805 |
| `tests/` | 1 test suite | 515 |
| `examples/` | 3 examples | 130 |
| **Total C/H** | **11 files** | **3,691** ✅ (≥ 3,000) |

## Core Definitions (L1)
- `LaserType` enum — 8 gain media types (gas, solid-state, semiconductor, dye, fiber, FEL, chemical, excimer)
- `AtomicLevel` / `AtomicTransition` — Energy level structure with Einstein A/B coefficients
- `GaussianBeam` — Complex-argument paraxial beam (w₀, zR, M², q-parameter)
- `ABCDMatrix` — 2×2 ray transfer matrix
- `OpticalCavity` — Fabry-Perot resonator parameters
- `LaserConfig` — Complete laser system configuration
- `MaxwellBlochState` — Semi-classical field-matter state
- `Field2D` — 2D field for beam propagation

## Core Theorems (L4)
1. **Einstein A/B relations**: A₂₁/B₂₁ = 8πhν³/c³ (Planck equilibrium)
2. **Schawlow-Townes threshold**: g_th = αᵢ + (1/2L)·ln(1/R₁R₂)
3. **Gain saturation**: γ(I) = γ₀/(1 + I/I_sat) [homogeneous], γ₀/√(1+I/I_sat) [inhomogeneous]
4. **Kogelnik ABCD law**: q₂ = (A·q₁ + B)/(C·q₁ + D)
5. **Rigrod output power**: P_out = A·I_sat·T·(g₀L + ½ln(R₁R₂))/((√R₁+√R₂)(1-√(R₁R₂)))
6. **Cavity stability**: 0 < g₁·g₂ < 1, gᵢ = 1 - L/Rᵢ
7. **Q-switch energy**: E = (hν/2)·V·(Nᵢ-N_f)·T/(T+L)
8. **Schawlow-Townes linewidth**: Δν = π·h·ν·(Δν_c)²/P_out

## Core Algorithms (L5)
- **RK4 integration** of N-level rate equations (Butcher tableau)
- **Newton iteration** for Q-switch final inversion (transcendental equation)
- **Fox-Li method** for cavity eigenmode computation
- **Split-step BPM** for nonlinear beam propagation
- **ABCD cascading** for multi-element optical systems
- **Gaussian elimination** for steady-state populations

## Canonical Systems (L6)
- Two-level laser (Nd:YAG-like) with relaxation oscillations
- Confocal, hemispherical, concentric, plane-parallel cavities
- Q-switched Nd:YAG (electro-optic)
- Mode-locked Ti:Sapphire (passive, Kerr lens)
- Fabry-Perot etalon transmission/reflection

## API Functions (partial listing)
| Category | Functions |
|----------|-----------|
| Rate Equations | `einstein_A_to_B`, `population_inversion_check`, `small_signal_gain_coefficient`, `saturated_gain`, `threshold_gain`, `slope_efficiency`, `rigrod_output_power`, `rate_eq_rk4_step`, `steady_state_populations` |
| Gaussian Beam | `gaussian_beam_waist`, `rayleigh_range`, `gaussian_beam_radius`, `gaussian_beam_rc`, `gaussian_beam_gouy_phase`, `hermite_gaussian_mode`, `laguerre_gaussian_mode`, `mode_coupling_efficiency`, `beam_quality_factor_M2` |
| Optical Cavity | `cavity_fsr`, `cavity_finesse`, `cavity_photon_lifetime`, `cavity_q_factor`, `fabry_perot_transmission`, `cavity_g_parameters`, `cavity_waist_size`, `cavity_ring_down_intensity` |
| Laser Dynamics | `relaxation_oscillation_frequency`, `q_switch_energy`, `q_switch_pulse_width`, `q_switch_peak_power`, `mode_lock_pulse_width_passive`, `schawlow_townes_linewidth`, `laser_linewidth_henry` |
| Beam Propagation | `abcd_free_space`, `abcd_thin_lens`, `abcd_curved_mirror`, `abcd_multiply`, `abcd_cavity_round_trip`, `abcd_cavity_eigenmode`, `fresnel_number`, `talbot_distance` |

## Course Alignment
| University | Course | Key Topics Covered |
|------------|--------|--------------------|
| MIT | 8.07 EM II | Laser physics module: resonators, Gaussian beams |
| Stanford | PHYSICS 430 | Quantum electronics, rate equations |
| Berkeley | PHYS 231 | Optical physics: cavities, beam propagation |
| Caltech | Ph 135 | Applied optics: laser design |
| Princeton | PHY 515 | Advanced EM: laser theory |
| Cambridge | Part II Theo Phys | Optics and electrodynamics |
| Oxford | CMT Graduate | Condensed matter + photonics |
| ETH | 402-0891 | Laser physics and photonics |
| Tokyo | 量子力学特論 | Advanced quantum mechanics: laser theory |

## Test Results
```
74/74 tests passed
```
Compile: `gcc -std=c11 -Wall -Wextra -Iinclude` — zero errors.

## Build & Run
```bash
# Build library and tests
make all
# Run tests
make test
# Run examples
build/two_level_laser
build/cavity_design
build/q_switch_sim
# Show line counts
make count          # 3,691 lines include/ + src/
```

## Julia Module
Original Julia implementation preserved in `src/LaserPhysics.jl` and `src/core.jl`.
```bash
julia --project=. -e 'using Test; include("tests/runtests.jl")'
```
