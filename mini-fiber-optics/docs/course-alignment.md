# Course Alignment — mini-fiber-optics

## MIT: 8.07 Electromagnetism II
| Topic | Module Coverage |
|-------|----------------|
| Waveguides and optical fibers | `fiber_core.h/c` — NA, V-parameter, TIR |
| Maxwell equations in cylindrical coordinates | `fiber_modes.h/c` — characteristic equation |
| Bessel functions for circular waveguides | `J0_approx`, `J1_approx`, mode cutoffs |
| TE/TM/HE modes → LP mode approximation | `LPMode` struct, LP mode chart |

## Stanford: EE 236A / PHYSICS 230 (Photonics)
| Topic | Module Coverage |
|-------|----------------|
| Optical fiber modes and dispersion | `fiber_modes`, `fiber_dispersion` |
| Nonlinear optics in fibers (Kerr, SPM, XPM) | `fiber_nonlinear` |
| Soliton propagation | `example_soliton.c`, `soliton_order()` |
| Fiber amplifiers (EDFA, Raman) | `fiber_amplifier` |
| Fiber Bragg gratings | `fiber_bragg` |

## Berkeley: EE 230B (Fiber-Optic Communications)
| Topic | Module Coverage |
|-------|----------------|
| Attenuation and dispersion in fibers | `fiber_attenuation`, `fiber_dispersion` |
| Nonlinear effects (SPM, XPM, FWM) | `fiber_nonlinear` |
| Modulation instability | `MI_gain()` |
| Optical amplification (EDFA, Raman, SOA) | `fiber_amplifier` |
| System design and link budget | `example_edfa_link.c` |

## Caltech: Ph 135 (Optics and Photonics)
| Topic | Module Coverage |
|-------|----------------|
| Guided wave optics | `fiber_core`, `fiber_modes` |
| Fiber dispersion and pulse propagation | `fiber_dispersion`, `fiber_propagation` |
| Nonlinear pulse propagation (NLSE) | `NLSE_rhs()`, SSFM |
| Fiber sensors | `FBG_temperature_sensitivity()`, `FBG_strain_sensitivity()` |

## Princeton: ELE 559 (Photonics Systems)
| Topic | Module Coverage |
|-------|----------------|
| Optical fiber waveguides | `fiber_core`, `fiber_modes` |
| Dispersion management | `DCF_length_required()`, `CFBG_dispersion_at_center()` |
| Optical amplification | `fiber_amplifier` |
| WDM systems and components | `FBG_is_in_stopband()`, WDM filter |
| Noise and OSNR analysis | `link_budget_OSNR_dBm()`, `ASE_limited_reach_km()` |

## Cambridge: Part II Theoretical Physics — Optics
| Topic | Module Coverage |
|-------|----------------|
| Electromagnetic wave propagation in fibers | `fiber_core`, `fiber_modes` |
| Dispersion theory (Sellmeier, Kramers-Kronig) | `sellmeier_index()` |
| Nonlinear optics (χ³ processes) | `fiber_nonlinear` |
| Solitons in fibers | `soliton_order()`, SSFM |

## Oxford: Optics and Photonics (MPhys)
| Topic | Module Coverage |
|-------|----------------|
| Waveguide theory | `fiber_modes` — LP modes, MFD, confinement |
| Optical fiber communication systems | `example_edfa_link.c` |
| Nonlinear fiber optics | `SPM_phase_shift()`, `XPM_phase_shift()` |
| Speciality fibers (PCF, PMF) | `FiberType` enum, `modal_birefringence()` |

## ETH Zurich: 402-0883-00L Photonics
| Topic | Module Coverage |
|-------|----------------|
| Optical waveguides and fibers | `fiber_core`, `fiber_modes` |
| Fiber nonlinearities | `fiber_nonlinear` |
| Ultrashort pulse propagation | `fiber_propagation` — SSFM, chirp |
| Fiber lasers and amplifiers | `fiber_amplifier` |
| FBG devices | `fiber_bragg` — TMM, apodization |

## Tokyo: Physics of Optical Fibers
| Topic | Module Coverage |
|-------|----------------|
| Fiber fabrication and characteristics | `FiberParams`, `FiberType` |
| Transmission characteristics | `fiber_dispersion`, `fiber_attenuation` |
| Nonlinear fiber optics | `fiber_nonlinear` |
| Optical soliton communication | `example_soliton.c` |
| Fiber-optic sensing | `FBG_temperature_sensitivity()`, `FBG_strain_sensitivity()` |
