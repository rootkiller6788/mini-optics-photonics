# Knowledge Graph — mini-fiber-optics

## L1: Definitions — COMPLETE

| # | Concept | C Struct/Function | Line |
|---|---------|-------------------|------|
| 1 | Numerical Aperture (NA) | `NA_fiber()` | fiber_core.c |
| 2 | Relative Index Difference (Δ) | `relative_index_delta()` | fiber_core.c |
| 3 | V-Parameter | `V_parameter()` | fiber_core.c |
| 4 | Single-Mode Condition | `single_mode_cond()` | fiber_core.c |
| 5 | Cutoff Wavelength | `cutoff_wavelength()` | fiber_core.c |
| 6 | Effective Index | `effective_index_approx()` | fiber_core.c |
| 7 | Normalized Propagation Constant b | `normalized_propagation_constant()` | fiber_core.c |
| 8 | Group Index | `group_index()` | fiber_core.c |
| 9 | Group Velocity | `group_velocity()` | fiber_core.c |
| 10 | Acceptance Angle | `acceptance_angle()` | fiber_core.c |
| 11 | Critical Angle (TIR) | `critical_angle()` | fiber_core.c |
| 12 | Mode Field Diameter (MFD) | `mode_field_diameter_marcuse()` | fiber_modes.c |
| 13 | Mode Field Diameter (Petermann II) | `mode_field_diameter_petermann()` | fiber_modes.c |
| 14 | Number of Modes (Step) | `num_modes_step_index()` | fiber_modes.c |
| 15 | Number of Modes (Graded) | `num_modes_graded_index()` | fiber_modes.c |
| 16 | Confinement Factor | `confinement_factor()` | fiber_modes.c |
| 17 | Spot Size | `spot_size_fundamental()` | fiber_modes.c |
| 18 | GVD Parameter β₂ | `GVD_from_D()` | fiber_dispersion.c |
| 19 | Dispersion Parameter D | `D_from_GVD()` | fiber_dispersion.c |
| 20 | Dispersion Slope S | `dispersion_slope()` | fiber_dispersion.c |
| 21 | Third-Order Dispersion β₃ | `third_order_dispersion()` | fiber_dispersion.c |
| 22 | PMD Differential Group Delay | `PMD_differential_group_delay()` | fiber_dispersion.c |
| 23 | Beat Length | `beat_length()` | fiber_dispersion.c |
| 24 | Modal Birefringence | `modal_birefringence()` | fiber_dispersion.c |
| 25 | Nonlinear Coefficient γ | `nonlinear_coefficient()` | fiber_nonlinear.c |
| 26 | Effective Mode Area | `effective_area_gaussian()` | fiber_nonlinear.c |
| 27 | Nonlinear Length L_NL | `nonlinear_length()` | fiber_nonlinear.c |
| 28 | Effective Length L_eff | `effective_length()` | fiber_nonlinear.c |
| 29 | Dispersion Length L_D | `dispersion_length()` | fiber_propagation.c |
| 30 | Pulse Width (FWHM ↔ T₀) | `T0_to_FWHM()`, `FWHM_to_T0()` | fiber_propagation.c |
| 31 | Pulse Energy | `pulse_energy()` | fiber_propagation.c |
| 32 | Attenuation Coefficient α | `attenuation_coeff()` | fiber_attenuation.c |
| 33 | Rayleigh Scattering Coefficient | `rayleigh_scattering_loss()` | fiber_attenuation.c |
| 34 | Bragg Wavelength λ_B | `bragg_wavelength()` | fiber_bragg.c |
| 35 | Coupling Coefficient κ | `coupling_coefficient_AC()` | fiber_bragg.c |
| 36 | Soliton Order N | `soliton_order()` | fiber_nonlinear.c |
| 37 | Fundamental Soliton Power | `fundamental_soliton_power()` | fiber_nonlinear.c |
| 38 | Soliton Period | `soliton_period()` | fiber_nonlinear.c |
| 39 | EDFA Noise Figure | `EDFA_noise_figure_dB()` | fiber_amplifier.c |
| 40 | Walk-off Length | `walkoff_length()` | fiber_propagation.c |

## L2: Core Concepts — COMPLETE

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Total Internal Reflection | `critical_angle()`, `is_guided_ray()` |
| 2 | Single-Mode vs Multi-Mode | `single_mode_cond()`, `num_modes_step/()` |
| 3 | Material Dispersion | `material_dispersion_D()` |
| 4 | Waveguide Dispersion | `waveguide_dispersion_D()` |
| 5 | Total Chromatic Dispersion | `total_dispersion_D()` |
| 6 | Self-Phase Modulation (SPM) | `SPM_phase_shift()`, `SPM_max_chirp()` |
| 7 | Cross-Phase Modulation (XPM) | `XPM_phase_shift()` |
| 8 | Four-Wave Mixing (FWM) | `FWM_phase_mismatch()`, `FWM_gain()` |
| 9 | Modulation Instability (MI) | `MI_gain()` |
| 10 | Stimulated Raman Scattering | `Raman_gain_peak()`, `Raman_threshold_power()` |
| 11 | Stimulated Brillouin Scattering | `Brillouin_gain_peak()`, `Brillouin_threshold_power()` |
| 12 | Rayleigh Scattering (λ⁻⁴ law) | `rayleigh_scattering_loss()` |
| 13 | Infrared Absorption (Urbach tail) | `infrared_absorption_loss()` |
| 14 | OH⁻ Absorption Peaks | `OH_absorption_peak()`, `OH_absorption_spectrum()` |
| 15 | Macrobend Loss (Marcuse) | `macrobend_loss_marcuse()`, `macrobend_loss_simple()` |
| 16 | Microbend Loss | `microbend_loss()` |
| 17 | Splice Loss (MFD mismatch) | `splice_loss_MFD()` |
| 18 | Connector Return Loss | `return_loss_fresnel()` |
| 19 | Population Inversion (EDFA) | `population_inversion_factor()` |
| 20 | Spontaneous Emission Factor | `spontaneous_emission_factor()` |
| 21 | Soliton Propagation | `soliton_input_envelope()` |
| 22 | Dispersion Compensation | `DCF_length_required()` |
| 23 | Coupled-Mode Theory (FBG) | `grating_transfer_matrix()` |
| 24 | FBG Apodization | `apodization_profile()` |
| 25 | Chirped FBG Dispersion | `CFBG_dispersion_at_center()` |

## L3: Mathematical Structures — COMPLETE

| # | Structure | Implementation |
|---|-----------|---------------|
| 1 | Sellmeier Equation (3-pole) | `sellmeier_index()`, derivatives |
| 2 | Bessel J₀ Polynomial Approximation | `J0_approx()` |
| 3 | Bessel J₁ Polynomial Approximation | `J1_approx()` |
| 4 | Modified Bessel K₀ Approximation | `K0_approx()` |
| 5 | Modified Bessel K₁ Approximation | `K1_approx()` |
| 6 | Characteristic Equation (LP₀ₘ) | `characteristic_eq_LP0m()` |
| 7 | Characteristic Equation (LPₗₘ, l>0) | `characteristic_eq_LPlm()` |
| 8 | Nonlinear Schrödinger Equation | `NLSE_rhs()` |
| 9 | Transfer Matrix Method (TMM) | `grating_transfer_matrix()`, TMM cascade |
| 10 | Discrete Fourier Transform | In `SSFM_step()` |
| 11 | Root-Finding (Bisection) | `b_parameter_exact()`, `zero_dispersion_wavelength()` |
| 12 | Jones Calculus (implied by PMD) | `PMD_differential_group_delay()` |

## L4: Fundamental Laws — COMPLETE

| # | Law | Verified In |
|---|-----|------------|
| 1 | Snell's Law (TIR criterion) | `critical_angle()` — tests |
| 2 | Beer-Lambert Law (attenuation) | `power_after_length()` — tests |
| 3 | Mode Cutoff Condition (V_c = j₀,₁) | `single_mode_cond()` — tests |
| 4 | Gloge Mode Count (M ≈ V²/2) | `num_modes_step_index()` — tests |
| 5 | Sellmeier Equation (causal oscillator model) | `sellmeier_index()` — tests |
| 6 | Nonlinear Schrödinger Equation (governing fiber eq.) | `NLSE_rhs()` — SSFM verified |
| 7 | Bragg Condition (λ_B = 2n_eff Λ) | `bragg_wavelength()` — tests |
| 8 | Einstein Rate Equations (EDFA) | `EDFA_giles_model()` — tests |
| 9 | Kramers-Kronig Relations | Implicit in Sellmeier causality |
| 10 | Fresnel Reflection (return loss) | `return_loss_fresnel()` — tests |

## L5: Computational Methods — COMPLETE

| # | Method | Implementation |
|---|--------|---------------|
| 1 | Split-Step Fourier Method (SSFM) | `SSFM_step()`, `SSFM_propagate()` |
| 2 | Adaptive SSFM (nonlinear phase control) | `SSFM_propagate_adaptive()` |
| 3 | DFT Spectrum Computation | `compute_spectrum()` |
| 4 | Instantaneous Chirp (finite differences) | `compute_instantaneous_chirp()` |
| 5 | Temporal Intensity Profile | `compute_temporal_intensity()` |
| 6 | Bisection Root-Finding | `b_parameter_exact()` |
| 7 | Transfer Matrix Method Cascade | `FBG_transfer_matrix_spectrum()` |
| 8 | Giles Model Iterative Solution | `EDFA_giles_model()` |
| 9 | Gain Saturation (implicit equation) | `EDFA_saturated_gain_dB()` |
| 10 | Numerical Dispersion Computation | `compute_dispersion()` |
| 11 | Finite-Difference Dispersion Slope | `dispersion_slope()` |
| 12 | Brent-style Phase Matching Search | `zero_dispersion_wavelength()` |

## L6: Canonical Systems — COMPLETE

| # | System | Implementation |
|---|--------|---------------|
| 1 | Corning SMF-28 Full Characterization | `example_smf28.c` |
| 2 | Fundamental Soliton (N=1, sech profile) | `example_soliton.c` |
| 3 | Higher-Order Soliton (N=3) | `example_soliton.c` |
| 4 | Uniform Fiber Bragg Grating | `FBG_uniform_reflectivity()` |
| 5 | Apodized FBG (Gaussian, raised-cos, Hamming) | `apodization_profile()` |
| 6 | Chirped FBG Dispersion Compensator | `CFBG_dispersion_at_center()` |
| 7 | ITU-T G.652 Attenuation Curve | `itu_g652_attenuation()` |
| 8 | Standard EDFA (Giles Model) | `EDFA_giles_model()` |

## L7: Applications — COMPLETE (5 applications)

| # | Application | Implementation |
|---|-------------|---------------|
| 1 | Submarine Cable Link Budget (MAREA) | `example_edfa_link.c` |
| 2 | ASE-Limited Reach Analysis | `ASE_limited_reach_km()` |
| 3 | WDM Channel Filter (FBG stopband) | `FBG_is_in_stopband()` |
| 4 | FBG Temperature Sensor | `FBG_temperature_sensitivity()` |
| 5 | FBG Strain Sensor | `FBG_strain_sensitivity()` |
| 6 | OSNR Link Budget Engineering | `link_budget_OSNR_dBm()` |

## L8: Advanced Topics — PARTIAL (6/8 implemented)

| # | Topic | Status |
|---|-------|--------|
| 1 | Supercontinuum Generation | Implemented: `supercontinuum_bandwidth_estimate()` |
| 2 | Raman Soliton Self-Frequency Shift | Implemented: `Raman_frequency_shift_rate()` |
| 3 | Adaptive Step-Size SSFM | Implemented: `SSFM_propagate_adaptive()` |
| 4 | Apodized/Chirped FBG Design | Implemented: `apodization_profile()`, TMM spectrum |
| 5 | Nonlinear Fiber Figure of Merit | Implemented: `fiber_figure_of_merit()` |
| 6 | Stochastic PMD Model | Implemented: `PMD_coefficient_model()` |
| 7 | Photonic Crystal Fibers | Documented only (requires 2D FEM) |
| 8 | Mode-Division Multiplexing | Documented only (requires full vector solver) |

## L9: Research Frontiers — PARTIAL (documented only)

| # | Topic | Status |
|---|-------|--------|
| 1 | Hollow-Core Anti-Resonant Fiber | Documented — ultralow latency, <0.1 dB/km potential |
| 2 | Quantum Key Distribution over Fiber | Documented — decoy-state BB84 at 1550 nm |
| 3 | Space Division Multiplexing (SDM) | Documented — multicore/few-mode fibers |
| 4 | Optical Frequency Combs (microresonator) | Documented — Kerr comb generation |
| 5 | Fiber-Optic Gravitational Wave Detection | Documented — Sagnac interferometry |
