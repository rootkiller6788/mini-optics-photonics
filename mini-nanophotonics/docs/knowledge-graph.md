# Knowledge Graph — mini-nanophotonics

## L1: Definitions — COMPLETE
| Item | C Implementation | Location |
|------|-----------------|----------|
| Drude model eps(omega) | `np_drude_eps()` | src/nanophotonics.c |
| Drude-Lorentz model | `np_lorentz_drude_eps()` | src/nanophotonics.c |
| Lorentz oscillator | `np_lorentz_eps()` | src/nanophotonics.c |
| Complex refractive index | `np_refractive_index()` | src/nanophotonics.c |
| Absorption coefficient | `np_absorption_coeff()` | src/nanophotonics.c |
| Skin depth | `np_skin_depth()` | src/nanophotonics.c |
| Plasma frequency | `np_plasma_frequency()` | src/nanophotonics.c |
| Mie size parameter | `np_mie_size_param()` | src/mie_scattering.c |
| SPP dispersion k_spp | `np_spp_dispersion()` | src/plasmonics.c |
| SPP propagation length | `np_spp_propagation_length()` | src/plasmonics.c |
| LSPR (Frohlich) condition | `np_lspr_condition_sphere()` | src/plasmonics.c |
| Fresnel coefficients | `np_fresnel_rs/rp/ts/tp()` | src/fresnel_transfer.c |
| Purcell factor | `np_purcell_factor()` | src/cavity_qed.c |
| Quality factor | `np_quality_factor()` | src/cavity_qed.c |
| Metamaterial n_eff, z_eff | `np_metamaterial_n/impedance()` | src/metamaterials.c |
| Near-field vs far-field | `np_dipole_radiation_far()` | src/near_field.c |
| Dyadic Green function | `np_greens_homogeneous()` | src/near_field.c |

## L2: Core Concepts — COMPLETE
| Concept | Function(s) | Source |
|---------|------------|--------|
| SPP bound electromagnetic waves | `np_spp_dispersion`, penetration depths | plasmonics.c |
| Localized SPR in nanoparticles | `np_lspr_condition_*`, `np_clausius_mossotti` | plasmonics.c |
| Photonic bandgap (Bragg) | `np_bragg_wavelength`, `np_phc_1d_gap_width` | photonic_crystal.c |
| Purcell enhancement/inhibition | `np_purcell_factor`, `np_modified_emission_rate` | cavity_qed.c |
| Strong coupling regime | `np_strong_coupling_check`, `np_vacuum_rabi_splitting` | cavity_qed.c |
| Negative refraction | `np_negative_index_check`, `np_metamaterial_n` | metamaterials.c |
| Effective medium theory | `np_maxwell_garnett`, `np_bruggeman_eps` | metamaterials.c |
| Total internal reflection | `np_critical_angle`, `np_evanescent_decay_length` | fresnel_transfer.c, near_field.c |
| Brewster angle | `np_brewster_angle` | fresnel_transfer.c |
| FRET (Forster transfer) | `np_fret_rate`, `np_forster_radius` | near_field.c |

## L3: Mathematical Structures — COMPLETE
| Structure | Implementation | Location |
|-----------|---------------|----------|
| 3-vectors (real/complex) | `np_vec3`, `np_cvec3`, all operations | nanophotonics.c |
| Dyadic tensors (3x3) | `np_dyadic`, all operations | nanophotonics.c |
| Riccati-Bessel functions | `np_riccati_bessel_psi/chi/xi` | mie_scattering.c |
| Mie angular functions S1,S2 | `np_mie_S12`, pi_n, tau_n recurrence | mie_scattering.c |
| Transfer matrix (2x2) | `np_tmm_layer_matrix`, `np_tmm_stack_matrix` | fresnel_transfer.c |
| Plane wave expansion | `np_pwe_tm/te_band_square` | photonic_crystal.c |
| Depolarization factors | `np_depol_factor_prolate/oblate` | plasmonics.c |
| Optical conductivity | `np_drude_conductivity` | nanophotonics.c |
| Angular spectrum | `np_angular_spectrum_propagation` | near_field.c |
| Yee lattice (FDTD) | `np_fdtd_2d_alloc`, staggered grid | fdtd.c |
| DOS & LDOS | `np_optical_dos_vacuum`, `np_ldos_band_edge` | photonic_crystal.c |

## L4: Fundamental Laws — COMPLETE
| Law/Theorem | Implementation/Test | Location |
|-------------|-------------------|----------|
| Drude free-electron model | `np_drude_eps()` | nanophotonics.c |
| Lorentz oscillator model | `np_lorentz_eps()` | nanophotonics.c |
| Fresnel equations (TE+TM) | All 4 amplitude + 4 power coefficients | fresnel_transfer.c |
| Mie theory (full) | `np_mie_full()`, `np_mie_coefficients()` | mie_scattering.c |
| Purcell formula | `np_purcell_factor()` | cavity_qed.c |
| Kramers-Kronig relations | `np_kramers_kronig_eps2()` | nanophotonics.c |
| f-sum rule | `np_f_sum_rule()` | nanophotonics.c |
| Clausius-Mossotti relation | `np_clausius_mossotti()` | plasmonics.c |
| Maxwell Garnett formula | `np_maxwell_garnett()` | metamaterials.c |
| Casimir force | `np_casimir_force_plate()` | near_field.c |
| Bragg condition | `np_bragg_wavelength()` | photonic_crystal.c |

## L5: Computational Methods — COMPLETE
| Method | Implementation | Location |
|--------|---------------|----------|
| FDTD (Yee, TMz 2D) | `np_fdtd_2d_alloc/step/run_probe` | fdtd.c |
| Transfer Matrix Method | `np_tmm_stack_matrix/reflection/transmission` | fresnel_transfer.c |
| Plane Wave Expansion | `np_pwe_tm/te_band_square` | photonic_crystal.c |
| Mie series summation | `np_mie_full` with Wiscombe truncation | mie_scattering.c |
| NRW parameter retrieval | `np_nrw_retrieval` | metamaterials.c |
| DFT for FDTD spectra | `np_fdtd_transmission_spectrum` | fdtd.c |
| PML absorbing boundary | `np_fdtd_1d_pml_apply` | fdtd.c |
| Courant stability | `np_fdtd_courant_2d` | fdtd.c |
| Numerical dispersion | `np_fdtd_numerical_dispersion` | fdtd.c |
| Iterative Bruggeman solver | `np_bruggeman_eps` with Newton-Raphson | metamaterials.c |
| Downward recurrence (Mie) | `mie_Dn()` (static) | mie_scattering.c |

## L6: Canonical Systems — COMPLETE
| System | Implementation | Location |
|--------|---------------|----------|
| Mie: Au nanosphere spectrum | ex1_mie_spectrum.c | examples/ |
| SPP: Ag/air dispersion | ex2_spp_dispersion.c | examples/ |
| PhC: GaAs/AlAs Bragg stack | ex3_phc_bandgap.c | examples/ |
| Cavity: FP + PhC Purcell | ex4_purcell_factor.c | examples/ |
| Metamaterial: MG + SRR + NIM | ex5_metamaterial.c | examples/ |
| Rayleigh scattering limit | `np_rayleigh_Q_sca/abs` | mie_scattering.c |
| Fabry-Perot modes | `np_fabry_perot_modes` | cavity_qed.c |
| Bragg mirror design | `np_bragg_mirror_design` | fresnel_transfer.c |
| AR coating design | `np_ar_coating_single` | fresnel_transfer.c |
| Dipole near metal surface | `np_dipole_image_field` | near_field.c |
| Core-shell Mie (Aden-Kerker) | `np_core_shell_mie_coeff` | mie_scattering.c |
| Wire medium plasma freq | `np_wire_medium_omega_p` | metamaterials.c |
| SRR magnetic resonance | `np_srr_resonance_freq` | metamaterials.c |

## L7: Applications — PARTIAL (2+)
| Application | Implementation | Location |
|-------------|---------------|----------|
| Nanoparticle spectroscopy (Au LSPR) | ex1_mie_spectrum.c | examples/ |
| Plasmonic biosensing (SPP shift) | np_plasmon_ruler_shift | src/plasmonics.c |
| Anti-reflection coating design | np_ar_coating_single | src/fresnel_transfer.c |
| Bragg mirror for VCSELs | np_bragg_mirror_design | src/fresnel_transfer.c |

## L8: Advanced Topics — PARTIAL (3+)
| Topic | Implementation | Location |
|-------|---------------|----------|
| Fano resonance | `np_fano_asymmetry` | src/plasmonics.c |
| Plasmon ruler | `np_plasmon_ruler_shift` | src/plasmonics.c |
| Transformation optics (cloak) | `np_cylindrical_cloak_eps` | src/metamaterials.c |
| Hyperbolic metamaterials | `np_hyperbolic_dispersion` | src/metamaterials.c |
| Jaynes-Cummings ladder | `np_jaynes_cummings_energies` | src/cavity_qed.c |
| Optical forces (tweezers) | `np_optical_force_rayleigh` | src/near_field.c |
| Zak phase (topology) | `np_zak_phase_1d` | src/photonic_crystal.c |
| Chirped mirror dispersion | `np_chirped_mirror_dispersion` | src/fresnel_transfer.c |

## L9: Research Frontiers — PARTIAL (documented)
| Topic | Status |
|-------|--------|
| Quantum plasmonics | Documented in cavity_qed.c (Jaynes-Cummings) |
| Topological photonics | Implemented via np_zak_phase_1d |
| Casimir forces | Implemented via np_casimir_force_plate |
| Metamaterial cloaking | Implemented via np_cylindrical_cloak_eps |
