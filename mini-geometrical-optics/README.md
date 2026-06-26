# mini-geometrical-optics -- Geometrical Optics

> MIT 8.07 Electromagnetism II | Hecht "Optics" Ch.4-6
> Born & Wolf "Principles of Optics" | Siegman "Lasers" Ch.15

## Module Status: COMPLETE

- **L1 Definitions**: Complete (10+ struct/enum types)
- **L2 Core Concepts**: Complete (Fermat, OPL, Snell, image formation)
- **L3 Math Structures**: Complete (ABCD matrix algebra, YNU iteration)
- **L4 Fundamental Laws**: Complete (Snell, Fresnel, TIR, lens maker, Gaussian)
- **L5 Computational Methods**: Complete (ABCD, YNU ray trace, MTF, Seidel)
- **L6 Canonical Systems**: Complete (telescope, microscope, camera, eye)
- **L7 Applications**: Partial+ (camera exposure, fiber coupling, lens bending)
- **L8 Advanced Topics**: Partial+ (Seidel aberrations, Zernike, dispersion)
- **L9 Research Frontiers**: Partial (documented)

## API Reference

| Category | Key Functions |
|----------|--------------|
| Snell / Fresnel | `go_snell_refraction`, `go_fresnel_r_s`, `go_fresnel_r_p`, `go_fresnel_full`, `go_critical_angle`, `go_brewster_angle`, `go_normal_reflectance`, `go_evanescent_penetration` |
| Lens Imaging | `go_lens_maker_thin`, `go_lens_maker_thick`, `go_thin_lens_image_distance`, `go_newtonian_image_distance`, `go_lateral_magnification`, `go_spherical_mirror_focal`, `go_thick_lens_cardinal_points`, `go_two_lens_equivalent_focal` |
| ABCD Matrix | `go_abcd_identity`, `go_abcd_translation`, `go_abcd_refraction_spherical`, `go_abcd_thin_lens`, `go_abcd_mirror`, `go_abcd_compose`, `go_abcd_effective_focal`, `go_abcd_principal_planes` |
| Ray Tracing | `go_paraxial_trace`, `go_marginal_ray_trace`, `go_chief_ray_trace`, `go_finite_conjugate_trace`, `go_reverse_ray_trace`, `go_skew_ray_trace` |
| Aperture / DOF | `go_f_number`, `go_numerical_aperture`, `go_rayleigh_criterion_angle`, `go_airy_disk_radius`, `go_mtf_diffraction_limited`, `go_depth_of_field_near`, `go_hyperfocal_distance` |
| Aberrations | `go_spherical_aberration_longitudinal`, `go_coma_tangential`, `go_astigmatism`, `go_field_curvature_radius`, `go_distortion_relative`, `go_chromatic_longitudinal`, `go_achromatic_doublet`, `go_zernike`, `go_seidel_coefficients` |
| Canonical Systems | `go_telescope_keplerian_magnification`, `go_telescope_galilean_magnification`, `go_microscope_total_magnification`, `go_camera_fov`, `go_schematic_eye_image_height`, `go_microscope_resolution` |
| Materials | `go_sellmeier_index`, `go_cauchy_index`, `go_abbe_number`, `go_glass_bk7_index`, `go_glass_f2_index`, `go_glass_sf11_index`, `go_refractive_index_air` |
| OPL / Fermat | `go_optical_path_length`, `go_fermat_minimum_opl` |
| Utility | `go_deg2rad`, `go_rad2deg`, `go_safe_asin`, `go_golden_section_min` |

## Core Theorems

1. **Snell Law** (1621): n1 sin(θ1) = n2 sin(θ2) -- derived from Fermat principle
2. **Fresnel Equations** (1823): Amplitude reflection/transmission at dielectric interfaces
3. **Brewster Angle** (1815): θ_B = arctan(n2/n1), r_p(θ_B) = 0
4. **Lens Maker Formula**: 1/f = (n-1)(1/R1 - 1/R2)
5. **Gaussian Lens Equation**: 1/f = 1/s_o + 1/s_i
6. **ABCD Law**: [y2; nu2] = [A B; C D] [y1; nu1]
7. **Rayleigh Criterion**: Δθ = 1.22 λ / D
8. **Seidel Aberrations**: 5 primary monochromatic aberrations (3rd order)
9. **Fermat Principle**: Light path minimizes OPL = ∫ n ds
10. **Lagrange Invariant**: n y θ = constant through system

## Build & Run

```bash
make          # build static library libgeometricaloptics.a
make test     # run 29 assertion-based tests
make examples # build example programs
./build/example_example_telescope  # telescope design
./build/example_example_camera     # camera lens analysis
./build/example_example_fresnel    # Fresnel equations table
```

## 9-School Curriculum Mapping

| School | Course | Topics Covered |
|--------|--------|---------------|
| MIT | 8.07 EM II | Fresnel equations, polarization, Brewster angle |
| Stanford | PHYSICS 230 GR | ABCD matrices, paraxial optics |
| Berkeley | PHYS 231 GR | Ray tracing, lens design |
| Caltech | Ph 106 CM | Fermat principle, Lagrangian optics |
| Princeton | PHY 515 EM | Reflection, refraction, Snell law |
| Cambridge | Part II Theo Phys | Seidel aberrations, Zernike polynomials |
| Oxford | CMT/GR | Optical systems, diffraction limits |
| ETH | 402-0891 | GRIN optics, ray equation |
| Tokyo | 量子力学 | Evanescent waves, FTIR |

## Code Metrics

```
include/geometrical_optics.h:  370 lines  (1 header)
src/*.c:                      2746 lines  (9 source files)
tests/test_core.c:              76 lines  (29 tests)
examples/*.c:                   90 lines  (3 examples)
TOTAL (include+src):          3116 lines  >= 3000 threshold
```

## Completion Checklist

- [x] include/ + src/ total >= 3000 lines
- [x] make compiles without errors
- [x] make test passes 29/29
- [x] 3 end-to-end examples compile and run
- [x] No TODO/FIXME/stub/placeholder
- [x] README.md with COMPLETE status
- [x] Knowledge docs (knowledge-graph.md, coverage-report.md)
- [x] 9-school curriculum mapping
