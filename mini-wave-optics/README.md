# mini-wave-optics -- Wave Optics

> MIT 8.07 Electromagnetism II / Hecht Optics Ch.2-13 / Born & Wolf Principles of Optics

Wave optics: interference, diffraction, polarization, coherence,
Fourier optics, Gaussian beams, and thin-film optics.

## Module Status: COMPLETE

| Level | Name | Status |
|-------|------|--------|
| L1 | Definitions | Complete |
| L2 | Core Concepts | Complete |
| L3 | Math Structures | Complete |
| L4 | Fundamental Laws | Complete |
| L5 | Computational Methods | Complete |
| L6 | Canonical Systems | Complete |
| L7 | Applications | Partial+ (3 apps) |
| L8 | Advanced Topics | Partial+ (3 topics) |
| L9 | Research Frontiers | Partial (documented) |

## Core API

| Function | Description | Knowledge Level |
|----------|-------------|-----------------|
| wave_value_1d/3d | Plane wave evaluation | L1 |
| spherical_wave_3d | Outgoing spherical wave | L1 |
| standing_wave_1d | Standing wave | L1 |
| two_wave_interference | Two-beam interference formula | L4 |
| young_fringe_intensity | Young double-slit pattern | L6 |
| thin_film_reflectance | Single thin film reflectance | L6 |
| fabry_perot_response | Fabry-Perot Airy function | L6 |
| mach_zehnder_output | Mach-Zehnder interferometer | L6 |
| single_slit_intensity | Single-slit sinc^2 pattern | L6 |
| n_slit_intensity | N-slit grating pattern | L6 |
| circular_aperture_intensity | Airy pattern (J1) | L6 |
| fresnel_integrals | Cornu spiral integrals | L5 |
| jones_* | Jones calculus operations | L5 |
| stokes_* | Stokes parameter analysis | L5 |
| mueller_* | Mueller matrix operations | L5 |
| malus_law | Malus law I0 cos^2(theta) | L4 |
| fresnel_rs/rp/ts/tp | Fresnel equations | L4 |
| snell_law | Snell law of refraction | L4 |
| coherence_length_from_bandwidth | Temporal coherence | L1 |
| van_cittert_zernike_uniform | Spatial coherence | L8 |
| fourier_transform_1d | DFT | L5 |
| angular_spectrum_propagate | Angular spectrum method | L5 |
| mtf_diffraction_limited | Diffraction-limited MTF | L5 |
| gaussian_beam_* | Gaussian beam propagation | L6 |
| abcd_* | ABCD matrix elements | L5 |

## Core Theorems

| Theorem | Formula |
|---------|---------|
| Malus law | I = I0 cos^2(theta) |
| Fresnel reflectance | R = ((n2-n1)/(n2+n1))^2 (normal incidence) |
| Snell law | n1 sin(theta_i) = n2 sin(theta_t) |
| Brewster angle | theta_B = arctan(n2/n1) |
| Grating equation | d(sin theta_m + sin theta_i) = m lambda |
| Rayleigh criterion | Delta theta = 1.22 lambda / D |
| Airy function | T = 1/(1+F sin^2(delta/2)) |
| Gaussian beam width | w(z) = w0 sqrt(1+(z/z_R)^2) |
| ABCD law | q2 = (A q1+B)/(C q1+D) |
| Wiener-Khinchin | S(omega) = FT{Gamma(tau)} |

## Nine-School Course Mapping

| School | Course | Topics Covered |
|--------|--------|---------------|
| MIT | 8.07 EM II | Wave eq., polarization, Fresnel eq. |
| Stanford | PHYSICS 230 | EM waves, diffraction theory |
| Berkeley | PHYS 231 | Fourier optics, diffraction |
| Caltech | Ph 135 EM | Wave propagation, Fresnel eq. |
| Princeton | PHY 515 EM | Polarization, reflection/refraction |
| Cambridge | Part II Theo Phys | Interference, coherence |
| Oxford | Grad Optics | Fourier optics, Gaussian beams |
| ETH | 402-0891 | Electromagnetic optics |

## Build and Test



## Run Examples



## Line Count

include/ + src/ total >= 3000 lines
