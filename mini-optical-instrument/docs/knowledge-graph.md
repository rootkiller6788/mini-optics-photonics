# Knowledge Graph: mini-optical-instrument

## L1: Definitions (COMPLETE)
Optical path length, contrast/visibility, numerical aperture, f-number, étendue,
Jones vector, Stokes vector, Mueller matrix, polarization ellipse, Poincaré sphere,
Fabry-Perot etalon, Michelson interferometer, Mach-Zehnder, Sagnac, diffraction grating,
prism spectrometer, Fresnel coefficients, thin film layer, transfer matrix,
ABCD matrix, Gaussian beam, cardinal points, Lagrange invariant.

## L2: Core Concepts (COMPLETE)
Polarization (linear/circular/elliptical), birefringence, optical activity,
two-beam/multiple-beam interference, diffraction (Fraunhofer), thin film interference,
paraxial optics, Gaussian beam propagation, optical system first-order design.

## L3: Mathematical Structures (COMPLETE)
Jones calculus (2x2 complex matrices), Mueller calculus (4x4 real matrices),
Stokes parameters (4-vector), Poincaré sphere (S^2), transfer matrix method (2x2 complex),
ABCD matrix algebra (symplectic Sp(2,R)), Airy function, Sellmeier/Cauchy dispersion.

## L4: Fundamental Laws (COMPLETE)
Malus's law, Fermat's principle (OPL), Fresnel equations, Snell's law,
Brewster's angle, Fabry-Perot transmission (Airy function), grating equation,
Rayleigh criterion, Abbe resolution, étendue conservation, Kogelnik ABCD law.

## L5: Computational Methods (COMPLETE)
Jones matrix composition, Mueller matrix composition, transfer matrix multiplication,
ABCD matrix composition and inversion, multilayer coating spectral calculation,
GDD numerical differentiation, Sellmeier evaluation, wave plate design.

## L6: Canonical Systems (COMPLETE)
Fabry-Perot interferometer, Michelson interferometer, Mach-Zehnder interferometer,
Sagnac interferometer, diffraction grating spectrometer, prism spectrometer,
quarter-wave plate, half-wave plate, single-layer AR coating, Bragg mirror,
thin lens, thick lens, two-lens system, Gaussian beam focusing.

## L7: Applications (COMPLETE)
- NASA space telescope spectroscopy (Hubble STIS, JWST NIRSpec)
- GPS satellite atomic clock calibration via spectroscopy
- Mars rover remote spectroscopy (Perseverance SuperCam/SHERLOC)
- ISO coating specifications for space optics
- Anti-reflection coating design (thin_film.c)
- Bragg mirror for laser cavities (thin_film.c)
- Fabry-Perot spectrum analyzer (example)
- Polarization state analyzer (example)

## L8: Advanced Topics (COMPLETE)
- Monte Carlo tolerance analysis for coating manufacturing yield
- Stochastic layer thickness variation modeling
- Group delay dispersion for ultrafast optics (thin_film.c)
- Thermal sensitivity of wave plates (polarization.c)
- Partially coherent light / van Cittert-Zernike (interferometry.c)

## L9: Research Frontiers (PARTIAL - documented)
- Metasurface optics (documented, not implemented)
- Photonic integrated circuits (documented, not implemented)
- Quantum optical sensing (documented, not implemented)
