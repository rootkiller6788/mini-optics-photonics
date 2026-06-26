# Gap Report: mini-optical-instrument

## Priority 1 (Must Address for COMPLETE)
- L7: Need 2+ more real-world application examples (OCT, spectroscopy data, laser metrology)
- L8: Need 1+ more advanced topic implementation (adaptive optics, nonlinear optics)

## Priority 2 (Should Address)
- L7: Spectrometer calibration with real grating data (e.g., NASA spectrometer specs)
- L8: Bayesian/MCMC for coating design optimization
- L8: Time-varying polarization analysis (rotating wave plates)

## Priority 3 (Nice to Have)
- L9: Metasurface phase profile computation prototype
- L9: Simple photonic integrated circuit (MMI coupler) simulation
- Additional Lean 4 theorems for etendue conservation proof
- Entanglement-based quantum optical sensing concept

## Coverage Gaps by Level

### L1: No gaps
All core definitions present: OPL, visibility, f-number, NA, resolution criteria,
étendue, Jones/Stokes/Mueller types, interferometer types, grating types,
Fresnel coefficients, thin film structures, ABCD matrix, Gaussian beam.

### L2: No gaps
Polarization, interference, diffraction, thin film interference, paraxial optics,
all have dedicated implementation modules.

### L3: No gaps
Matrix algebras (complex 2x2, real 4x4, real 2x2) all implemented with composition
operations. Dispersion models (Cauchy, Sellmeier) implemented.

### L4: No gaps
All major optical laws verified in tests. Malus law, Fabry-Perot transmission,
grating equation, Fresnel equations, Rayleigh/Abbe criteria.

### L5: No gaps
All algorithms have concrete implementations. Matrix cascading, spectral computation,
GDD differentiation, dispersion evaluation.

### L6: No gaps
All canonical instruments have computation functions: FP, Michelson, MZ, Sagnac,
grating spectrometer, prism spectrometer, wave plates, AR coatings, Bragg mirrors,
lens systems, Gaussian beams.

### L7: Minor gaps
Current: 3 application examples + spectrometer/coating design functions.
Missing: OCT simulation, astronomical spectroscopy, laser metrology.
Status: Partial (1/2) - need 2 more substantial applications.

### L8: Minor gaps
Current: GDD for ultrafast optics, thermal sensitivity analysis.
Missing: Adaptive optics control, nonlinear harmonic generation,
computational ghost imaging.
Status: Partial (1/2) - need 1 more advanced topic.

### L9: Expected - no implementation required
Documented research frontiers: metasurfaces, photonic ICs, quantum sensing.
Implementation not required for COMPLETE per SKILL.md.
