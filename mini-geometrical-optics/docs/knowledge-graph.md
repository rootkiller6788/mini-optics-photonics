# Knowledge Graph -- mini-geometrical-optics

## L1: Definitions (Complete)
- OpticalRay: paraxial ray (y, nu) representation
- OpticalMaterial: refractive index data (n_d, n_F, n_C, v_d)
- OpticalSurface: surface (R, type, indices, aperture)
- OpticalSystem: sequential surface system
- Lens: thin/thick lens parameters
- FresnelCoeff: amplitude and power coefficients
- SeidelAberrations: 5 primary aberration coefficients
- ABCDMatrix: 2x2 ray transfer matrix
- Polarization: s (TE) and p (TM) states
- SurfaceType: flat, spherical, aspheric, parabolic

## L2: Core Concepts (Complete)
- Fermat principle of least time (go_fermat_minimum_opl)
- Optical path length (go_optical_path_length)
- Rectilinear propagation (ABCD translation matrix)
- Reflection law (mirror functions)
- Refraction law (Snell law, scalar + vector)
- Image formation (thin/thick lens equations)
- Paraxial approximation (YNU ray tracing)
- Optical invariant / etendue (go_optical_invariant)

## L3: Mathematical Structures (Complete)
- ABCD 2x2 matrix algebra (compose, determinant, apply)
- YNU paraxial iteration
- Principal plane extraction from system matrix
- Eikonal equation gradient
- Golden-section optimization (Fermat principle)
- Surface sag equations (spherical, aspheric)

## L4: Fundamental Laws (Complete)
- Snell law of refraction (scalar + 3D vector)
- Fresnel equations (s and p, amplitude + power)
- Total internal reflection (critical angle, evanescent depth)
- Brewster angle (polarization by reflection)
- Lens maker formula (thin + thick)
- Gaussian lens equation (1/f = 1/s_o + 1/s_i)
- Newtonian lens formula (x_o * x_i = f^2)
- Mirror equation (1/f = 1/s_o + 1/s_i, f = -R/2)
- Magnification laws (lateral, angular, longitudinal)
- Gullstrand thick lens formulas
- Lagrange invariant (det(ABCD) = n_in/n_out)

## L5: Computational Methods (Complete)
- ABCD matrix method for paraxial optics
- YNU sequential ray tracing
- Marginal ray trace (aperture analysis)
- Chief ray trace (field analysis)
- Skew ray trace (3D, non-meridional)
- Reverse ray trace (ghost analysis)
- Finite conjugate trace
- Golden-section 1D minimization
- MTF computation (diffraction-limited)
- Seidel coefficient computation from ray trace data

## L6: Canonical Systems (Complete)
- Keplerian telescope (magnification, tube length, resolving power)
- Galilean telescope (erect image)
- Compound microscope (total magnification, resolution, DOF)
- Camera (FOV, exposure, DOF, hyperfocal distance)
- Human eye (Gullstrand model, near/far point, retinal illuminance)
- Snell window (underwater viewing angle)
- N-lens combination
- Optimal lens bending

## L7: Applications (Partial+)
- Camera exposure calculation (Sunny 16 rule)
- Lens design: optimal bending for minimum spherical aberration
- Achromatic doublet design
- Fiber coupling: acceptance angle
- Pixel size: Nyquist sampling criterion
- Image irradiance: camera equation

## L8: Advanced Topics (Partial+)
- Seidel primary aberrations (spherical, coma, astigmatism, field curvature, distortion)
- Chromatic aberration (longitudinal and lateral)
- Achromatic doublet design equations
- Zernike polynomials (Noll indices 1-9)
- RMS wavefront error
- Strehl ratio (Marechal approximation)
- Sellmeier dispersion equation
- Cauchy dispersion equation
- Stress-optic birefringence
- Thermo-optic coefficient dn/dT
- Glass map classification (crown/flint)

## L9: Research Frontiers (Partial)
- Documented: Gaussian beam propagation, GRIN optics
- Not implemented: metamaterials, transformation optics, computational ghost imaging
