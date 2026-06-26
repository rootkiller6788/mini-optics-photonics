# Course Tree: mini-optical-instrument

## Prerequisite Knowledge Dependencies

```
                optical-instrument
                       |
        +--------------+--------------+
        |              |              |
   polarization    interferometry  spectroscopy
        |              |              |
   EM waves      wave optics    diffraction
        |              |              |
   complex numbers  phasors     Fourier optics
        |
   linear algebra (2x2, 4x4 matrices)
        |
   trigonometry (sin/cos/tan)
```

## Dependency Graph (Bottom-Up)

### Foundation Layer
1. Trigonometry & complex numbers
   - sin, cos, tan, atan2, exp(i*theta)
   - Required by: ALL modules

2. Linear algebra
   - Matrix multiplication, determinants, inverses
   - Required by: polarization (Jones/Mueller), thin_film (transfer matrix), ray_tracing (ABCD)

3. Wave physics
   - Wave equation, phase, amplitude, intensity
   - Required by: interferometry, thin_film

### Core Layer
4. Electromagnetic optics
   - Maxwell equations -> EM waves, polarization, reflection/refraction
   - Required by: polarization, thin_film (Fresnel equations)

5. Interference theory
   - Two-beam interference, multiple-beam interference, coherence
   - Required by: interferometry, thin_film (coating design)

6. Diffraction theory
   - Fraunhofer diffraction, grating equation, resolving power
   - Required by: spectroscopy

### Application Layer
7. Optical instrument design
   - All core modules integrated for instrument simulation
   - Examples: Fabry-Perot analyzer, polarization controller, AR coating designer

## Module Dependencies Within This Package

```
optical_instrument.h (base types: OPL, visibility, f/#, NA, resolution, etendue)
    |
    +-- polarization.h (Jones, Mueller, Stokes, Poincare, wave plates)
    |       depends: complex.h, math.h, optical_instrument.h (for constants)
    |
    +-- interferometry.h (FP, Michelson, MZ, Sagnac)
    |       depends: math.h, optical_instrument.h
    |
    +-- spectroscopy.h (grating, prism, resolving power)
    |       depends: math.h, optical_instrument.h
    |
    +-- thin_film.h (Fresnel, transfer matrix, AR/HR coatings)
    |       depends: complex.h, math.h, optical_instrument.h
    |
    +-- ray_tracing.h (ABCD, Gaussian beams, cardinal points)
            depends: math.h, optical_instrument.h
```

## Key Theorems Used (With Sources)

| Theorem | Source | Module |
|---------|--------|--------|
| Malus law (1809) | Malus, "Sur une propriete de la lumiere reflechie" | polarization |
| Fabry-Perot Airy function (1899) | Fabry & Perot, "Theorie et applications..." | interferometry |
| Grating equation | Fraunhofer (1821), Rowland (1882) | spectroscopy |
| Fresnel equations (1823) | Fresnel, "Memoire sur la loi des modifications..." | thin_film |
| Rayleigh criterion (1879) | Rayleigh, "Investigations in Optics" | optical_instrument |
| Abbe resolution (1873) | Abbe, "Beitrage zur Theorie des Mikroskops" | optical_instrument |
| Michelson visibility (1890) | Michelson, "On the Application of Interference..." | optical_instrument |
| Sagnac effect (1913) | Sagnac, "L'ether lumineux..." | interferometry |
| Kogelnik ABCD law (1966) | Kogelnik & Li, "Laser Beams and Resonators" | ray_tracing |
| Transfer matrix method | Abeles (1950), Macleod (1969) | thin_film |
