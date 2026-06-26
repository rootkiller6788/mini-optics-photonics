# Course Tree — mini-nanophotonics

## Prerequisites
```
Classical Electrodynamics (Maxwell, wave equation)
    |
    +-- Solid State Physics (band structure, dielectric function)
    |
    +-- Quantum Mechanics (dipole transitions, Fermi golden rule)
    |
    +-- Numerical Methods (FDTD, eigenvalue problems)
    |
    v
Nanophotonics
```

## Internal Dependency Graph
```
nanophotonics.h (constants, types, vector math)
    |
    +-- nanophotonics.c (material models: Drude, Lorentz, KK)
    |       |
    |       +-- plasmonics.c (SPP, LSPR)
    |       +-- metamaterials.c (EMT, retrieval)
    |       +-- near_field.c (dipole emission, FRET)
    |
    +-- mie_scattering.c (Mie theory, Bessel functions)
    |       |
    |       +-- (independent: pure scattering theory)
    |
    +-- photonic_crystal.c (band structure, PWE)
    |       |
    |       +-- fresnel_transfer.c (TMM for 1D PhC)
    |
    +-- fresnel_transfer.c (Fresnel, TMM, coatings)
    |       |
    |       +-- (independent: thin-film optics)
    |
    +-- cavity_qed.c (Purcell, strong coupling, JC)
    |       |
    |       +-- near_field.c (dipole coupling)
    |
    +-- fdtd.c (Yee algorithm, PML, spectral analysis)
            |
            +-- (self-contained: computational EM)
```

## Knowledge Progression
1. **L1 Definitions** → Understand what quantities describe nanoscale light-matter interaction
2. **L2 Core Concepts** → Learn the key physical phenomena (SPP, LSPR, PBG, Purcell, NIM)
3. **L3 Math Structures** → Master the mathematical tools (vector calc, dyadics, Bessel, TMM, PWE, FDTD)
4. **L4 Fundamental Laws** → Know the governing equations (Drude, Fresnel, Mie, Purcell, KK, Casimir)
5. **L5 Computational Methods** → Implement the numerical techniques
6. **L6 Canonical Systems** → Solve the standard problems
7. **L7 Applications** → Apply to real-world problems
8. **L8 Advanced Topics** → Explore cutting-edge concepts
9. **L9 Research Frontiers** → Contribute to ongoing research
