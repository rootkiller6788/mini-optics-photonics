# mini-quantum-optics — Quantum Optics

> MIT 8.07 / Scully & Zubairy / Walls & Milburn / Mandel & Wolf

## Module Status: COMPLETE

- **L1 Definitions**: Complete (18 structs, 8 operators, 6 state types)
- **L2 Core Concepts**: Complete (photon statistics, quadrature, non-classicality)
- **L3 Math Structures**: Complete (operator algebra, Wigner/Q/P functions)
- **L4 Fundamental Laws**: Complete (Schrodinger, Lindblad, Planck, Einstein AB)
- **L5 Algorithms**: Complete (RK4, matrix exp, Jacobi, Simpson, Gauss-Hermite)
- **L6 Canonical Systems**: Complete (JC model, SPDC, cavity QED, Fabry-Perot)
- **L7 Applications**: Complete (Bell/CHSH, QKD, polarization, homodyne)
- **L8 Advanced Topics**: Complete (optomechanics, nonlinear optics, advanced QKD)
- **L9 Research Frontiers**: Partial (quantum repeaters, boson sampling, GKP codes)

**Score: 17/18 | include/ + src/ = 3056 lines | 15 tests passing**

## Core Definitions

| Struct | Description | Knowledge Point |
|--------|-------------|-----------------|
| QOState | Fock basis pure state | L1: |psi> = sum c_n |n> |
| QODensityMatrix | Density operator | L1: rho = sum rho_{mn} |m><n| |
| QOOperator | Bosonic operator | L1: O = sum O_{mn} |m><n| |
| QOPhotonStatistics | Photon counting statistics | L2: Mandel Q, g^(2)(0) |
| QOQuadrature | Quadrature components | L2: X1, X2, squeezing |
| QOWignerGrid | Phase-space distribution | L3: Wigner function |
| QOJCSystem | Jaynes-Cummings system | L6: Vacuum Rabi splitting |
| QOEPRState | EPR entangled state | L7: Concurrence, CHSH |
| QOPolarization | Polarization state | L7: Stokes parameters |
| QOOptomechanics | Optomechanical system | L8: Sideband cooling |

## Core Theorems

1. **Bosonic Commutation**: [a, a^dag] = 1, [N, a] = -a, [N, a^dag] = a^dag
2. **Coherent State**: a|alpha> = alpha|alpha>, Poisson statistics, minimum uncertainty
3. **Squeezing**: Delta_X1 * Delta_X2 >= 1/4, equality for min. uncertainty states
4. **Glauber g^(2)**: g^(2)(0) < 1 => antibunching (non-classical)
5. **Lindblad Master Equation**: d(rho)/dt = -i/hbar[H,rho] + sum L_k rho L_k^dag - 1/2{L_k^dag L_k, rho}
6. **JC Ladder**: H_n eigenvalues = hbar*omega_c*(n+1) +/- hbar/2*sqrt(Delta^2 + 4g^2*(n+1))
7. **CHSH Inequality**: S <= 2 (classical), S_max = 2*sqrt(2) (quantum)
8. **Planck's Law**: B_nu = (2h*nu^3/c^2) / (exp(h*nu/kT) - 1)
9. **Purcell Factor**: F_P = (3/(4*pi^2)) * (lambda/n)^3 * (Q/V)
10. **Einstein A Coefficient**: A_21 = omega_a^3 * |mu|^2 / (3*pi*eps0*hbar*c^3)

## Core Algorithms

| Algorithm | Complexity | File |
|-----------|-----------|------|
| Coherent state construction | O(N) | quantum_state.c |
| Wigner function computation | O(N^3) per point | quantum_wigner.c |
| Operator algebra (mul, add, commutator) | O(N^3) | quantum_operator.c |
| Matrix exponential (Taylor) | O(K * N^3) | quantum_operator.c |
| Master equation (Euler) | O(steps * N^3) | quantum_dynamics.c |
| Jacobi eigenvalue (density matrix) | O(sweeps * N^2) | quantum_density.c |
| Simpson integration | O(N) | quantum_utils.c |
| JC population dynamics | O(N) | quantum_jc.c |

## Nine-School Curriculum Mapping

| School | Course | Coverage |
|--------|--------|----------|
| MIT | 8.07, 8.04/8.05 | Field quantization, JC model |
| Stanford | PHYSICS 450 | Squeezed states, Wigner functions |
| Berkeley | PHYS 221 | Cavity QED, Purcell effect |
| Caltech | Ph 125 | Bell inequalities, EPR |
| Princeton | PHY 525 | Density matrices, master equation |
| Cambridge | Part III QFT/QO | Nonlinear optics, SPDC |
| Oxford | CMT/QFT | Many-body cavity QED |
| ETH | 402-0841 | Quantum measurements |
| Tokyo | Quantum Optics | Photon statistics, QKD |

## Build & Run

```bash
# Build library
make

# Compilation check
make check

# Run tests
gcc -std=c11 -O2 -Iinclude tests/test_main.c src/*.c -lm -o test_runner
./test_runner

# Build and run examples
gcc -std=c11 -O2 -Iinclude examples/ex_coherent.c src/*.c -lm -o ex_coherent
./ex_coherent

# Show line counts
make lines
```

## File Structure

```
mini-quantum-optics/
├── Makefile                 # Build system
├── README.md                # This file (COMPLETE)
├── include/
│   └── quantum_optics.h     # All type definitions and API (271 lines)
├── src/
│   ├── quantum_state.c      # State construction (283 lines)
│   ├── quantum_operator.c   # Operator algebra (360 lines)
│   ├── quantum_density.c    # Density matrix ops (292 lines)
│   ├── quantum_statistics.c # Photon statistics (170 lines)
│   ├── quantum_wigner.c     # Wigner function (205 lines)
│   ├── quantum_dynamics.c   # Time evolution (199 lines)
│   ├── quantum_jc.c         # JC model + emission (203 lines)
│   ├── quantum_entanglement.c # Bell/CHSH (222 lines)
│   ├── quantum_polarization.c # Polarization optics (197 lines)
│   ├── quantum_measurement.c  # Detection (169 lines)
│   ├── quantum_optomechanics.c # Optomechanics (143 lines)
│   ├── quantum_qkd.c        # QKD protocols (164 lines)
│   └── quantum_utils.c      # Special functions (178 lines)
├── tests/
│   └── test_main.c          # 15 tests, all passing
├── examples/
│   ├── ex_coherent.c        # Coherent state statistics
│   ├── ex_jc_model.c        # Jaynes-Cummings model
│   └── ex_entanglement.c    # Bell states and CHSH
└── docs/
    ├── knowledge-graph.md   # L1-L9 knowledge graph
    ├── coverage-report.md   # Coverage assessment
    ├── gap-report.md        # Identified gaps
    ├── course-alignment.md  # Nine-school mapping
    └── course-tree.md       # Prerequisite dependencies
```
