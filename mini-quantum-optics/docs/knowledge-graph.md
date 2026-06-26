# mini-quantum-optics — Knowledge Graph

## L1: Definitions (Complete)
### Core Data Structures
- ComplexScalar: Complex amplitude for coherent state, squeezing parameter
- QOState: Pure state in Fock basis |psi> = sum c_n |n>
- QODensityMatrix: Density matrix rho = sum rho_{mn} |m><n|
- QOOperator: Operator in Fock basis O = sum O_{mn} |m><n|
- QOQuadrature: Quadrature components (X1, X2)
- QOPhotonStatistics: Photon number statistics (mean, variance, g2, Q)
- QOCavityMode: Cavity QED parameters (omega_c, kappa, g, n_th)
- QOAtom: Two-level atom (omega_a, gamma, gamma_phi)
- QOJCSystem: Jaynes-Cummings model parameters
- QOSqueezedState: Squeezed state (r, theta, mean_n)
- QOBeamSplitter: Beam splitter (t, r, T, R)
- QOCorrelation: Coherence correlation functions (g1, g2, tau)
- QOWignerGrid: Wigner function grid (q,p phase space)
- QOHomodyneResult: Balanced homodyne detection result
- QOPolarization: Polarization state (Stokes parameters)
- QOEPRState: EPR entangled state (Bell states, concurrence)
- QOMasterEqParams: Lindblad master equation parameters
- QOOptomechanics: Optomechanical system parameters

### Fundamental Operators
- Annihilation operator a: a|n> = sqrt(n) |n-1>
- Creation operator a^dag: a^dag|n> = sqrt(n+1) |n+1>
- Number operator N = a^dag a: N|n> = n|n>
- Quadrature X1 = (a+a^dag)/2: amplitude quadrature
- Quadrature X2 = (a-a^dag)/(2i): phase quadrature
- Displacement D(alpha) = exp(alpha*a^dag - alpha**a)
- Squeeze operator S(xi) = exp[(xi* a^2 - xi (a^dag)^2)/2]

### Fundamental States
- Vacuum |0>: ground state, a|0> = 0
- Fock |n>: photon number eigenstate, N|n> = n|n>
- Coherent |alpha>: a|alpha> = alpha|alpha>, Poisson statistics
- Squeezed vacuum S(xi)|0>: minimum uncertainty, quadrature squeezing
- Thermal state: Bose-Einstein distribution, super-Poissonian
- Cat state: |alpha> +/- |-alpha>, macroscopic superposition

## L2: Core Concepts (Complete)
- Field quantization: EM field -> harmonic oscillator modes
- Photon statistics: Poissonian, sub-Poissonian, super-Poissonian
- Photon antibunching: g^(2)(0) < 1 (non-classical)
- Quadrature squeezing: Delta X_i < 1/4
- Mandel Q parameter: Q = Var(n)/<n> - 1
- g^(2) correlation: second-order coherence
- Beam splitter: Hong-Ou-Mandel effect
- Non-classicality criteria: multiple tests
- Inner product, normalization, orthonormality

## L3: Mathematical Structures (Complete)
- Fock space (Hilbert space of harmonic oscillator)
- Bosonic operator algebra: [a, a^dag] = 1
- Wigner function (phase-space quasiprobability)
- Q function (Husimi distribution)
- P representation (Glauber-Sudarshan)
- Operator algebra: add, mul, commutator, adjoint, trace
- Matrix exponential for unitary evolution
- Associated Laguerre polynomials
- Hermite polynomials for oscillator wavefunctions

## L4: Fundamental Laws (Complete)
- Schrodinger equation for unitary evolution
- Lindblad master equation for open systems
- Liouville-von Neumann equation
- Planck's law (blackbody radiation)
- Einstein A and B coefficients
- Weisskopf-Wigner spontaneous emission
- Optical Bloch equations
- Stefan-Boltzmann law, Wien's displacement law

## L5: Computational Methods (Complete)
- Fock basis truncation (numerical cutoff)
- Matrix exponential (Taylor expansion)
- Euler integration of master equation
- RK4 trajectory integration
- Quantum trajectory (Monte Carlo wavefunction)
- Jacobi eigenvalue algorithm for density matrices
- Simpson integration
- Gauss-Hermite quadrature
- Continued fraction method for spectra

## L6: Canonical Systems (Complete)
- Jaynes-Cummings model: vacuum Rabi oscillations, collapse-revival
- Dressed states: JC ladder eigenvalues
- Parametric down-conversion (SPDC): two-mode squeezing
- Parametric amplifier: phase-sensitive gain
- Cavity QED: strong/weak coupling, Purcell effect
- Vacuum Rabi splitting
- Fabry-Perot etalon transmission
- Gaussian beam optics

## L7: Applications (Complete)
- Bell states and CHSH inequality violation
- Concurrence as entanglement measure
- Entanglement entropy, entanglement of formation
- Quantum discord
- Polarization quantum optics: Stokes, Poincare sphere
- Wave plates: HWP, QWP, polarizers
- Homodyne detection and tomography
- BB84 quantum key distribution
- E91 entanglement-based QKD

## L8: Advanced Topics (Complete)
- Optomechanics: sideband cooling, quantum cooperativity
- Bloch-Siegert shift, AC Stark shift
- Dynamical Lamb shift
- Decoherence and dissipation
- Nonlinear optics: SHG efficiency, Kerr effect
- B92, SARG04 QKD protocols
- Decoy state QKD
- Device-independent QKD
- Twin-field QKD
- Werner states, isotropic states
- Wigner-Yanase skew information
- Coherence length/time, diffraction limit
- Numerical aperture
- Voigt profile for spectral lines

## L9: Research Frontiers (Partial)
- Quantum repeater rate scaling with distance
- Boson sampling complexity
- GKP code threshold for fault tolerance
- Quantum internet concepts
