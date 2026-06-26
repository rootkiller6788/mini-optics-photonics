/**
 * laser_physics.h - Core Laser Physics Definitions & Types
 * ==========================================================
 * References:
 *   - Siegman, "Lasers" (1986) - definitive laser physics text
 *   - Svelto, "Principles of Lasers" (5th ed, 2010)
 *   - Yariv, "Quantum Electronics" (3rd ed, 1989)
 *   - MIT 8.07 Electromagnetism II
 *   - Stanford PHYSICS 430 (Quantum Electronics)
 *
 * Knowledge Coverage:
 *   L1: Core laser physics data types and definitions
 *   L2: Einstein coefficients, population inversion, laser gain
 *   L3: Complex beam parameter, ABCD matrices, Gaussian modes
 *   L4: Rate equations, threshold condition (Schawlow-Townes)
 *
 * Physical constants: CODATA 2018 recommended values.
 */

#ifndef LASER_PHYSICS_H
#define LASER_PHYSICS_H

#include <stddef.h>
#include <stdint.h>
#include <math.h>

/* Physical Constants (CODATA 2018, SI) */
#define LASER_PI          3.14159265358979323846
#define LASER_C           299792458.0
#define LASER_H           6.62607015e-34
#define LASER_HBAR        1.054571817e-34
#define LASER_K_B         1.380649e-23
#define LASER_E           1.602176634e-19
#define LASER_M_E         9.1093837015e-31
#define LASER_EPS0        8.8541878128e-12
#define LASER_MU0         1.25663706212e-6

/* ================================================================
 * L1: Core Laser Physics Data Types
 * ================================================================ */

/** LaserType - Classification of laser gain media
 *  Ref: Siegman Ch. 6-7, Svelto Ch. 9-10 */
typedef enum {
    LASER_TYPE_GAS,
    LASER_TYPE_SOLID_STATE,
    LASER_TYPE_SEMICONDUCTOR,
    LASER_TYPE_DYE,
    LASER_TYPE_FIBER,
    LASER_TYPE_FREE_ELECTRON,
    LASER_TYPE_CHEMICAL,
    LASER_TYPE_EXCIMER
} LaserType;

/** TransitionLineShape - Homogeneous vs inhomogeneous broadening
 *  Ref: Siegman Ch. 3, Svelto Ch. 2 */
typedef enum {
    LORENTZIAN_LINESHAPE,
    GAUSSIAN_LINESHAPE,
    VOIGT_LINESHAPE
} TransitionLineShape;

/** CavityStability - Resonator stability classification
 *  Ref: Siegman Ch. 19, Svelto Ch. 5
 *  Stable: 0 < g1*g2 < 1 */
typedef enum {
    CAVITY_STABLE,
    CAVITY_MARGINAL,
    CAVITY_UNSTABLE
} CavityStability;

/** LaserPumpScheme - Energy level pumping architecture
 *  Ref: Siegman Ch. 6, Svelto Ch. 7 */
typedef enum {
    PUMP_TWO_LEVEL,
    PUMP_THREE_LEVEL,
    PUMP_FOUR_LEVEL,
    PUMP_QUASI_THREE_LEVEL,
    PUMP_SEMICONDUCTOR_DIRECT,
    PUMP_OPTICAL_PARAMETRIC
} LaserPumpScheme;

/** LaserModeType - Transverse electromagnetic mode classification */
typedef enum {
    MODE_TEM00,       /* Fundamental Gaussian */
    MODE_TEM01,       /* First order Hermite-Gauss */
    MODE_TEM10,
    MODE_TEM11,
    MODE_HERMITE_GAUSS,
    MODE_LAGUERRE_GAUSS,
    MODE_BESSEL_GAUSS
} LaserModeType;

/** AtomicLevel - Energy level for rate equation calculations
 *  Ref: Einstein 1917, Siegman Ch. 2 */
typedef struct {
    double energy;           /* Energy above ground state (J) */
    double degeneracy;       /* Statistical weight g = 2J+1 */
    double lifetime;         /* Spontaneous emission lifetime (s) */
    double branching_ratio;  /* Branching ratio to lower levels [0,1] */
    const char *label;       /* Spectroscopic notation */
} AtomicLevel;

/** AtomicTransition - Radiative transition parameters
 *  Ref: Einstein A/B coefficient formalism (1917) */
typedef struct {
    int upper_idx;
    int lower_idx;
    double wavelength;       /* Vacuum wavelength (m) */
    double frequency;        /* Transition frequency (Hz) */
    double einstein_A;       /* Spontaneous emission rate (s^-1) */
    double einstein_B;       /* Stimulated coefficient (m^3/J*s^2) */
    double cross_section;    /* Stimulated emission cross-section (m^2) */
    double linewidth;        /* FWHM linewidth (Hz) */
    TransitionLineShape shape;
} AtomicTransition;

/** LaserGainMedium - Full gain medium characterization
 *  Ref: Siegman Ch. 7, Svelto Ch. 3 */
typedef struct {
    LaserType type;
    const char *name;
    double refractive_index;
    double doping_concentration;  /* Active ion density (m^-3) */
    int num_levels;
    AtomicLevel *levels;
    int num_transitions;
    AtomicTransition *transitions;
    LaserPumpScheme pump_scheme;
    double thermal_conductivity;  /* W/(m*K) */
    double dn_dT;                /* Thermo-optic coefficient (K^-1) */
} LaserGainMedium;

/** GaussianBeam - Complex-argument Gaussian beam
 *  Ref: Siegman Ch. 16-17, Kogelnik & Li (1966)
 *  Key parameters:
 *    w(z)   = w0 * sqrt(1 + (z/zR)^2)
 *    R(z)   = z + zR^2/z
 *    q(z)   = z + i*zR  (complex beam parameter)
 *    1/q(z) = 1/R(z) - i*lambda/(pi*n*w^2)
 *    Psi(z) = atan(z/zR)  (Gouy phase) */
typedef struct {
    double wavelength;        /* Vacuum wavelength (m) */
    double w0;                /* Beam waist radius (1/e^2 intensity) (m) */
    double zR;                /* Rayleigh range (m) */
    double M2;                /* Beam quality factor (>=1) */
    double refractive_index;
} GaussianBeam;

/** ABCDMatrix - Ray transfer matrix (2x2, paraxial)
 *  Ref: Siegman Ch. 15, Kogelnik & Li (1966)
 *  [x2]   [A B] [x1]
 *  [t2] = [C D] [t1]
 *  where x = ray height, t = ray angle */
typedef struct {
    double A, B;
    double C, D;
} ABCDMatrix;

/** OpticalCavity - Fabry-Perot / standing-wave resonator
 *  Ref: Siegman Ch. 11, 19; Svelto Ch. 5 */
typedef struct {
    double length;
    double mirror1_radius;      /* ROC (>0 concave, <0 convex) */
    double mirror2_radius;
    double mirror1_reflectivity; /* R1 */
    double mirror2_reflectivity; /* R2 */
    double internal_loss;        /* Distributed loss per pass */
    double refractive_index;
    double gain_medium_length;
    double pump_power;
} OpticalCavity;

/** LaserState - Complete dynamical state
 *  Ref: Siegman Ch. 25, Svelto Ch. 8 */
typedef struct {
    double time;
    int num_levels;
    double *populations;       /* Level populations (m^-3) */
    double photon_density;     /* Cavity photon density (m^-3) */
    double output_power;       /* Output power (W) */
    double gain;               /* Round-trip gain coefficient */
    double loss;               /* Round-trip loss coefficient */
} LaserState;

/** LaserConfig - Full laser system configuration */
typedef struct {
    LaserGainMedium gain_medium;
    OpticalCavity cavity;
    GaussianBeam fundamental_mode;
    double pump_wavelength;
    double quantum_efficiency;
    double pump_coupling;
} LaserConfig;

/** MaxwellBlochState - Semi-classical laser field state
 *  Ref: Siegman Ch. 24, Haken (1985) "Laser Theory" */
typedef struct {
    double electric_field;         /* Slowly-varying envelope (V/m) */
    double polarization;           /* Medium polarization (C/m^2) */
    double population_difference;  /* N2 - N1 (m^-3) */
    double phase;                  /* Phase (rad) */
} MaxwellBlochState;

/** Field2D - 2D complex field for beam propagation */
typedef struct {
    int nx, ny;
    double dx, dy;
    double *data;             /* Real part followed by imag part */
} Field2D;

#endif /* LASER_PHYSICS_H */
