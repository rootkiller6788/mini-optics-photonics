/**
 * @file example_polarization.c
 * @brief End-to-end example: Polarization state transformations.
 *
 * Demonstrates Jones calculus for cascaded polarizers and wave plates,
 * including the three-polarizer quantum-like demonstration.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "optical_instrument.h"
#include "polarization.h"

static void print_jones(const char *label, OIJonesVector j)
{
    printf("  %s: [%.4f%+.4fi, %.4f%+.4fi]^T  I=%.4f\n",
           label,
           creal(j.ex), cimag(j.ex),
           creal(j.ey), cimag(j.ey),
           oi_jones_intensity(j));
}

static void print_stokes(const char *label, OIStokesVector s)
{
    printf("  %s: [%.4f, %.4f, %.4f, %.4f]  DOP=%.4f\n",
           label, s.s0, s.s1, s.s2, s.s3,
           oi_degree_of_polarization(s));
}

int main(void)
{
    printf("=== Polarization Optics Demo ===\n");
    printf("Reference: Goldstein, Hecht Ch.8\n\n");

    /* 1. Linear polarization states */
    printf("1. Linear Polarization States:\n");
    OIJonesVector jh = oi_jones_linear(0.0);
    OIJonesVector jv = oi_jones_linear(M_PI_2);
    OIJonesVector j45 = oi_jones_linear(M_PI_4);
    print_jones("Horizontal (0 deg)", jh);
    print_jones("Vertical (90 deg)", jv);
    print_jones("Diagonal (45 deg)", j45);

    /* 2. Circular polarization */
    printf("\n2. Circular Polarization States:\n");
    OIJonesVector jrcp = oi_jones_rcp();
    OIJonesVector jlcp = oi_jones_lcp();
    print_jones("RCP", jrcp);
    print_jones("LCP", jlcp);
    printf("  RCP phase diff: %.4f rad (expect pi/2)\n",
           oi_jones_phase_difference(jrcp));

    /* 3. Malus law demonstration */
    printf("\n3. Malus Law I = I0*cos^2(theta):\n");
    printf("  Angle(deg)  I/I0 (Malus)  I/I0 (cos^2)\n");
    printf("  ----------  ------------   ------------\n");
    for (int deg = 0; deg <= 90; deg += 15) {
        double rad = deg * M_PI / 180.0;
        double I_malus = oi_malus_law(1.0, rad);
        double I_cos2 = cos(rad) * cos(rad);
        printf("  %10d  %.6f      %.6f\n", deg, I_malus, I_cos2);
    }

    /* 4. Three-polarizer demonstration */
    printf("\n4. Three-Polarizer Demonstration (Quantum Projection):\n");
    double I_2 = oi_malus_two_polarizers(1.0, 0.0, M_PI_2);
    printf("  Crossed (0+90 deg): I = %.6f (expect 0)\n", I_2);
    double I_3 = oi_malus_three_polarizers(1.0, 0.0, M_PI_4, M_PI_2);
    printf("  Three (0+45+90 deg): I = %.6f (expect 0.25)\n", I_3);
    printf("  Physics: Inserting a 45 deg polarizer 'revives' the light!\n");

    /* 5. Wave plate transformations */
    printf("\n5. Wave Plate Transformations:\n");
    OIJonesMatrix qwp_45 = oi_jones_qwp(M_PI_4);
    OIJonesVector jh_to_qwp = oi_jones_apply(qwp_45, jh);
    print_jones("H -> QWP@45 deg", jh_to_qwp);
    printf("  (Horizontal light through QWP at 45 deg -> RCP)\n");

    OIJonesMatrix hwp_225 = oi_jones_hwp(M_PI/8.0);
    OIJonesVector jh_rot = oi_jones_apply(hwp_225, jh);
    print_jones("H -> HWP@22.5 deg", jh_rot);
    printf("  (HWP at 22.5 deg rotates H-polarization by 45 deg)\n");

    /* 6. Mueller matrix: depolarizer effect */
    printf("\n6. Mueller Calculus: Depolarizer Effect:\n");
    OIStokesVector s_in = oi_stokes_linear(1.0, 0.0);
    print_stokes("Input (H)", s_in);

    OIMuellerMatrix dep = oi_mueller_depolarizer(0.5);
    OIStokesVector s_out = oi_mueller_apply(dep, s_in);
    print_stokes("After 50% depolarizer", s_out);

    /* 7. Poincare sphere coordinates */
    printf("\n7. Poincare Sphere Coordinates:\n");
    OIStokesVector s_rcp = oi_stokes_rcp(1.0);
    OIPoincarePoint pp = oi_poincare_from_stokes(s_rcp);
    printf("  RCP: lon=%.4f rad (0), lat=%.4f rad (pi/2), radius=%.4f\n",
           pp.longitude, pp.latitude, pp.radius);

    OIStokesVector s_45 = oi_stokes_linear(1.0, M_PI_4);
    pp = oi_poincare_from_stokes(s_45);
    printf("  45 deg linear: lon=%.4f rad (pi/2), lat=%.4f rad (0), radius=%.4f\n",
           pp.longitude, pp.latitude, pp.radius);

    printf("\n=== Polarization Demo Complete ===\n");
    return 0;
}
