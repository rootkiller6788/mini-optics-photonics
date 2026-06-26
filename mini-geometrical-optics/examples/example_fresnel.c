#include <stdio.h>
#include "geometrical_optics.h"

int main(void) {
    double n1 = 1.0, n2 = 1.5;

    printf("=== Fresnel Equations: Air (n=1.0) to Glass (n=1.5) ===\n\n");
    printf("Angle(deg) |   R_s    |   R_p    | R_unpol  |  T_s    |  T_p\n");
    printf("-----------+----------+----------+----------+---------+---------\n");

    for (int deg = 0; deg <= 90; deg += 10) {
        double th = go_deg2rad((double)deg);
        double Rs = go_power_reflectance(n1, n2, th, POLARIZATION_S);
        double Rp = go_power_reflectance(n1, n2, th, POLARIZATION_P);
        double Ru = go_unpolarized_reflectance(n1, n2, th);
        double Ts = go_power_transmittance(n1, n2, th, POLARIZATION_S);
        double Tp = go_power_transmittance(n1, n2, th, POLARIZATION_P);

        if (deg == 90) {
            printf("    90     |  1.0000  |  1.0000  |  1.0000  | 0.0000  | 0.0000\n");
        } else {
            printf("    %2d     | %8.4f | %8.4f | %8.4f | %7.4f | %7.4f\n",
                   deg, Rs, Rp, Ru, Ts, Tp);
        }
    }

    double thB = go_brewster_angle(n1, n2);
    printf("\nBrewster angle: %.2f deg\n", go_rad2deg(thB));
    printf("At Brewster angle: R_p = %.10f (should be 0)\n",
           go_fresnel_r_p(n1, n2, thB));

    double thC = go_critical_angle(n2, n1);
    printf("Critical angle (glass->air): %.2f deg\n", go_rad2deg(thC));

    return 0;
}
