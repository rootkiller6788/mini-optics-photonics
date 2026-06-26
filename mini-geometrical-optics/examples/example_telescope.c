#include <stdio.h>
#include "geometrical_optics.h"

int main(void) {
    double f_obj = 1000.0, f_eye = 25.0;
    double M = go_telescope_keplerian_magnification(f_obj, f_eye);
    double D_entrance = 200.0;
    double D_exit = go_telescope_exit_pupil(D_entrance, fabs(M));
    double L = go_telescope_length(f_obj, f_eye);
    double res = go_telescope_resolving_power(D_entrance);

    printf("=== Keplerian Telescope Design ===\n");
    printf("Objective focal length: %.1f mm\n", f_obj);
    printf("Eyepiece focal length:  %.1f mm\n", f_eye);
    printf("Magnification:          %.1fx\n", fabs(M));
    printf("Entrance pupil:         %.1f mm\n", D_entrance);
    printf("Exit pupil:             %.2f mm\n", D_exit);
    printf("Tube length:            %.1f mm\n", L);
    printf("Resolving power (Dawes): %.2f arcsec\n", res);

    /* Galilean design for comparison */
    double f_eye2 = -50.0;
    double M2 = go_telescope_galilean_magnification(f_obj, f_eye2);
    printf("\n=== Galilean (Opera Glass) ===\n");
    printf("Magnification:          %.1fx (erect)\n", M2);
    printf("Tube length:            %.1f mm\n", go_telescope_length(f_obj, f_eye2));

    return 0;
}
