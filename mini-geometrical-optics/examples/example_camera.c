#include <stdio.h>
#include "geometrical_optics.h"

int main(void) {
    /* 35mm full-frame camera with 50mm f/1.8 lens */
    double f = 50.0;
    double f_num = 1.8;
    double sensor_diag = 43.3;  /* 35mm full-frame diagonal */
    double CoC = 0.029;         /* circle of confusion (mm) */

    double D = go_entrance_pupil_diameter(f, f_num);
    double FOV = go_camera_fov(sensor_diag, f);
    double H = go_hyperfocal_distance(f, f_num, CoC);

    printf("=== Camera Lens Analysis ===\n");
    printf("Focal length:      %.1f mm\n", f);
    printf("f-number:          f/%.1f\n", f_num);
    printf("Entrance pupil:    %.1f mm\n", D);
    printf("Diagonal FOV:      %.1f deg\n", go_rad2deg(FOV));
    printf("Hyperfocal dist:   %.1f m\n", H / 1000.0);

    /* Diffraction limit */
    double lambda = 0.00055;  /* 550nm in mm */
    double airy = go_airy_disk_radius(lambda, f_num);
    double nyquist = go_nyquist_pixel_size(lambda, f_num);
    printf("Airy disk radius:  %.3f mm (%.1f um)\n", airy, airy*1000);
    printf("Nyquist pixel:     %.3f mm (%.1f um)\n", nyquist, nyquist*1000);

    /* Depth of field at 5m focus */
    double s = 5000.0;  /* 5 meters */
    double D_n = go_depth_of_field_near(s, f, f_num, CoC);
    double D_f = go_depth_of_field_far(s, f, f_num, CoC);
    printf("\nDepth of Field at 5m:\n");
    printf("  Near limit:      %.2f m\n", D_n / 1000.0);
    printf("  Far limit:       %.2f m\n", D_f / 1000.0);

    /* Exposure for sunny day */
    double t = go_camera_exposure_time(15.0, f_num, 100.0);
    printf("\nSunny-16 exposure (EV15, ISO100, f/1.8):\n");
    printf("  Exposure time:   1/%.0f sec\n", 1.0/t);

    return 0;
}
