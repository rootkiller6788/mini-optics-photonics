/**
 * lens_system.c -- Canonical Optical Systems
 * L6: Telescope / Microscope / Camera / Human Eye
 * Ref: Hecht "Optics" S5.7 | Smith "Modern Optical Engineering" Ch.13-15
 *
 * Knowledge points:
 *   go_telescope_keplerian_magnification  -- Keplerian telescope
 *   go_telescope_galilean_magnification   -- Galilean telescope
 *   go_telescope_length                   -- Tube length
 *   go_telescope_exit_pupil               -- Exit pupil diameter
 *   go_microscope_total_magnification     -- Compound microscope
 *   go_microscope_objective_magnification -- Objective magnification
 *   go_microscope_resolution              -- Rayleigh resolution
 *   go_camera_object_distance             -- Camera focus distance
 *   go_camera_fov                         -- Field of view
 *   go_schematic_eye_image_height         -- Gullstrand eye model
 *   go_eye_near_point                     -- Near point
 *   go_eye_far_point                      -- Far point
 *   go_n_lens_equivalent_focal            -- N-lens combination
 *   go_optimal_lens_bending               -- Optimal shape factor
 */

#include <math.h>
#include "geometrical_optics.h"

/* Keplerian telescope: M = -f_obj/f_eye (inverted image) */
double go_telescope_keplerian_magnification(double f_objective,
                                            double f_eyepiece)
{
    if (fabs(f_eyepiece) < 1e-30) return HUGE_VAL;
    return -f_objective / f_eyepiece;
}

/* Galilean telescope: M = -f_obj/f_eye, f_eye<0 for erect image */
double go_telescope_galilean_magnification(double f_objective,
                                           double f_eyepiece)
{
    if (fabs(f_eyepiece) < 1e-30) return HUGE_VAL;
    return -f_objective / f_eyepiece;
}

/* Tube length: L = f_obj + f_eye */
double go_telescope_length(double f_objective, double f_eyepiece)
{
    return f_objective + f_eyepiece;
}

/* Exit pupil diameter: D_exit = D_entrance / |M| */
double go_telescope_exit_pupil(double D_entrance, double magnification)
{
    if (fabs(magnification) < 1e-30) return HUGE_VAL;
    return D_entrance / fabs(magnification);
}

/* Compound microscope total magnification */
double go_microscope_total_magnification(double f_objective,
    double f_eyepiece, double tube_length)
{
    double m_obj, m_eye;
    if (fabs(f_objective) < 1e-30 || fabs(f_eyepiece) < 1e-30)
        return HUGE_VAL;
    m_obj = -tube_length / f_objective;
    m_eye = 250.0 / f_eyepiece;
    return m_obj * m_eye;
}

/* Microscope objective magnification */
double go_microscope_objective_magnification(double f_objective,
                                             double tube_length)
{
    if (fabs(f_objective) < 1e-30) return HUGE_VAL;
    return -tube_length / f_objective;
}

/* Microscope resolution: d_min = 0.61*lambda/NA */
double go_microscope_resolution(double lambda, double NA)
{
    if (NA <= 0.0) return HUGE_VAL;
    return 0.61 * lambda / NA;
}

/* Camera object distance: s_o = s_i*f/(s_i-f) */
double go_camera_object_distance(double s_i, double f)
{
    if (fabs(f) < 1e-30) return HUGE_VAL;
    if (fabs(s_i - f) < 1e-12) return HUGE_VAL;
    return (s_i * f) / (s_i - f);
}

/* Camera FOV (diagonal): FOV = 2*atan(sensor_diag/(2*f)) */
double go_camera_fov(double sensor_diag, double f)
{
    if (fabs(f) < 1e-30 || sensor_diag <= 0.0) return 0.0;
    return 2.0 * atan(sensor_diag / (2.0 * f));
}

/* Gullstrand eye: h_image = f_eye*tan(omega)/n_vitreous */
double go_schematic_eye_image_height(double f_eye, double n_vitreous,
                                     double omega)
{
    if (n_vitreous <= 0.0) return 0.0;
    return f_eye * tan(omega) / n_vitreous;
}

/* Near point: near = 1/(P_acc - P_far) */
double go_eye_near_point(double accommodation_power_D,
                         double far_point_m)
{
    double P_far;
    if (accommodation_power_D <= 0.0) return HUGE_VAL;
    if (fabs(far_point_m) < 1e-15 || far_point_m < 0) {
        P_far = 0.0;
    } else {
        P_far = 1.0 / far_point_m;
    }
    if (accommodation_power_D <= P_far) return HUGE_VAL;
    return 1.0 / (accommodation_power_D - P_far);
}

/* Far point: far = -1/refractive_error_D */
double go_eye_far_point(double refractive_error_D)
{
    if (fabs(refractive_error_D) < 1e-15) return HUGE_VAL;
    return -1.0 / refractive_error_D;
}

/* N-lens equivalent focal length (recursive two-lens combination) */
double go_n_lens_equivalent_focal(const double focal_lengths[],
    const double separations[], int n_lenses)
{
    double f_eq;
    int i;
    if (!focal_lengths || n_lenses < 1) return HUGE_VAL;
    f_eq = focal_lengths[n_lenses - 1];
    for (i = n_lenses - 2; i >= 0; i--) {
        if (!separations) return HUGE_VAL;
        if (fabs(focal_lengths[i]) < 1e-30 || fabs(f_eq) < 1e-30)
            return HUGE_VAL;
        f_eq = 1.0 / (1.0/focal_lengths[i] + 1.0/f_eq
                      - separations[i]/(focal_lengths[i]*f_eq));
    }
    return f_eq;
}

/* Optimal lens bending factor to minimize spherical aberration */
double go_optimal_lens_bending(double n, double s_o, double s_i)
{
    double numerator, denominator;
    if (n <= 1.0) return 0.0;
    if (fabs(s_o) > 1e10) {
        return -2.0 * (n*n - 1.0) / (n + 2.0);
    }
    if (fabs(s_i) > 1e10) {
        return 2.0 * (n*n - 1.0) / (n + 2.0);
    }
    numerator   = -2.0 * (n*n - 1.0) * s_o * s_i;
    denominator = (n + 2.0) * (s_o + s_i);
    if (fabs(denominator) < 1e-30) return 0.0;
    return numerator / denominator;
}

/* ================================================================
 * Microscope Depth of Field
 *
 * DOF_micro = lambda * n_med / NA^2 + n_med / (M * NA) * e
 * where e = detector resolution (pixel size at object).
 * First term = diffraction limit, second term = detector limit.
 *
 * For high-NA microscopes, DOF is extremely small:
 *   NA=1.4, lambda=550nm => DOF ~ 280nm (diffraction-limited)
 *
 * Ref: Inoue & Spring "Video Microscopy" Ch.2
 * ================================================================ */
double go_microscope_depth_of_field(double lambda, double NA, double n_med)
{
    if (NA <= 0.0 || n_med <= 0.0) return -1.0;
    return lambda * n_med / (NA * NA);
}

/* ================================================================
 * Telescope Resolving Power (Dawes Limit)
 *
 * R = 116 / D  (arcseconds)
 * where D = aperture diameter in mm.
 *
 * Dawes limit is empirical for visual double-star resolution.
 * Compare with Rayleigh: R_Rayleigh = 138 / D (arcseconds).
 *
 * Example: D=200mm telescope => Dawes limit = 0.58 arcsec
 * ================================================================ */
double go_telescope_resolving_power(double D_mm)
{
    if (D_mm <= 0.0) return HUGE_VAL;
    return 116.0 / D_mm;  /* arcseconds */
}

/* ================================================================
 * Camera Exposure Time (Sunny 16 Rule Inverse)
 *
 * t = (f/#)^2 / (ISO * 2^EV)
 * where EV = Exposure Value at ISO 100.
 *
 * EV 0:   dim interior
 * EV 5:   home interior
 * EV 10:  overcast / shade
 * EV 15:  sunny (Sunny 16 rule: f/16, 1/ISO sec)
 *
 * Returns exposure time in seconds.
 * ================================================================ */
double go_camera_exposure_time(double EV100, double f_number, double ISO)
{
    if (ISO <= 0.0 || f_number <= 0.0) return -1.0;
    return (f_number * f_number) / (ISO * pow(2.0, EV100));
}

/* ================================================================
 * Eye Retinal Illuminance (Trolands)
 *
 * T = L * A_pupil
 * where L = luminance (cd/m^2), A_pupil = pupil area (mm^2).
 *
 * 1 Troland = retinal illuminance from 1 cd/m^2 through 1 mm^2 pupil.
 * Typical values:
 *   Photopic (daylight): > 100 Td
 *   Mesopic (twilight):   0.01 - 100 Td
 *   Scotopic (night):     < 0.01 Td
 *
 * Ref: Wyszecki & Stiles "Color Science" Ch.2
 * ================================================================ */
double go_eye_retinal_illuminance(double luminance, double pupil_diameter)
{
    double area;
    if (luminance < 0.0 || pupil_diameter <= 0.0) return -1.0;
    area = M_PI * pupil_diameter * pupil_diameter / 4.0;
    return luminance * area;  /* Trolands */
}

/* ================================================================
 * Snell Window Angle
 *
 * When viewing from underwater (n_water = 1.33) into air,
 * the entire above-water hemisphere is compressed into a cone
 * of half-angle:
 *
 *   th_window = arcsin(1/n_water)
 *
 * This is the critical angle for the water-air interface.
 * Beyond this angle, the underwater viewer sees total internal
 * reflection of the underwater scene.
 *
 * For water (n=1.33): th_window = 48.6 degrees
 * The Snell window diameter at the surface from depth d:
 *   D_window = 2 * d * tan(th_window)
 *
 * This effect is visible in underwater photography and is
 * named after Willebrord Snellius.
 * ================================================================ */
double go_snell_window_angle(double n_water)
{
    if (n_water <= 1.0) return 0.0;
    return asin(1.0 / n_water);
}

/* ================================================================
 * Entrance Pupil Position
 *
 * For a thin lens, the entrance pupil coincides with the lens.
 * For a thick lens or multi-element system, the entrance pupil
 * is the image of the aperture stop as seen from object space.
 *
 * This function computes the entrance pupil position relative
 * to the first surface, given the stop position and the optics
 * before it.
 *
 * Parameters:
 *   stop_position = distance from first surface to aperture stop
 *   f_front = effective focal length of optics before the stop
 *
 * Returns: entrance pupil position (distance from first surface).
 * ================================================================ */
double go_entrance_pupil_position(double stop_position, double f_front)
{
    if (fabs(f_front) < 1e-30) return stop_position;
    /* Thin lens imaging of stop by front group */
    return (stop_position * f_front) / (stop_position - f_front);
}

/* ================================================================
 * Exit Pupil Position
 *
 * The exit pupil is the image of the aperture stop as seen from
 * image space. It determines the ray bundle geometry at the
 * image plane and affects:
 *   - Vignetting
 *   - Telecentricity (exit pupil at infinity)
 *   - Sensor matching (exit pupil too close => color shading)
 *
 * Returns: exit pupil position (distance from last surface to exit pupil).
 * ================================================================ */
double go_exit_pupil_position(double stop_position_from_last,
                              double f_rear)
{
    if (fabs(f_rear) < 1e-30) return stop_position_from_last;
    return (stop_position_from_last * f_rear)
           / (stop_position_from_last - f_rear);
}

/* ================================================================
 * Telecentricity Angle
 *
 * In a telecentric system, the chief ray is parallel to the
 * optical axis in object space (object-side telecentric) or
 * image space (image-side telecentric).
 *
 * The telecentricity angle is the deviation from perfect
 * telecentricity (0 = perfect).
 *
 * This function computes the chief ray angle at the object
 * for a given system (simplified model).
 *
 * Returns: chief ray angle in object space (rad).
 * ================================================================ */
double go_telecentricity_angle(double exit_pupil_distance,
                               double image_height)
{
    if (fabs(exit_pupil_distance) < 1e-15) return M_PI_2;
    return atan(image_height / fabs(exit_pupil_distance));
}
