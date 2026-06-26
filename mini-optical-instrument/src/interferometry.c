/**
 * @file interferometry.c
 * @brief Interferometer analysis: Fabry-Perot, Michelson, Mach-Zehnder, Sagnac.
 * Covers L1, L4, L6. Reference: Born & Wolf, Hecht Ch.9.
 */

#include "interferometry.h"
#include <stdlib.h>
#include <float.h>

#include "interferometry.h"
#include <stdlib.h>
#include <float.h>

double oi_fp_coefficient_of_finesse(double reflectance)
{
    if (reflectance <= 0.0 || reflectance >= 1.0) return -1.0;
    return 4.0 * reflectance / ((1.0 - reflectance) * (1.0 - reflectance));
}

double oi_fp_phase_difference(const OIFabryPerot *fp, double wavelength, double angle)
{
    if (!fp || wavelength <= 0.0) return -1.0;
    return (4.0 * M_PI * fp->refractive_index * fp->mirror_separation / wavelength)
           * cos(angle);
}

double oi_fp_transmission(const OIFabryPerot *fp, double wavelength, double angle)
{
    if (!fp || wavelength <= 0.0) return -1.0;
    double F = oi_fp_coefficient_of_finesse(fp->mirror_reflectance);
    double delta = oi_fp_phase_difference(fp, wavelength, angle);
    double sin_half_delta = sin(0.5 * delta);
    return 1.0 / (1.0 + F * sin_half_delta * sin_half_delta);
}

double oi_fp_reflectance(const OIFabryPerot *fp, double wavelength, double angle)
{
    if (!fp || wavelength <= 0.0) return -1.0;
    double T = oi_fp_transmission(fp, wavelength, angle);
    return 1.0 - T - fp->mirror_absorption;
}

double oi_fp_fsr_hz(const OIFabryPerot *fp)
{
    if (!fp || fp->mirror_separation <= 0.0 || fp->refractive_index <= 0.0)
        return -1.0;
    return 2.99792458e8 / (2.0 * fp->refractive_index * fp->mirror_separation);
}

double oi_fp_fsr_wavelength(const OIFabryPerot *fp, double wavelength)
{
    if (!fp || wavelength <= 0.0 || fp->refractive_index <= 0.0
        || fp->mirror_separation <= 0.0)
        return -1.0;
    return wavelength * wavelength / (2.0 * fp->refractive_index * fp->mirror_separation);
}

double oi_fp_reflection_finesse(double reflectance)
{
    if (reflectance <= 0.0 || reflectance >= 1.0) return -1.0;
    return M_PI * sqrt(reflectance) / (1.0 - reflectance);
}

double oi_fp_total_finesse(const double *components, int n)
{
    if (!components || n <= 0) return -1.0;
    double inv_F_sq = 0.0;
    int i;
    for (i = 0; i < n; i++) {
        if (components[i] <= 0.0) return -1.0;
        inv_F_sq += 1.0 / (components[i] * components[i]);
    }
    return 1.0 / sqrt(inv_F_sq);
}

double oi_fp_resolving_power(const OIFabryPerot *fp, double wavelength)
{
    if (!fp || wavelength <= 0.0) return -1.0;
    double m = 2.0 * fp->refractive_index * fp->mirror_separation / wavelength;
    double F = oi_fp_reflection_finesse(fp->mirror_reflectance);
    return m * F;
}

double oi_fp_linewidth(const OIFabryPerot *fp, double wavelength)
{
    if (!fp) return -1.0;
    double fsr = oi_fp_fsr_wavelength(fp, wavelength);
    double F = oi_fp_reflection_finesse(fp->mirror_reflectance);
    if (F <= 0.0) return -1.0;
    return fsr / F;
}

int oi_fp_peak_wavelengths(const OIFabryPerot *fp, int m_start, int m_end,
                            double *peaks, int max_peaks)
{
    if (!fp || !peaks || m_start > m_end || max_peaks <= 0) return -1;
    int count = 0;
    int m;
    for (m = m_start; m <= m_end && count < max_peaks; m++) {
        if (m <= 0) continue;
        peaks[count] = 2.0 * fp->refractive_index * fp->mirror_separation / (double)m;
        count++;
    }
    return count;
}

double oi_michelson_opd(const OIMichelson *mi)
{
    if (!mi) return -1.0;
    return 2.0 * (mi->arm2_length - mi->arm1_length);
}

double oi_michelson_intensity(const OIMichelson *mi, double i0, double visibility)
{
    if (!mi || i0 < 0.0) return -1.0;
    double opd = oi_michelson_opd(mi);
    double phase = (2.0 * M_PI * opd) / mi->wavelength;
    return i0 * (1.0 + visibility * cos(phase));
}

double oi_michelson_fringe_spacing(double wavelength)
{
    if (wavelength <= 0.0) return -1.0;
    return wavelength / 2.0;
}

double oi_michelson_fringe_count(double displacement, double wavelength)
{
    if (wavelength <= 0.0) return -1.0;
    return 2.0 * fabs(displacement) / wavelength;
}

double oi_michelson_spectral_resolution(double max_opd)
{
    if (max_opd <= 0.0) return -1.0;
    return 1.0 / (2.0 * max_opd) * 0.01;
}
void oi_mz_outputs(const OIMachZehnder *mz, double i0, double *out1, double *out2)
{
    if (!mz || !out1 || !out2 || i0 < 0.0) {
        if (out1) *out1 = -1.0;
        if (out2) *out2 = -1.0;
        return;
    }
    double delta = oi_mz_phase_difference(mz);
    *out1 = (i0 / 2.0) * (1.0 + cos(delta));
    *out2 = (i0 / 2.0) * (1.0 - cos(delta));
}

double oi_mz_phase_difference(const OIMachZehnder *mz)
{
    if (!mz || mz->arm1_length < 0.0 || mz->arm2_length < 0.0) return -1.0;
    return mz->phase_shift;
}

double oi_mz_visibility(void)
{
    return 1.0;
}

double oi_sagnac_phase_shift(const OISagnac *sg)
{
    if (!sg || sg->wavelength <= 0.0) return -1.0;
    return (8.0 * M_PI * sg->loop_area * sg->rotation_rate)
           / (sg->wavelength * 2.99792458e8);
}

double oi_sagnac_scale_factor(const OISagnac *sg)
{
    if (!sg || sg->wavelength <= 0.0) return -1.0;
    return (8.0 * M_PI * sg->loop_area) / (sg->wavelength * 2.99792458e8);
}

double oi_sagnac_min_rotation(const OISagnac *sg, double optical_power,
                               double bandwidth, double quantum_efficiency)
{
    if (!sg || optical_power <= 0.0 || bandwidth <= 0.0) return -1.0;
    double shot_noise = sqrt(6.62607015e-34 * 2.99792458e8 * bandwidth
                              / (sg->wavelength * optical_power * quantum_efficiency));
    double sf = oi_sagnac_scale_factor(sg);
    if (sf <= 0.0) return -1.0;
    return shot_noise / sf;
}

double oi_interferogram(double i0, double visibility, double wavenumber,
                         double opd, double phase)
{
    if (i0 < 0.0 || visibility < 0.0 || visibility > 1.0) return -1.0;
    return i0 * (1.0 + visibility * cos(2.0 * M_PI * wavenumber * opd + phase));
}

double oi_fringe_contrast_extended(double angular_radius, double opd,
                                    double wavelength)
{
    if (wavelength <= 0.0 || angular_radius < 0.0) return -1.0;
    double x = M_PI * angular_radius * angular_radius * opd / (2.0 * wavelength);
    if (fabs(x) < 1e-10) return 1.0;
    return fabs(sin(x) / x);
}

double oi_coherence_length(double wavelength, double bandwidth)
{
    if (wavelength <= 0.0 || bandwidth <= 0.0) return -1.0;
    return wavelength * wavelength / bandwidth;
}

double oi_coherence_area(double wavelength, double distance, double source_radius)
{
    if (wavelength <= 0.0 || distance <= 0.0 || source_radius <= 0.0) return -1.0;
    return (wavelength * wavelength * distance * distance)
           / (M_PI * source_radius * source_radius);
}
