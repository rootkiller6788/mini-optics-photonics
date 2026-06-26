/**
 * ex1_young_double_slit.c - Young's double-slit interference (L6)
 * Demonstrates Young's 1801 experiment.
 * Reference: Young (1801), Hecht sec9.3
 */
#include "wave_optics.h"
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
    double d = 0.5e-3, lambda = 632.8e-9, L = 2.0;
    int m_max = 5;
    printf("Young Double-Slit Interference (1801)\n");
    printf("d=%.2f mm, lambda=%.1f nm, L=%.1f m\n", d*1e3, lambda*1e9, L);
    printf("Fringe spacing: %.3f mm\n\n", lambda*L/d*1e3);
    printf("Bright fringe positions:\n");
    for (int m = -m_max; m <= m_max; m++)
        printf("  m=%+d: y=%.3f mm\n", m, young_fringe_position(m, lambda, L, d)*1e3);
    printf("\nIntensity distribution:\n");
    for (int i = -10; i <= 10; i++) {
        double y = i * 0.2e-3, theta = atan2(y, L);
        double I_val = young_fringe_intensity(d, lambda, theta, 1.0);
        printf("  y=%.1f mm: I=%.4f ", y*1e3, I_val);
        for (int j = 0; j < (int)(I_val*40); j++) printf("#");
        printf("\n");
    }
    return 0;
}
