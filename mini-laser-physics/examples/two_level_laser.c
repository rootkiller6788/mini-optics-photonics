#include "laser_physics.h"
#include "rate_equations.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void)
{
    printf("=== Two-Level Laser Simulation ===\n\n");
    int nl = 3;
    AtomicLevel lv[3] = {
        {0.0, 1.0, 1.0e99, 0.0, "Ground"},
        {1.165e-19, 2.0, 2.3e-4, 1.0, "Upper laser"},
        {2.46e-19, 4.0, 1.0e-10, 1.0, "Pump band"}
    };
    AtomicTransition tr[1] = {
        {1, 0, 1.064e-6, 2.82e14, 4300.0, 0.0, 3.0e-23, 1.2e11, LORENTZIAN_LINESHAPE}
    };
    LaserGainMedium gm = {LASER_TYPE_SOLID_STATE, "Nd:YAG", 1.82, 1.4e26, nl, lv, 1, tr, PUMP_FOUR_LEVEL, 14.0, 7.3e-6};
    OpticalCavity cav = {0.3, 1e99, 1e99, 0.999, 0.90, 0.005, 1.0, 0.01, 5.0};
    GaussianBeam beam = {1.064e-6, 2.0e-4, 0.118, 1.0, 1.0};
    LaserConfig cfg = {gm, cav, beam, 808e-9, 0.7, 0.8};
    double sigma = tr[0].cross_section;
    double g_th = threshold_gain(0.999, 0.90, 0.3, 0.005);
    double Nth = threshold_population_inversion(g_th, sigma);
    printf("g_th=%.4f  Nth=%.2e  V=%.2e\n\n", g_th, Nth, LASER_PI*2e-4*2e-4*0.01);
    int nv = nl + 1;
    double *st = (double*)calloc(nv, sizeof(double));
    st[0] = gm.doping_concentration; st[nl] = 1.0;
    printf("Time(us)     N_upper       Photons       Status\n");
    double dt = 1e-9;
    for (int s = 0; s < 500000; s++) {
        rate_eq_rk4_step(st, nl, dt, &cfg);
        if (s % 50000 == 0) {
            int inv = population_inversion_check(st[1], st[0], 2.0, 1.0);
            printf("%8.0f  %12.2e  %12.2e  %s\n", s*dt*1e6, st[1], st[nl], inv ? "LASING" : "below");
        }
    }
    double I_sat = saturation_intensity(2.82e14, sigma, 2.3e-4);
    double A = LASER_PI*2e-4*2e-4;
    double dN = population_inversion_density(st[1], st[0], 2.0, 1.0);
    double P = rigrod_output_power(A, I_sat, small_signal_gain_coefficient(dN, sigma), 0.01, 0.999, 0.90, 0.005);
    printf("\nOutput power: %.3f W\n", P);
    free(st);
    printf("Done.\n");
    return 0;
}
