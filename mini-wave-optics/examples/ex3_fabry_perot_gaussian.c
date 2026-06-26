/**
 * ex3_fabry_perot_gaussian.c - Fabry-Perot and Gaussian beam (L6, L7)
 * Multiple-beam interference, Gaussian beam propagation, polarization.
 * Reference: Hecht sec9.6, Siegman Ch.16-17
 */
#include "wave_optics.h"
#include <stdio.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
    printf("Fabry-Perot Etalon & Gaussian Beam\n");
    double R=0.90, d_etalon=1e-3, n=1.0, lambda0=632.8e-9;
    double T,Fc,finesse;
    fabry_perot_response(R,d_etalon,n,lambda0,0.0,&T,&Fc,&finesse);
    printf("Finesse F*=%.1f, FSR=%.2f GHz\n", finesse,
           fabry_perot_free_spectral_range(d_etalon,n,0.0)/1e9);
    printf("\nTransmission scan:\n");
    for (int i=-5; i<=5; i++) {
        double dlam=i*1e-12, Ti,Fi,fi;
        fabry_perot_response(R,d_etalon,n,lambda0+dlam,0.0,&Ti,&Fi,&fi);
        printf("  %+5.1f pm: T=%.4f\n", dlam*1e12, Ti);
    }
    printf("\nGaussian Beam:\n");
    WO_GaussianBeam beam;
    gaussian_beam_init(&beam,0.5e-3,632.8e-9,1.0);
    printf("  z_R=%.2f m, divergence=%.3f mrad\n", beam.z_R, beam.divergence*1e3);
    double zs[]={0.0,1.0,2.0,5.0};
    printf("  z[m]  w[mm]  R[m]  I_axial\n");
    for (int i=0; i<4; i++) {
        gaussian_beam_set_position(&beam,zs[i]);
        printf("  %3.1f   %5.3f  %6.2f  %.3f\n",
               beam.z_position, beam.w_z*1e3, beam.R_z,
               gaussian_beam_intensity_axial(&beam,zs[i]));
    }
    printf("\nPolarization:\n");
    WO_JonesVector J = jones_vector_create(1.0+0.0*I, 1.0+0.0*I);
    J = jones_normalize(&J);
    WO_StokesVector S = jones_to_stokes(&J);
    printf("  45deg linear: S=[%.2f,%.2f,%.2f,%.2f]\n", S.I_total, S.Q, S.U, S.V);
    printf("  DOP=%.2f, psi=%.1f deg\n",
           stokes_degree_of_polarization(&S),
           stokes_angle_of_polarization(&S)*180.0/M_PI);
    return 0;
}
