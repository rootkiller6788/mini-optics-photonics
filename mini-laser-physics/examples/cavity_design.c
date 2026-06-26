#include "laser_physics.h"
#include "optical_cavity.h"
#include "gaussian_beam.h"
#include "beam_propagation.h"
#include <stdio.h>
#include <math.h>
int main(void)
{
    printf("=== Laser Cavity Design Analysis ===\n\n");
    double lam=1.064e-6, L=0.5, g1, g2;
    printf("%-20s %8s %8s %8s %s\n","Config","g1","g2","g1*g2","Stability");
    cavity_g_parameters(L,1e99,1e99,&g1,&g2);
    printf("%-20s %+8.3f %+8.3f %+8.3f MARGIN\n","Plane-Parallel",g1,g2,g1*g2);
    cavity_g_parameters(L,L,L,&g1,&g2);
    printf("%-20s %+8.3f %+8.3f %+8.3f MARGIN\n","Confocal (R=L)",g1,g2,g1*g2);
    cavity_g_parameters(L,1e99,L,&g1,&g2);
    printf("%-20s %+8.3f %+8.3f %+8.3f STABLE\n","Hemispherical",g1,g2,g1*g2);
    cavity_g_parameters(L,L/2,L/2,&g1,&g2);
    printf("%-20s %+8.3f %+8.3f %+8.3f MARGIN\n","Concentric",g1,g2,g1*g2);
    cavity_g_parameters(L,3.0,3.0,&g1,&g2);
    printf("%-20s %+8.3f %+8.3f %+8.3f STABLE\n","Near-Planar",g1,g2,g1*g2);
    printf("\n--- Cavity Parameters ---\n");
    double FSR=cavity_free_spectral_range(L,1.0);
    double F=cavity_finesse_asymmetric(0.999,0.98);
    double tc=cavity_photon_lifetime(L,1.0,0.03);
    printf("FSR=%.1fMHz F=%.0f tau_c=%.1fns\n",FSR*1e-6,F,tc*1e9);
    printf("Linewidth=%.2fkHz Q=%.2e\n",cavity_linewidth(tc)*1e-3,cavity_q_factor(5e14,tc));
    printf("\n--- Gaussian Mode (confocal) ---\n");
    cavity_g_parameters(L,L,L,&g1,&g2);
    double w0=cavity_waist_size(lam,L,g1,g2);
    printf("w0=%.1fum zR=%.2fm\n",w0*1e6,rayleigh_range(w0,lam,1.0,1.0));
    printf("\n--- Fabry-Perot ---\n");
    double Fv[]={10,50,100,300,1000};
    for(int i=0;i<5;i++)
        printf("F=%.0f: T(0)=%.6f T(0.1)=%.2e\n",Fv[i],fabry_perot_transmission(Fv[i],0),fabry_perot_transmission(Fv[i],0.1));
    printf("\n--- Ring-Down ---\n");
    printf("I(tc)/I0=%.4f I(3tc)/I0=%.4f\n",cavity_ring_down_intensity(1.0,tc,tc),cavity_ring_down_intensity(1.0,3*tc,tc));
    printf("\nDone.\n");
    return 0;
}
