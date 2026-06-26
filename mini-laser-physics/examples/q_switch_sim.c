#include "laser_physics.h"
#include "laser_dynamics.h"
#include "optical_cavity.h"
#include "rate_equations.h"
#include <stdio.h>
#include <math.h>
int main(void)
{
    printf("=== Q-Switched Laser Analysis ===\n\n");
    double lam=1.064e-6, nu=LASER_C/lam;
    double sigma=3.0e-23, tau_u=2.3e-4;
    double L=0.3, R1=0.999, R2=0.70, Lint=0.01;
    double Lrt=1.0-R1*R2+Lint;
    double tau_c=2.0*L/(LASER_C*Lrt);
    double w0=3.0e-4, V=LASER_PI*w0*w0*0.05;
    double g_th=threshold_gain(R1,R2,L,Lint/L);
    double Nth=threshold_population_inversion(g_th,sigma);
    printf("tau_c=%.2fns Nth=%.2e\n\n",tau_c*1e9,Nth);
    printf("Ni/Nth   E(uJ)   tau_p(ns)  P_peak(kW)  eta\n");
    double ratios[]={1.5,2.0,2.5,3.0,4.0,5.0,7.0,10.0};
    for(int i=0;i<8;i++){
        double Ni=ratios[i]*Nth;
        double Nf=q_switch_final_inversion(Ni,Nth);
        double E=q_switch_energy(nu,V,Ni,Nf,1.0-R2,Lint)*1e6;
        double tp=q_switch_pulse_width(tau_c,Ni,Nf,Nth)*1e9;
        double Pp=q_switch_peak_power(nu,V,Ni,Nth,tau_c)*1e-3;
        double et=q_switch_extraction_efficiency(Ni,Nf)*100;
        printf("%5.1f  %6.1f  %8.1f  %9.1f  %5.1f%%\n",ratios[i],E,tp,Pp,et);
    }
    printf("\n--- Build-up ---\n");
    for(int i=0;i<8;i++)
        printf("Ni/Nth=%.1f: t_build=%.1fns\n",ratios[i],q_switch_build_up_time(tau_c,ratios[i]*Nth,Nth)*1e9);
    printf("\n--- Mode-Lock ---\n");
    double f_rep=mode_lock_rep_rate(L,1.0);
    double tau_ml=mode_lock_pulse_width_passive(1.2e11,0.441);
    printf("ML rep=%.1fMHz tau_ml=%.1fps\n",f_rep*1e-6,tau_ml*1e12);
    printf("\n--- Linewidth ---\n");
    double dnu_c=cavity_linewidth(tau_c);
    double dnu_st=schawlow_townes_linewidth(nu,dnu_c,1.0,1.0);
    printf("dnu_c=%.2fMHz dnu_ST=%.2eHz Henry3=%.2eHz\n",dnu_c*1e-6,dnu_st,laser_linewidth_henry(dnu_st,3.0));
    printf("\nDone.\n");
    return 0;
}
