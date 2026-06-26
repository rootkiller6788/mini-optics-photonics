# core.jl -- NonlinearOptics
# MIT 8.07 / Boyd

const K_B=1.380649e-23
const HBAR=1.054571817e-34
const C_L=299792458.0
const M_E=9.1093837e-31
const E_C=1.602176634e-19
const G=6.67430e-11
const R=8.314462618
const EPS0=8.8541878128e-12
const MU0=1.25663706212e-6
const N_A=6.02214076e23
const H=6.62607015e-34
const SIGMA_SB=5.670374419e-8

function shg_intensity(deff,L,lam,n1,n2,I1);dk=4*pi*(n2-n1)/lam;8*pi^2*L^2*deff^2/(n1*n2*lam^2*EPS0*C_L)*I1^2*sinc(dk*L/(2pi))^2;end
phase_match_check(k1,k2,k3)=isapprox(k3,k1+k2)
kerr_index(n0,n2,I)=n0+n2*I
spm_phase(n2,I,L,lam)=2*pi*n2*I*L/lam
critical_power_sf(lam,n0,n2)=lam^2/(2*pi*n0*n2)
pockels_dn(n0,r,E)=0.5*n0^3*r*E
