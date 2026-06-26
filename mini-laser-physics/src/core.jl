# core.jl -- LaserPhysics
# MIT 8.07 / Siegman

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

pop_inversion(N2,N1,g2,g1)=N2/g2>N1/g1
threshold_gain(R1,R2,L,ai)=ai+log(1/(R1*R2))/(2L)
gaussian_waist(lam,zR)=sqrt(lam*zR/pi)
function gaussian_radius(z,w0,lam);zR=pi*w0^2/lam;w0*sqrt(1+(z/zR)^2);end
rayleigh_range(w0,lam)=pi*w0^2/lam
cavity_fsr(L)=C_L/(2L)
cavity_finesse(R)=pi*sqrt(R)/(1-R)
gain_saturation(g0,I,Isat)=g0/(1+I/Isat)
