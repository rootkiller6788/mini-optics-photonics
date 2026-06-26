# core.jl -- FiberOptics
# MIT 8.07 / Agrawal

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

NA_fiber(nc,ncl)=sqrt(nc^2-ncl^2)
V_parameter(a,lam,NA)=2*pi*a*NA/lam
single_mode_cond(V)=V<2.405
num_modes_step(V)=V^2/2
cutoff_wavelength(a,NA)=2*pi*a*NA/2.405
attenuation_coeff(Pin,Pout,L)=-10/L*log10(Pout/Pin)
chromatic_disp_broadening(D,L,dlam)=abs(D)*L*dlam
nonlinear_length(gamma,P0)=1/(gamma*P0)
dispersion_length(T0,beta2)=T0^2/abs(beta2)
soliton_order(N,LD,LNL)=sqrt(LD/LNL)
