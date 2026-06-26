# core.jl -- Nanophotonics
# MIT 8.07 / Novotny & Hecht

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

drude_eps(omega,omegap,gamma)=1-omegap^2/(omega^2+1im*gamma*omega)
function spp_wavevector(omega,epsm,epsd);omega/C_L*sqrt(epsm*epsd/(epsm+epsd));end
mie_Q_sca(x,m)=x<0.1 ? 8/3*x^4*abs((m^2-1)/(m^2+2))^2 : 2.0
bragg_condition_1d(n1,n2,d1,d2,lam0)=(n1*d1+n2*d2,lam0/2)
purcell_factor(lam,n,Q,V)=3/(4*pi^2)*(lam/n)^3*Q/V
metamaterial_n(eps,mu)=eps<0&&mu<0 ? -sqrt(abs(eps*mu)) : sqrt(eps*mu)
