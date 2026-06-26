# core.jl -- OpticalInstrument
# MIT 8.07 / Hecht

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

polarizer_malus(I0,theta)=I0*cos(theta)^2
wave_plate_retardance(dn,d,lam)=2*pi*dn*d/lam
qwp_thickness(lam,dn)=lam/(4dn)
hwp_thickness(lam,dn)=lam/(2dn)
opl(n,d)=n*d
contrast_visibility(Imax,Imin)=(Imax-Imin)/(Imax+Imin)
spectrometer_R(lam,N,m)=m*N
fp_etalon_fsr(n,d,theta)=C_L/(2n*d*cos(theta))
fp_finesse(R)=pi*sqrt(R)/(1-R)
