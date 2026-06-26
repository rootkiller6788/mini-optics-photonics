# core.jl -- GeometricalOptics
# MIT 8.07 / Hecht Ch.5-6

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

snell_law(n1,theta1,n2)=asin(n1*sin(theta1)/n2)
crit_angle(n1,n2)=asin(n2/n1)
brewster_angle(n1,n2)=atan(n2/n1)
lens_maker(n,R1,R2)=(n-1)*(1/R1-1/R2)
thin_lens_eq(so,f)=so*f/(so-f)
magnification(si,so)=-si/so
f_number(f,D)=f/D
NA_num(n,theta)=n*sin(theta)
rayleigh_criterion(lam,NA)=1.22*lam/(2NA)
tel_magnification(fo,fe)=-fo/fe
