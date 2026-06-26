# 光纤光学 Cheatsheet
> MIT 8.07 / Agrawal
```julia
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
```
