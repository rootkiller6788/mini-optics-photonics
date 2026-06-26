# 非线性光学 Cheatsheet
> MIT 8.07 / Boyd
```julia
function shg_intensity(deff,L,lam,n1,n2,I1);dk=4*pi*(n2-n1)/lam;8*pi^2*L^2*deff^2/(n1*n2*lam^2*EPS0*C_L)*I1^2*sinc(dk*L/(2pi))^2;end
phase_match_check(k1,k2,k3)=isapprox(k3,k1+k2)
kerr_index(n0,n2,I)=n0+n2*I
spm_phase(n2,I,L,lam)=2*pi*n2*I*L/lam
critical_power_sf(lam,n0,n2)=lam^2/(2*pi*n0*n2)
pockels_dn(n0,r,E)=0.5*n0^3*r*E
```
