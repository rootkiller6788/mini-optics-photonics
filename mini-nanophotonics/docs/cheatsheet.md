# 纳米光子学 Cheatsheet
> MIT 8.07 / Novotny & Hecht
```julia
drude_eps(omega,omegap,gamma)=1-omegap^2/(omega^2+1im*gamma*omega)
function spp_wavevector(omega,epsm,epsd);omega/C_L*sqrt(epsm*epsd/(epsm+epsd));end
mie_Q_sca(x,m)=x<0.1 ? 8/3*x^4*abs((m^2-1)/(m^2+2))^2 : 2.0
bragg_condition_1d(n1,n2,d1,d2,lam0)=(n1*d1+n2*d2,lam0/2)
purcell_factor(lam,n,Q,V)=3/(4*pi^2)*(lam/n)^3*Q/V
metamaterial_n(eps,mu)=eps<0&&mu<0 ? -sqrt(abs(eps*mu)) : sqrt(eps*mu)
```
