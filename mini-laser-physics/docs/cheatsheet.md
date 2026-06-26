# 激光物理 Cheatsheet
> MIT 8.07 / Siegman
```julia
pop_inversion(N2,N1,g2,g1)=N2/g2>N1/g1
threshold_gain(R1,R2,L,ai)=ai+log(1/(R1*R2))/(2L)
gaussian_waist(lam,zR)=sqrt(lam*zR/pi)
function gaussian_radius(z,w0,lam);zR=pi*w0^2/lam;w0*sqrt(1+(z/zR)^2);end
rayleigh_range(w0,lam)=pi*w0^2/lam
cavity_fsr(L)=C_L/(2L)
cavity_finesse(R)=pi*sqrt(R)/(1-R)
gain_saturation(g0,I,Isat)=g0/(1+I/Isat)
```
