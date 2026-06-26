# 光学仪器 Cheatsheet
> MIT 8.07 / Hecht
```julia
polarizer_malus(I0,theta)=I0*cos(theta)^2
wave_plate_retardance(dn,d,lam)=2*pi*dn*d/lam
qwp_thickness(lam,dn)=lam/(4dn)
hwp_thickness(lam,dn)=lam/(2dn)
opl(n,d)=n*d
contrast_visibility(Imax,Imin)=(Imax-Imin)/(Imax+Imin)
spectrometer_R(lam,N,m)=m*N
fp_etalon_fsr(n,d,theta)=C_L/(2n*d*cos(theta))
fp_finesse(R)=pi*sqrt(R)/(1-R)
```
