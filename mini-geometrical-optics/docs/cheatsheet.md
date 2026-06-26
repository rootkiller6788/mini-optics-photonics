# 几何光学 Cheatsheet
> MIT 8.07 / Hecht Ch.5-6
```julia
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
```
