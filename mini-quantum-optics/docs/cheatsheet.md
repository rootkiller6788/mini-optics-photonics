# 量子光学 Cheatsheet
> MIT 8.07 / Scully & Zubairy
```julia
function coherent_state(alpha,N=50);n=0:N-1;exp(-abs(alpha)^2/2)*alpha.^n./sqrt.(factorial.(n));end
photon_dist_coherent(alpha,n)=exp(-abs(alpha)^2)*abs(alpha)^(2n)/factorial(n)
fock_state(n,N)=(s=zeros(N);s[n+1]=1;s)
function annihilation_op(N);a=zeros(N,N);for i=1:N-1;a[i,i+1]=sqrt(i);end;a;end
creation_op(N)=annihilation_op(N)'
number_op(N)=creation_op(N)*annihilation_op(N)
mandel_Q(navg,n2avg)=n2avg/navg-navg-1
g2_correlation(photons)=(n=photons;mean(n.*(n.-1))/mean(n)^2)
```
