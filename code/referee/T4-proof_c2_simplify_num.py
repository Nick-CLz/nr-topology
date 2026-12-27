# numerical verification of: |beta_k-kappa_k| <= 2/(C+2) for 0<C<=2, k<m ; and of the shortened proof of (eq:slack)
import mpmath as mp
from math import factorial
mp.mp.dps=40
def gam(m,k): return [factorial(m)//(factorial(l)*factorial(l+k)*factorial(m-2*l-k)) for l in range((m-k)//2+1)]
def beta(G,m,k,C):
    C2=C*C; N=m-k; L=len(G)-1
    # polynomial in C2 from the lowest power: exponent N-2l
    num=mp.mpf(0);den=mp.mpf(0)
    lo=N-2*L
    for l in range(L+1):
        t=G[l]*C2**(L-l); den+=t; num+=(N-2*l)*t
    return num/den
def kappa(m,k,C):
    W=mp.sqrt(k*k+4/(C*C)*(m*m-k*k)); return (m*m-k*k)/(m+W)
worst={}
for m in list(range(1,13))+[15,20,30,45]:
    mn=mp.mpf(9);arg=None
    for k in range(0,m):
        G=gam(m,k)
        for i in range(0,41):
            C=mp.mpf(2)*mp.mpf(10)**(-mp.mpf(i)/8)
            r=abs(beta(G,m,k,C)-kappa(m,k,C))/(2/(C+2))
            if 1-r<mn: mn=1-r;arg=(k,mp.nstr(C,5))
    print('m=%2d  min over k<m, C in (0,2] of 1-|beta-kappa|/(2/(C+2)) = %s at k,C=%s'%(m,mp.nstr(mn,6),arg))
