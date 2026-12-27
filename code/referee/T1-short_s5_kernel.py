# Second proof of Theorem 7.1 for p=m: h_k(y)=g_{m,k}(2cosh y); L_k in K_m; cosh L_k -1 in K_m (exact), final sum >= 0
from fractions import Fraction as F
from math import factorial as f
import mpmath as mp
mp.mp.dps=60
def gpoly(m,k,c):
    return sum(F(f(m),f(l)*f(l+k)*f(m-2*l-k))*c**(m-2*l-k) for l in range((m-k)//2+1))
def P(m,j,k):
    r=1
    for i in range(j): r*=((m-i)**2-k*k)
    return r
def coeffs(m,phi):
    a=[]
    for j in range(m+1):
        k=m-j
        a.append((phi[k]-sum(a[i]*P(m,i,k) for i in range(j)))/P(m,j,k))
    return a
# h_k from the integral
for m in (1,2,3,5):
    for y in (0,mp.mpf('0.3'),mp.mpf(2)):
        for k in range(m+1):
            I=(-1)**k/(2*mp.pi)*mp.quad(lambda t:(2*mp.cosh(y)-2*mp.cos(t))**m*mp.cos(k*t),mp.linspace(0,2*mp.pi,9))
            c=2*mp.cosh(y)
            g=sum(mp.mpf(f(m))/(f(l)*f(l+k)*f(m-2*l-k))*c**(m-2*l-k) for l in range((m-k)//2+1))
            assert abs(I-g)<mp.mpf(10)**(-40)*(1+g)
print("h_k(y)=g_{m,k}(2cosh y) ok")
pairs=[(F(3),F(2)),(F(2001,1000),F(2)),(F(10**4),F(2)),(F(5),F(9,2)),(F(100),F(99)),(F(9,4),F(17,8))]
mn=None
for m in range(1,26):
    for c1,c2 in pairs:
        r=[gpoly(m,k,c1)/gpoly(m,k,c2) for k in range(m+1)]
        ch=[(x+1/x)/2-1 for x in r]
        a=coeffs(m,ch)
        assert all(x>=0 for x in a),(m,c1,c2)
        L=[mp.log(mp.mpf(x.numerator)/x.denominator) for x in r]
        aL=coeffs(m,L)
        # relative size check (numerical)
        assert min(aL)>-mp.mpf(10)**(-45), (m,c1,c2,min(aL))
        # final sum on a fine grid
        w=[mp.mpf((ch[k]*(m+1-k)/(m+1)).numerator)/(ch[k]*(m+1-k)/(m+1)).denominator for k in range(m+1)]
        mp.mp.dps=30
        s=min(w[0]+2*mp.fsum(w[k]*mp.cos(k*t) for k in range(1,m+1)) for t in [mp.pi*i/(6*m+6) for i in range(6*m+7)])
        mp.mp.dps=60
        assert s>=-mp.mpf(10)**(-25)*w[0]
        mn=s/w[0] if mn is None else min(mn,s/w[0])
print("cosh L-1 in K_m exactly, sum>=0; min relative value",mp.nstr(mn,5))
