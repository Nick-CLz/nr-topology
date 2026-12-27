# Strictness: Lemma 7.5(iv) as stated is only weak (phi=1 has zeros); the supplement phi-a_m P_{m,m}; Q_j=(1/j!^2) q ; minima of q
from fractions import Fraction as F
from math import comb, factorial as f
import mpmath as mp
mp.mp.dps=40
def P(m,j,k):
    r=1
    for i in range(j): r*=((m-i)**2-k*k)
    return r
for m in range(1,41):
    assert P(m,m,0)==f(m)**2 and all(P(m,m,k)==0 for k in range(1,m+1))
    for j in range(m+1):
        for k in range(m+1):
            assert P(m,j,k)==f(j)**2*comb(m-k,j)*comb(m+k,j)
print("P_{m,m}(0)=m!^2, P_{m,m}(k)=0 (k>=1); P_{m,j}=j!^2 C C  ok")
# minima of q for all m<=14, location, zero set
def q(m,j,t): return (m+1)*P(m,j,0)+2*mp.fsum((m+1-k)*P(m,j,k)*mp.cos(k*t) for k in range(1,m+1))
zer={}
for m in range(1,15):
    for j in range(m+1):
        N=40*(m+1)
        vals=[(q(m,j,mp.pi*i/N)/((m+1)*P(m,j,0)),i) for i in range(N+1)]
        v,i=min(vals)
        assert v>-mp.mpf(10)**(-30)
        if v<mp.mpf(10)**(-25): zer.setdefault(j if j==0 else (m-j,'j>0'),set()).add((m,str(mp.nstr(mp.mpf(i)/N,6))))
print("zeros of q found on grid (key: j=0, or N=m-j):")
for k,v in zer.items(): print(k, sorted(v)[:6], len(v))
