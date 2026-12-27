# exact / high precision tests of explicit examples in the text
from fractions import Fraction as F
from math import comb, factorial
import mpmath as mp
mp.mp.dps=40
# (a) n=5 example after the proof of Theorem 1.6(ii)
def cpow(z,k):
    a,b=F(1),F(0)
    for _ in range(k): a,b=a*z[0]-b*z[1],a*z[1]+b*z[0]
    return a,b
pts=[(F(55,73),F(48,73)),(F(55,73),F(-48,73)),
     (F(1499,1500)*F(-60,229),F(1499,1500)*F(221,229)),(F(1499,1500)*F(-60,229),-F(1499,1500)*F(221,229)),(F(-99,100),F(0))]
print('moduli^2',[str(a*a+b*b) for a,b in pts[::2]])
for k in range(1,5):
    s=''
    for p in (1400,90,0):
        re=sum(cpow(z,k)[0]*(z[0]**2+z[1]**2)**p for z in pts); im=sum(cpow(z,k)[1]*(z[0]**2+z[1]**2)**p for z in pts)
        assert im==0
        s+='+' if re>0 else '-' if re<0 else '0'
    print('k',k,s)
# (b) n=6 kernel negative example
m=5;n=6
g={1:lambda y:F(1),2:lambda y:1+y**3,3:lambda y:F(1),4:lambda y:1+y,5:lambda y:F(1)}
r2,s2=F(3,2),F(2,3)
# V(r,s,pi)=1/2(w/w+w/w)+2 sum c_k cosh L_k (-1)^k ; r/s=(r2/s2)^(1/2)=3/2
q=F(3,2)  # r/s
assert q*q==r2/s2
V=(q**m+q**-m)/2
for k in range(1,m+1):
    e=q**(k-m)*g[k](r2)/g[k](s2)
    V+=2*(1-F(k,n))*(e+1/e)/2*(-1)**k
print('V',V,V==F(-1043,5184))
# (c) bracket of (43) for n=2..5
for n in range(2,7):
    m=n-1
    best=min((1-2*sum((1-k/n)*(m-k)**2/m**2*max(-mp.cos(k*mp.pi*i/3600),0) for k in range(1,m)),i) for i in range(3601))
    print('bracket n',n,mp.nstr(best[0],8),best[1]/20)
# coefficients for n=5
print([str(2*(1-F(k,5))*F((4-k)**2,16)) for k in range(1,4)])
# (d) n=10, v_k=m-k, theta=pi, tau^2=17/50
n=10;m=9
def W(n,v2,tau2,th,terms=60):
    m=n-1
    F_n=1+2*sum((1-mp.mpf(k)/n)*mp.cos(k*th) for k in range(1,m+1))
    d2=[None]+[ (mp.mpf((m-k)**2)*(2-mp.mpf((m-k)**2)/v2[k]) if m-k>0 else mp.mpf(0)) for k in range(1,m+1)]
    P1=m*m+2*sum((1-mp.mpf(k)/n)*v2[k]*mp.cos(k*th) for k in range(1,m+1))
    s=F_n+tau2/2*P1
    for i in range(2,terms):
        Pi=mp.mpf(m)**(2*i)-2*sum((1-mp.mpf(k)/n)*v2[k]*(d2[k]**(i-1) if d2[k]>0 else 0)*max(-mp.cos(k*th),0) for k in range(1,m+1))
        s+=tau2**i/mp.factorial(2*i)*Pi
    return s
v2=[None]+[mp.mpf((m-k)**2) for k in range(1,m+1)]
print('W n=10 v=m-k',W(10,v2,mp.mpf(17)/50,mp.pi))
v2b=list(v2); v2b[2]=mp.mpf(62);v2b[4]=mp.mpf(33);v2b[6]=mp.mpf(23)
mn=min((W(10,v2b,mp.mpf(j)/50,mp.pi*i/120),j,i) for j in range(1,60) for i in range(0,121,2))
print('min W n=10 chosen v',mn)
m=8;v2c=[None]+[mp.mpf((m-k)**2) for k in range(1,m+1)]
mn=min((W(9,v2c,mp.mpf(j)/50,mp.pi*i/120),j,i) for j in range(1,60) for i in range(0,121,2))
print('min W n=9',mn)
