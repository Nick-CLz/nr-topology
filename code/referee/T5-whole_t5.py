# Theorem 7.1 (real p), Lemma 7.2, Theorem 9.1 (also n=6,7,8 for information), Remark 10.3 identity
import mpmath as mp, random
from math import comb, factorial
mp.mp.dps=30
random.seed(3)
def u(y,k,p): return mp.exp((p-k)*y)*mp.hyp2f1(-p,k-p,k+1,mp.exp(-2*y))
def h(y,k,p):
    if y==0: return mp.gamma(2*p+1)*mp.rgamma(p+k+1)*mp.rgamma(p-k+1)
    c=mp.mpf(1)
    for i in range(k): c*=(p-i)/mp.mpf(i+1)
    return c*u(y,k,p)
w=mp.inf
for n in range(2,10):
    m=n-1
    for p in [mp.mpf(m),m+mp.mpf('0.3'),m+mp.mpf(1),m+mp.mpf('4.7')]:
        for (y1,y2) in [(0,mp.mpf('0.2')),(mp.mpf('0.1'),mp.mpf('0.5')),(0,mp.mpf(2)),(mp.mpf(1),mp.mpf(3))]:
            L=[mp.log(h(y1,k,p)/h(y2,k,p)) for k in range(m+1)]
            for i in range(0,61):
                th=mp.pi*i/60
                v=(mp.cosh(L[0])-1)+2*sum((1-mp.mpf(k)/n)*(mp.cosh(L[k])-1)*mp.cos(k*th) for k in range(1,m+1))
                w=min(w,v/(mp.cosh(L[0])-1))
print('Thm 7.1 min normalized',mp.nstr(w,6))
# Lemma 7.2
p=mp.mpf('2.5');y=mp.mpf('0.7')
def b(nu):
    f=lambda t: mp.log(u(t,mp.sqrt(nu),p)); return mp.diff(f,y)
def rho(s):
    ps=u(y,mp.mpc(0,mp.sqrt(s)),p)/mp.sinh(y)**p
    return mp.mpf(4)**p*mp.sqrt(s)/(mp.pi*(s+p*p)*abs(ps)**2)
for nu in [mp.mpf(0),mp.mpf(1),mp.mpf('3.3')]:
    # substitute s=x^2
    I=mp.quad(lambda x: rho(x*x)/(x*x+nu)*2*x,[0,1,3,10,40,200,mp.inf])
    print('Lemma7.2 nu',nu,mp.nstr(b(nu),12),mp.nstr((p*p-nu)*I,12))
