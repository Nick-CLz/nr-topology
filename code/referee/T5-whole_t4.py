# Theorem 1.2 with extreme functions (a-nu)_+^m; Theorem 5.1 formula (25),(26); Prop 5.4 bound; Theorem 7.1; Lemma 7.2
import mpmath as mp, random
from fractions import Fraction as F
from math import comb,factorial
mp.mp.dps=40
random.seed(1)
# Theorem 1.2: phi=(a-nu)_+^m is a limit of admissible functions
worst=mp.inf
for n in range(2,16):
    m=n-1
    for a in [mp.mpf(m*m)*mp.mpf(j)/23 for j in range(1,24)]:
        ph=[max(a-k*k,0)**m for k in range(m+1)]
        nn=ph[0]
        for i in range(0,181):
            th=mp.pi*i/180
            v=(ph[0]+2*sum((1-mp.mpf(k)/n)*ph[k]*mp.cos(k*th) for k in range(1,m+1)))/nn
            if v<worst: worst=v; w=(n,a,i)
print('Thm1.2 worst normalized',mp.nstr(worst,8),w)
# with m-1 instead of m (one derivative less) is it still true? (only information)
worst=mp.inf
for n in range(3,14):
    m=n-1
    for a in [mp.mpf(m*m)*mp.mpf(j)/23 for j in range(1,24)]:
        ph=[max(a-k*k,0)**(m-1) for k in range(m+1)]
        for i in range(0,181):
            th=mp.pi*i/180
            v=(ph[0]+2*sum((1-mp.mpf(k)/n)*ph[k]*mp.cos(k*th) for k in range(1,m+1)))/ph[0]
            if v<worst: worst=v; w=(n,a,i)
print('power m-1 worst',mp.nstr(worst,8),w)
# Theorem 5.1
def poch(x,k):
    r=mp.mpf(1)
    for i in range(k): r*=x+i
    return r
def T(N,lam,th):
    return sum(poch(lam+1,N-abs(k))/mp.factorial(N-abs(k))*poch(lam,N+abs(k))/mp.factorial(N+abs(k))*mp.cos(k*th) for k in range(-N,N+1))
err=0
for N in range(1,8):
    for lam in [mp.mpf('1.1'),mp.mpf(2),mp.mpf('2.5'),mp.mpf(3),mp.mpf(7)]:
        mu=(lam+1)/2
        q=lambda i: poch(lam+1,i)/mp.factorial(i)
        kap=[]
        for i in range(N+1):
            M=N-i
            if M==0: Phi1=mp.mpf(1)
            elif M==1: Phi1=None
            else:
                Psi=sum(poch(-M,s)*poch(2-M,s)*poch(1+i,s)*poch(lam/2+1+i,s)/(poch(lam+2*i+2,s)*poch(mp.mpf(3)/2-M,s)*poch((3-lam)/2-M,s)*mp.factorial(s)) for s in range(M-1))
                Phi1=poch((lam-1)/2,M)*poch(-mp.mpf(1)/2,M)/(poch(lam+mp.mpf(1)/2+i,M)*poch((lam+1)/2+i,M))*Psi
            K=poch(lam,N)*(lam+N)/(lam*mp.factorial(N))*(-1)**i*poch(-N,i)*poch(N+lam,i)*poch(lam/2+1,i)/(poch(lam+1+i,i)*poch((lam+1)/2,i))*poch(lam+mp.mpf(1)/2+i,M)/poch(mp.mpf(1)/2,N)
            kap.append(mp.mpf(0) if Phi1 is None else K*(q(i)-q(N-1))*Phi1)
        assert kap[N]>0 and all(x>=0 for x in kap)
        for th in [mp.mpf('0.3'),mp.mpf('1.7'),mp.mpf('3.0')]:
            s=sum(kap[i]*(mp.gegenbauer(i,mu,mp.cos(th/2))/mp.gegenbauer(i,mu,1))**2 for i in range(N+1))
            err=max(err,abs(s/T(N,lam,th)-1))
print('Thm5.1 rel err',mp.nstr(err,5))
# Prop 5.4
w=mp.inf
for N in range(1,9):
    for lam in [mp.mpf('1.05'),mp.mpf(2),mp.mpf(5)]:
        for i in range(0,120):
            th=mp.pi*i/120
            w=min(w,T(N,lam,th)/(T(N,lam,0)*mp.cos(th/2)**(2*N*(N+lam)/(lam-1)))-1)
print('Prop5.4 min ratio-1',mp.nstr(w,5))
