# Remark 10.3 identity; (41), (58); determinants; Prop 9.2(i)
import numpy as np, cmath, math, random
from math import factorial
rng=np.random.default_rng(5)
def gam(m,k,l): return factorial(m)//(factorial(l)*factorial(l+k)*factorial(m-2*l-k))
def f(m,k,H,r): return sum(gam(m,k,l)*r**(2*l+k)*(H+1+r*r)**(m-2*l-k) for l in range((m-k)//2+1))
def E(m,k,H,x): return sum(x[j]**k*sum(gam(m,k,l)*abs(x[j])**(2*l)*(H+1+abs(x[j])**2)**(m-2*l-k) for l in range((m-k)//2+1)) for j in range(len(x)))
err=0
for trial in range(300):
    n=int(rng.integers(2,9)); m=n-1; H=float(rng.choice([0,0.5,3,10.]))
    x=rng.normal(size=n)+1j*rng.normal(size=n)
    for j in range(n-1):
        if rng.random()<0.25: x[j]=0
    J=[j for j in range(n) if x[j]!=0]
    r=abs(x);t=np.angle(x)
    lhs=(n-len(J))*sum(r[i]**(2*m) for i in J)
    for a in range(len(J)):
        for b in range(a):
            i,j=J[a],J[b]
            V=0.5*((r[i]/r[j])**m+(r[j]/r[i])**m)
            for k in range(1,m+1):
                q=(f(m,k,H,r[i])/r[i]**m)/(f(m,k,H,r[j])/r[j]**m)
                V+=(1-k/n)*(q+1/q)*math.cos(k*(t[i]-t[j]))
            lhs+=2*r[i]**m*r[j]**m*V
    rhs=2*sum((1-k/n)*(E(m,k,H,x)*sum(r[i]**(2*m)*cmath.exp(-1j*k*t[i])/f(m,k,H,r[i]) for i in J)).real for k in range(1,m+1))
    err=max(err,abs(lhs-rhs)/max(1,abs(lhs)))
    assert lhs>=-1e-9
print('Remark 10.3 identity rel err',err)
# coefficient check: (-1)^k E_k is the coefficient of e^{-ik theta}, for all real H
err=0
for trial in range(50):
    n=int(rng.integers(2,9)); m=n-1; H=float(rng.uniform(-3,3))
    x=rng.normal(size=n)+1j*rng.normal(size=n)
    M=64; z=np.exp(2j*np.pi*np.arange(M)/M)
    S=sum((H+abs(z-xx)**2)**m for xx in x)
    c=np.fft.ifft(S)  # coefficient of e^{-ik theta}: ifft gives (1/M) sum S e^{+2pi i jk/M}
    for k in range(1,m+1): err=max(err,abs(c[k]-(-1)**k*E(m,k,H,x))/abs(c[0]))
print('Fourier coefficient err',err)
# (41) and (58)
err=0
for trial in range(100):
    n=int(rng.integers(3,9)); m=n-1; H=float(rng.uniform(-0.99,4))
    x=rng.normal(size=n)+1j*rng.normal(size=n); N=np.linalg.norm(x); a=x/N
    al=1/(1+H); be=(1+H)/(1+H+N*N)
    D=1+H+N*N; c=N*N/D**2; s=c/(1+c)
    for k in range(1,m+1):
        lk=(m-k)//2
        Phi=sum(a[j]**k*sum(gam(m,k,l)*al**l*(be*(1-be))**l*abs(a[j])**(2*l)*(be+(1-be)*abs(a[j])**2)**(m-2*l-k) for l in range(lk+1)) for j in range(n))
        Psi=sum(a[j]**k*sum(gam(m,k,l)*s**l*(1-s)**(lk-l)*abs(a[j])**(2*l)*(be+(1-be)*abs(a[j])**2)**(m-2*l-k) for l in range(lk+1)) for j in range(n))
        e=E(m,k,H,x)
        err=max(err,abs(e-N**k*D**(m-k)*Phi)/ (N**k*D**(m-k)),abs(e-N**k*D**(m-k)*(1+c)**lk*Psi)/(N**k*D**(m-k)))
print('(41),(58) err',err)
# inverse of the chart of Section 9.5
for trial in range(5):
    be=rng.uniform(0,1);s=rng.uniform(0,1);c=s/(1-s);D=(1-be)/c;N2=(1-be)**2/c;H=be*(1-be)/c-1
    assert abs(1+H+N2-D)<1e-9*D and abs((1+H)/D-be)<1e-9 and abs(N2/D**2-c)<1e-9*c
# H<-1: constructed points
for n in range(3,10):
    m=n-1;H=-1.7;R=math.sqrt(-1-H)
    if n%2==0: x=np.array([R*cmath.exp(1j*0.3*(j//2))*(-1)**j for j in range(n)])
    else:
        x=R*np.exp(2j*np.pi*np.arange(n)/n); x[0]=-x[0]
    print(n,max(abs(E(m,k,H,x)) for k in range(1,m+1)), abs(np.sum(abs(x)**2)-n*(-1-H)))
