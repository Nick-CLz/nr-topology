import numpy as np, itertools
from math import factorial,comb
rng=np.random.default_rng(5)
def gam(m,k,l): return factorial(m)//(factorial(l)*factorial(l+k)*factorial(m-2*l-k))
def E(x,H):
    n=len(x);m=n-1;r2=np.abs(x)**2
    return np.array([sum((x**k)*sum(gam(m,k,l)*r2**l*(H+1+r2)**(m-2*l-k) for l in range((m-k)//2+1))) for k in range(1,m+1)])
def Efourier(x,H):
    n=len(x);m=n-1; N=4*n
    th=2*np.pi*np.arange(N)/N
    f=sum((H+np.abs(np.exp(1j*th)-xj)**2)**m for xj in x)
    # coefficient of e^{-ik th}
    return np.array([(-1)**k*(f*np.exp(1j*k*th)).mean() for k in range(1,m+1)])
def Psi(a,b,s):
    n=len(a);m=n-1;r2=np.abs(a)**2
    out=[]
    for k in range(1,m+1):
        lk=(m-k)//2
        out.append(sum(a**k*sum(gam(m,k,l)*float(s)**l*float(1-s)**(lk-l)*r2**l*(b+(1-b)*r2)**(m-2*l-k) for l in range(lk+1))))
    return np.array(out)
def Phi(a,al,b):
    n=len(a);m=n-1;r2=np.abs(a)**2
    return np.array([sum(a**k*sum(gam(m,k,l)*(al*b*(1-b))**l*r2**l*(b+(1-b)*r2)**(m-2*l-k) for l in range((m-k)//2+1))) for k in range(1,m+1)])
mx=0;mx2=0;mx3=0;mx4=0
for n in range(3,12):
    m=n-1
    for t in range(60):
        x=rng.normal(size=n)+1j*rng.normal(size=n); x*=np.exp(rng.normal())/np.sqrt(n)
        if t%7==0: x[0]=0
        H=-1+(0 if t%5==0 else rng.exponential())
        nx=np.linalg.norm(x);D=1+H+nx**2;b=(1+H)/D;c=nx**2/D**2;s=c/(1+c);a=x/nx
        assert 0<=b<1 and 0<s<1
        # inverse
        c2=s/(1-s); assert abs((1-b)/c2-D)<1e-9*D and abs((1-b)**2/c2-nx**2)<1e-9*nx**2 and abs(b*(1-b)/c2-(1+H))<1e-9*(1+D)
        lhs=E(x,H); rhs=np.array([nx**k*D**(m-k)*(1+c)**((m-k)//2) for k in range(1,m+1)])*Psi(a,b,s)
        sc=np.array([nx**k*D**(m-k)*(1+c)**((m-k)//2) for k in range(1,m+1)])*np.array([gam(m,k,0) for k in range(1,m+1)])
        mx=max(mx,(np.abs(lhs-rhs)/sc).max())
        ef=Efourier(x,H); mx2=max(mx2,(np.abs(lhs-ef)/sc).max())
        if H>-1:
            al=1/(1+H); mx3=max(mx3,abs(c-al*b*(1-b))/c)
        mx4=max(mx4,np.abs(Psi(a,b,0)-Phi(a,0,b)).max())
print('EPsi rel err',mx,' Fourier vs E',mx2,' c=alpha beta(1-beta)',mx3,' Psi(s=0)=Phi(0,beta)',mx4)
# case s=1 kernel
def kern1(m,b,r,rp,TH):
    n=m+1
    k=np.arange(1,m+1);c=1-k/n
    eta=lambda r:np.log(b/r+(1-b)*r)
    L=np.where((m-k)%2==1,eta(r)-eta(rp),0)
    return np.cosh(m*np.log(r/rp))+2*(np.cos(np.outer(TH,k))@(c*np.cosh(L)))
# directly from f_k,w
def kern1b(m,b,r,rp,TH):
    n=m+1;k=np.arange(1,m+1);c=1-k/n
    f=lambda r:np.where((m-k)%2==0,r**m,r**(m-1)*(b+(1-b)*r*r))
    L=np.log(f(r)/r**m/(f(rp)/rp**m))
    return 0.5*((r/rp)**m+(rp/r)**m)+2*(np.cos(np.outer(TH,k))@(c*np.cosh(L)))
worst=9;err=0
for t in range(4000):
    m=int(rng.integers(2,31)); b=rng.choice([0,1,rng.random()]); r,rp=np.exp(rng.normal(size=2)*rng.choice([0.01,0.1,1]))
    TH=np.unique(np.concatenate([rng.random(30)*np.pi,2*np.pi*np.arange(0,(m+1)//2+1)/(m+1)]))
    v=kern1(m,b,r,rp,TH); w=kern1b(m,b,r,rp,TH); l=abs(np.log(r/rp))
    err=max(err,np.abs(v/w-1).max())
    worst=min(worst,(v.min()/((m*m-m)*(np.cosh(l)-1))))
    cnt=sum(1 for k in range(1,m+1) if (m-k)%2==1); assert cnt==m//2 and cnt<=m/2
print('s=1 kernel: min V/((m^2-m)(cosh l-1)) =',worst,' err',err)
# case beta=1, relation f_k/w=c^{(m-k)/2} g_k(1/(sqrt c r))
err=0
for m in range(2,12):
    for t in range(20):
        c=rng.exponential();r=np.exp(rng.normal())
        for k in range(0,m+1):
            f=r**k*sum(gam(m,k,l)*c**l*r**(2*l) for l in range((m-k)//2+1)); C=1/(np.sqrt(c)*r)
            g=sum(gam(m,k,l)*C**(m-2*l-k) for l in range((m-k)//2+1))
            err=max(err,abs(f/r**m/(c**((m-k)/2)*g)-1))
print('beta=1 relation err',err)
