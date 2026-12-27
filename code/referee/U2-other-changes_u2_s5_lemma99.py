import numpy as np, itertools
from math import factorial, comb
rng=np.random.default_rng(5)
def gam(m,k,l): return factorial(m)/(factorial(l)*factorial(l+k)*factorial(m-2*l-k))
def g(m,k,C): return sum(gam(m,k,l)*C**(m-2*l-k) for l in range((m-k)//2+1))
def V(fr,fs,wr,ws,th,n):
    m=n-1
    v=.5*(wr/ws+ws/wr)*np.ones_like(th)
    for k in range(1,m+1):
        L=np.log(fr[k]/wr)-np.log(fs[k]/ws); v=v+2*(1-k/n)*np.cosh(L)*np.cos(k*th)
    return v
th=np.linspace(0,np.pi,721)
err=0; worst=np.inf; cnt_bad=0
for t in range(3000):
    n=rng.integers(3,16); m=n-1
    r,rp=np.exp(rng.uniform(-1.5,1.5,2)); be=rng.choice([0,1,rng.random()]); ell=abs(np.log(r/rp))
    # case s=1
    f=lambda r:{k:(r**m if (m-k)%2==0 else r**(m-1)*(be+(1-be)*r*r)) for k in range(1,m+1)}
    v=V(f(r),f(rp),r**m,rp**m,th,n)
    eta=lambda r:np.log(be/r+(1-be)*r); tau=abs(eta(r)-eta(rp))
    assert tau<=ell*(1+1e-12)
    odd=[k for k in range(1,m+1) if (m-k)%2==1]; assert len(odd)<=m/2
    Fn=1+2*sum((1-k/n)*np.cos(k*th) for k in range(1,m+1))
    form=np.cosh(m*ell)-1+Fn+2*(np.cosh(tau)-1)*sum((1-k/n)*np.cos(k*th) for k in odd)
    err=max(err,np.max(abs(v-form))/np.cosh(m*ell))
    lower=(m*m-m)*(np.cosh(ell)-1)
    if v.min()<lower*(1-1e-9)-1e-9: cnt_bad+=1
    # f_k is, up to a constant factor and up to x^k, the radial function of the system at s=1
    for k in range(1,m+1):
        lk=(m-k)//2; assert abs(r**k*r**(2*lk)*(be+(1-be)*r*r)**(m-2*lk-k)/f(r)[k]-1)<1e-12
    # case beta=1, 0<s<1: f_k(r)/r^m = c^{(m-k)/2} g_k(1/(sqrt(c) r))
    c=np.exp(rng.uniform(-3,3)); 
    ff=lambda r:{k:r**k*sum(gam(m,k,l)*c**l*r**(2*l) for l in range((m-k)//2+1)) for k in range(1,m+1)}
    for k in range(1,m+1):
        assert abs(ff(r)[k]/r**m/(c**((m-k)/2)*g(m,k,1/(np.sqrt(c)*r)))-1)<1e-10
    C1,C2=sorted([1/(np.sqrt(c)*r),1/(np.sqrt(c)*rp)],reverse=True); ta=np.log(C1/C2)
    v=V(ff(r),ff(rp),r**m,rp**m,th,n)
    calV=np.cosh(m*ta)+2*sum((1-k/n)*np.cosh(np.log(g(m,k,C1)/g(m,k,C2)))*np.cos(k*th) for k in range(1,m+1))
    err=max(err,np.max(abs(v-calV))/np.cosh(m*ta))
    if n>=9: worst=min(worst,(calV/np.cosh(m*ta)).min()) if ta>1e-3 else worst
print('kernels in the proof of Lemma square2: max rel. deviation %.1e, violations of the lower bound (m^2-m)(cosh l-1):'%err,cnt_bad)
print('min of calV/cosh(m tau) for n>=9 in the sample (should be >0): %.3e'%worst)
# Theorem topneg (ii): zeros for H<-1
def coef(x,H,m):
    N=4*m+4; ph=np.exp(2j*np.pi*np.arange(N)/N); s=sum((H+abs(ph-z)**2)**m for z in x)
    c=np.fft.fft(s)/N; return np.max(abs(c[1:N//2+1]))/ (np.max(abs(s))+sum((abs(H)+(1+abs(z))**2)**m for z in x))
for n in range(3,10):
    H=-1-rng.exponential()-0.05; R=np.sqrt(-1-H); m=n-1
    if n%2: x=R*np.exp(2j*np.pi*np.arange(n)/n); x[0]*=-1
    else:
        p=R*np.exp(2j*np.pi*rng.random(n//2)); x=np.concatenate([p,-p])
    reg=R*np.exp(2j*np.pi*np.arange(n)/n)
    # is x regular?  (n-th powers equal and all distinct)
    isreg=np.ptp((x**n).real)<1e-9 and np.ptp((x**n).imag)<1e-9
    print('n=%d H=%.3f: ||x||^2-n(-1-H)=%.1e, nonconstant part %.1e (regular n-gon: %.1e), x regular: %s'%(n,H,np.sum(abs(x)**2)-n*(-1-H),coef(x,H,m),coef(reg,H,m),isreg))
