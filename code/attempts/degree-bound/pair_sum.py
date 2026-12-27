# Global form of the pair test:  R(x;lam) = sum_{j!=l} w_j w_l V_jl = 2 sum_k c_k Re(E_k conj(Et_k)),  E_k = sum w_j e^{lam_kj} z_j^k, Et_k = sum w_j e^{-lam_kj} z_j^k,
# w_j = r_j^m, |lam_kj - lam_kl| <= (m-k) |log r_j - log r_l|.   Is R >= 0 for every n (single pairs can be negative for n >= 6)?   usage: pair_sum.py n seconds seed
import numpy as np, sys, time
from scipy.optimize import minimize
n,T,seed=int(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]); LIP=float(sys.argv[4]) if len(sys.argv)>4 else 1.0
m=n-1; k=np.arange(1,n); c=1-k/n; rng=np.random.default_rng(seed); t0=time.time(); B=(m-k)*LIP
def f(v):
    th=v[:n]; s=v[n:n+m]; u=v[n+m:].reshape(m,m)      # u[k-1,i]
    d=s*s; tau=-np.r_[0,np.cumsum(d)]; su=np.sin(u); lam=np.c_[np.zeros(m),np.cumsum(B[:,None]*d*su,1)]
    w=np.exp(m*tau); z=np.exp(1j*np.outer(k,th)); P=w*np.exp(lam)*z; Q=w*np.exp(-lam)*z; E=P.sum(1); Et=Q.sum(1)
    S=(w*w).sum()*n; N=2*(c*(E*Et.conj()).real).sum(); g1=2*c[:,None]*(P*Et.conj()[:,None]); g2=2*c[:,None]*(E[:,None]*Q.conj())
    dth=(1j*k[:,None]*g1-1j*k[:,None]*g2).real.sum(0); dw=(g1+g2).real.sum(0)*m; dl=(g1-g2).real
    F=N/S; dS=n*2*w*w*m
    gth=dth/S; gt=(dw-F*dS)/S; gl=dl/S            # derivative w.r.t. tau_j, lam_kj
    ct=np.cumsum(gt[::-1])[::-1][1:]; cl=np.cumsum(gl[:,::-1],1)[:,::-1][:,1:]
    gs=2*s*(-ct+(B[:,None]*su*cl).sum(0)); gu=B[:,None]*d*np.cos(u)*cl
    return F,np.r_[gth,gs,gu.ravel()]
if __name__=='__main__':
    v=rng.normal(size=n+m+m*m); F,g=f(v); h=1e-6; num=np.array([(f(v+h*e)[0]-f(v-h*e)[0])/(2*h) for e in np.eye(len(v))]); print('gradient check',abs(num-g).max())
    best=9; runs=0; neg=0
    while time.time()-t0<T:
        runs+=1; th=rng.uniform(0,2*np.pi,n) if rng.random()<.5 else 2*np.pi*rng.permutation(n)/n+rng.normal(size=n)*rng.choice([.05,.3])
        v=np.r_[th,rng.normal(size=m)*rng.choice([.05,.2,.5])*(3/n)**.5,rng.normal(size=m*m)*2]
        r=minimize(f,v,jac=True,method='L-BFGS-B',options=dict(maxiter=600,maxfun=900)); neg+=r.fun<-1e-9
        if r.fun<best-1e-9:
            best=r.fun; x=r.x; tau=-np.r_[0,np.cumsum(x[n:n+m]**2)]; print(f'n={n} run {runs}: min R/(n sum w^2) = {best:.3e}   r^m =',np.round(np.exp(m*tau),3),' angles',np.round(np.degrees((x[:n]-x[0])%(2*np.pi)),1),flush=True)
    print(f'n={n} LIP={LIP}: {runs} runs, {neg} negative, best {best:.4e}')
