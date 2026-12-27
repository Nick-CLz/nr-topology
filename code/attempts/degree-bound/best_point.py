# Best single test: B_l = Re sum_k 2 c_k E_k conj(z_l^k)/f_k(r_l),  E_k = sum_j f_k(r_j) z_j^k, slopes of log f_k in log r within [k, 2m-k] (LIP scales the half width m-k).
# Is max_l B_l >= 0 for all x and all f of the class?   Minimize a soft maximum.   usage: best_point.py n seconds seed [LIP]
import numpy as np, sys, time
from scipy.optimize import minimize
n,T,seed=int(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]); LIP=float(sys.argv[4]) if len(sys.argv)>4 else 1.0
m=n-1; k=np.arange(1,n); c=2*(1-k/n); rng=np.random.default_rng(seed); t0=time.time(); H=(m-k)*LIP
def parts(v):
    th=v[:n]; s=v[n:n+m]; u=v[n+m:].reshape(m,m); d=s*s; sl=m+H[:,None]*np.sin(u); mu=-np.c_[np.zeros(m),np.cumsum(sl*d,1)]
    return th,s,u,d,sl,mu
def f(v,beta):
    th,s,u,d,sl,mu=parts(v); z=np.exp(1j*np.outer(k,th)); P=np.exp(mu)*z; Q=c[:,None]*np.exp(-mu)*z.conj(); E=P.sum(1)
    X=E[:,None]*Q; B=X.real.sum(0); a=B.max(); e=np.exp(beta*(B-a)); p=e/e.sum(); F=a+np.log(e.sum())/beta-np.log(n)/beta
    G=(Q*p).sum(1)                         # dF/dE_k (complex)
    dmu=(G[:,None]*P).real-(X*p).real; dth=(1j*k[:,None]*G[:,None]*P).real.sum(0)+(-1j*k[:,None]*X*p).real.sum(0)
    cl=np.cumsum(dmu[:,::-1],1)[:,::-1][:,1:]; gs=-2*s*(sl*cl).sum(0); gu=-H[:,None]*np.cos(u)*d*cl
    return F,np.r_[dth,gs,gu.ravel()]
if __name__=='__main__':
    v=rng.normal(size=n+m+m*m)*.7; F,g=f(v,3.); h=1e-6; num=np.array([(f(v+h*e,3.)[0]-f(v-h*e,3.)[0])/(2*h) for e in np.eye(len(v))]); print('gradient check',abs(num-g).max())
    best=9; runs=neg=0
    while time.time()-t0<T:
        runs+=1; q=rng.random(); th=rng.uniform(0,2*np.pi,n) if q<.4 else 2*np.pi*rng.permutation(n)/n+rng.normal(size=n)*rng.choice([.05,.3]) if q<.7 else np.pi*rng.integers(0,2,n)+rng.normal(size=n)*.3
        v=np.r_[th,rng.normal(size=m)*rng.choice([.1,.3,.6,1.])*(3/n)**.5,rng.normal(size=m*m)*2]
        with np.errstate(all='ignore'):
            for beta in (3.,20.,150.):
                r=minimize(f,v,args=(beta,),jac=True,method='L-BFGS-B',options=dict(maxiter=250,maxfun=400)); v=r.x
                if not np.isfinite(r.fun): break
        if not np.isfinite(r.fun): continue
        th,s,u,d,sl,mu=parts(v); z=np.exp(1j*np.outer(k,th)); E=(np.exp(mu)*z).sum(1); B=(E[:,None]*c[:,None]*np.exp(-mu)*z.conj()).real.sum(0).max(); neg+=B<-1e-6
        if B<best-1e-7: best=B; print(f'n={n} run {runs}: max_l B_l = {best:.3e}  log r*m =',np.round(-m*np.r_[0,np.cumsum(d)],3),' angles',np.round(np.degrees((th-th[0])%(2*np.pi)),1),flush=True)
    print(f'n={n} LIP={LIP}: {runs} runs, {neg} negative, best {best:.4e}')
