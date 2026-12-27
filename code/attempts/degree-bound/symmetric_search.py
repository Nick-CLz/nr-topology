# Finite n, conjugation-symmetric x: for k = 1..m the numbers u_{k,i} = sum_j r_j^{k+2i} cos(k th_j) / sum_j r_j^{k+2i}, 0 <= i <= m-k+E, must take both signs (k = m, E = 0: u = 0).
# Maximize the margin by sequential linear programming.  usage: symmetric_search.py n E seconds seed
import numpy as np, sys, time
from scipy.optimize import linprog
n,Ex,T,seed=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]); rng=np.random.default_rng(seed); t0=time.time(); m=n-1
KK=np.concatenate([np.full(m-k+Ex+1,k) for k in range(1,n)]); PW=np.concatenate([k+2*np.arange(m-k+Ex+1) for k in range(1,n)]).astype(float)
ST=np.r_[0,np.cumsum([m-k+Ex+1 for k in range(1,n)])]
def evalu(rho,th,mu,free):
    E=np.exp(PW[:,None]*rho)*mu; N=E.sum(1); c=np.cos(KK[:,None]*th); sn=np.sin(KK[:,None]*th); u=(E*c).sum(1)/N
    dr=PW[:,None]*E*(c-u[:,None])/N[:,None]; dt=-KK[:,None]*E*sn/N[:,None]*free
    return u,np.hstack([dr,dt])
def marg(u):
    mx=np.maximum.reduceat(u,ST[:-1]); mn=np.minimum.reduceat(u,ST[:-1]); g=np.minimum(mx,-mn)
    if Ex==0: g[-1]=-abs(u[-1])
    return g
runs=0; triv=0; loc=[]; found=None
while time.time()-t0<T and found is None:
    runs+=1; pairs=[p for p in range(max(0,(n-2)//2-1),n//2+1) if n-2*p>=0]; P=rng.choice(pairs); q=n-2*P; mu=np.r_[np.full(P,2.),np.ones(q)]; free=np.r_[np.ones(P),np.zeros(q)]
    th=np.r_[np.sort(rng.uniform(0,np.pi,P)),np.where(rng.random(q)<.5,0.,np.pi)]
    if rng.random()<.6:      # near the directions of a regular n-gon
        if n%2: base=np.pi*(2*np.arange(1,P+1)-1)/n if rng.random()<.5 else 2*np.pi*np.arange(1,P+1)/n
        else: base=2*np.pi*np.arange(1,P+1)/n if q else np.pi*(2*np.arange(1,P+1)-1)/n
        th[:P]=np.clip(base+rng.normal(size=P)*rng.choice([.02,.1,.3]),0,np.pi)
    d=P+q; rho=rng.normal(size=d)*rng.choice([.03,.1,.3,1.])*(3./n); rho-=rho.max(); tr=.1; u,J=evalu(rho,th,mu,free); g=marg(u); f=g.min()
    for it in range(120):
        rows=[];b=[];Aeq=None;beq=None
        for a in range(m):
            s,e=ST[a],ST[a+1]
            if Ex==0 and a==m-1: Aeq=np.r_[J[s],0][None]; beq=np.array([-u[s]]); continue
            ip=s+u[s:e].argmax(); im=s+u[s:e].argmin(); rows+=[np.r_[-J[ip],1],np.r_[J[im],1]]; b+=[u[ip],-u[im]]
        bd=[(-tr*.5,tr*.5)]*d+[(-tr,tr)]*d+[(None,1)]
        r=linprog(np.r_[np.zeros(2*d),-1],A_ub=np.array(rows),b_ub=np.array(b),A_eq=Aeq,b_eq=beq,bounds=bd,method='highs')
        if r.status!=0:
            r=linprog(np.r_[np.zeros(2*d),-1],A_ub=np.array(rows),b_ub=np.array(b),bounds=bd,method='highs')
            if r.status!=0: break
        x=r.x; rho2=rho+x[:d]; rho2-=rho2.max(); rho2=np.maximum(rho2,-12); th2=th+x[d:2*d]*free; u2,J2=evalu(rho2,th2,mu,free); f2=marg(u2).min()
        if f2>f+1e-10: rho,th,u,J,f=rho2,th2,u2,J2,f2; tr=min(tr*1.6,.4)
        else: tr*=.35
        if tr<1e-7 or f>1e-4: break
    w=np.exp(rho); reg=max(abs((mu*w**k*np.cos(k*th)).sum()) for k in range(1,n))/n<2e-3 and rho.min()>-2e-3
    if reg: triv+=1
    elif (Ex>0 and f>1e-7) or (Ex==0 and marg(u)[:-1].min()>1e-7 and abs(u[-1])<1e-9): found=(f,rho,th,mu)
    else: loc.append(f)
print(f'n={n} E={Ex}: runs {runs}, regular {triv}, other local maxima {len(loc)} (best {max(loc) if loc else 0:.2e})', 'FOUND %.2e r=%s th=%s mu=%s'%(found[0],np.round(np.exp(found[1]),4),np.round(np.degrees(found[2]),2),found[3].astype(int)) if found else '',flush=True)
