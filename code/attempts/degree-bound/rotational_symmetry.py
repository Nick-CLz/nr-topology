#!/usr/bin/env python3
"""Do sets with an additional rotational symmetry give examples for smaller n (Proposition 8.5)?  NUMERICAL, floating point.

    python3 rotational_symmetry.py N d seconds seed          (for example: 22 2 55 1)

If x is invariant under rotation by 2 pi/d and n = d N, then the equations with k not divisible by d hold automatically, and with
y = x^d (N coordinates) the others become conditions on  sum_i y_i^k |y_i|^(2s),  k = 1..N-1,  s = 0, 1/d, ..., (n-1)/d - k:
for d > 1 the range of s is longer than for n = N, and there is no equation any more.  The program maximises the smallest margin."""
import os; os.environ.setdefault('OMP_NUM_THREADS','1')
import sys, math, time, numpy as np
from scipy.optimize import linprog
N=int(sys.argv[1]); d=int(sys.argv[2]); T=float(sys.argv[3]); seed=int(sys.argv[4]); rng=np.random.default_rng(seed); n=d*N; M=(n-1)/d; KK=int(math.floor(M+1e-12)); eq=(d==1)
rows=[(k,k+2*j/d) for k in range(1,KK+1) for j in range(0,n-1-d*k+1)]; K=np.array([a for a,_ in rows]); E=np.array([b for _,b in rows]); st=np.r_[[i for i in range(len(K)) if i==0 or K[i]!=K[i-1]]].astype(int); last=len(st)-(1 if eq else 0)
def ev(mu,rho,th,jac=True):
    P=np.exp(E[:,None]*rho)*mu; S=P.sum(1); c=np.cos(K[:,None]*th); u=(P*c).sum(1)/S
    if not jac: return u
    s=np.sin(K[:,None]*th); return u,np.hstack([E[:,None]*P*(c-u[:,None])/S[:,None],-K[:,None]*P*s/S[:,None]])
def marg(u): return np.minimum(np.maximum.reduceat(u,st),-np.minimum.reduceat(u,st))[:last],(u[-1] if eq else 0.)
def regular(mu,rho,th):                      # distance from a regular N-gon (all moduli equal)
    return np.ptp(rho)
def opt(mu,rho,th,fix,T0,tr=.05):
    D=len(mu); t0=time.time(); rho=rho-rho.max(); u,J=ev(mu,rho,th); g,e=marg(u); f=g.min()-50*abs(e)
    while time.time()-t0<T0 and tr>1e-7:
        A,b=[],[]
        for a in range(last):
            s=st[a]; t=st[a+1] if a+1<len(st) else len(u); ip=s+u[s:t].argmax(); im=s+u[s:t].argmin(); A+=[np.r_[-J[ip],1],np.r_[J[im],1]]; b+=[u[ip],-u[im]]
        bd=[(-tr*.3,tr*.3)]*D+[((-tr,tr) if not q else (0,0)) for q in fix]+[(None,1)]
        kw=dict(A_eq=np.r_[J[-1],0][None],b_eq=[-u[-1]]) if eq else {}
        r=linprog(np.r_[np.zeros(2*D),-1],A_ub=np.array(A),b_ub=np.array(b),bounds=bd,method='highs',**kw)
        if r.status!=0:
            tr*=2
            if tr>.5: break
            continue
        r2=rho+r.x[:D]; r2-=r2.max(); t2=th+r.x[D:2*D]; u2,J2=ev(mu,r2,t2); g2,e2=marg(u2); f2=g2.min()-50*abs(e2)
        if f2>f+1e-10: rho,th,u,J,f=r2,t2,u2,J2,f2; tr=min(tr*1.5,.15)
        else: tr*=.4
    return f,rho,th
t0=time.time(); best=[]; c=0
while time.time()-t0<T:
    c+=1; q=rng.random()
    if q<.6:                                   # shape of the known examples: a multiple positive point and pairs with nearly equal angles
        a=max(1,int(round(N*rng.uniform(.2,.6)))); p=(N-a)//2; a=N-2*p; top=rng.uniform(1.3,2.4); ang=math.pi-np.linspace(top,rng.uniform(.03,.25),p); mu=np.r_[a,np.full(p,2)].astype(float); rho=np.r_[-rng.uniform(1,12)/N,-np.sort(np.abs(rng.normal(0,1.5,p)))[::-1]/N]; th=np.r_[0,ang]
    else:                                      # random conjugation-invariant sets
        s=int(rng.integers(0,3)); s=s if (N-s)%2==0 else (s+1)%3
        if (N-s)%2: continue
        p=(N-s)//2; mu=np.r_[np.ones(s),np.full(p,2)].astype(float); rho=-np.abs(rng.normal(0,3,s+p))/N; th=np.r_[[0,math.pi][:s],rng.uniform(.05,math.pi-.05,p)]
    fix=(np.abs(th)<1e-12)|(np.abs(th-math.pi)<1e-12); f,rho,th=opt(mu,rho,th,list(fix),4.0); best.append((f,np.ptp(rho),int(mu[0]),len(mu)))
B=sorted([b for b in best if b[1]>1e-3],reverse=True)[:4]; print(f'N={N} d={d} n={n}: {c} starts; best margins (irregular):',[(round(x[0],5),round(x[1],3),x[2],x[3]) for x in B],flush=True)
