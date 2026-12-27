import numpy as np, itertools
exec(open('code/referee/T4-proof_b1_topo.py').read().split("mx=0;mx2=0")[0])
from scipy.optimize import minimize
def dist(a):
    n=len(a); w=np.exp(2j*np.pi*np.arange(n)/n)/np.sqrt(n); best=9
    for p in itertools.permutations(range(1,n)):
        r=w[[0]+list(p)]; ip=abs(np.vdot(r,a)); best=min(best,np.sqrt(max(0,2-2*ip)))
    return best
rng=np.random.default_rng(3)
def dec(p,n):
    a=p[:n]+1j*p[n:2*n]; a=a/np.linalg.norm(a); b=0.5-0.5*np.cos(p[2*n]); s=0.5-0.5*np.cos(p[2*n+1]); return a,b,s
for n in (3,4,5):
    def f(p):
        a,b,s=dec(p,n); d=dist(a); e=np.linalg.norm(Psi(a,b,s)); return -d/e if e>0 else 0
    best=0;arg=None
    starts=[]
    for t in range(400 if n<5 else 150):
        p=np.concatenate([rng.normal(size=2*n),rng.random(2)*np.pi]); starts.append((f(p),p))
    starts.sort(key=lambda x:x[0])
    for v,p in starts[:4]:
        r=minimize(f,p,method='Nelder-Mead',options=dict(maxiter=1500,maxfev=1500))
        if r.fun<best: best=r.fun;arg=dec(r.x,n)
    print(n,'sup dist/|Psi| approx',-best,'beta,s=',arg[1:],'|a_j|=',np.round(np.abs(arg[0]),3),flush=True)
