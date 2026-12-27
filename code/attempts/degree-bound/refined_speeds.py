"""Which speeds v_k in the proof of Proposition 8.5(i) are good?  NUMERICAL, floating point.
Usage: python3 refined_speeds.py 8 9 10 11 12      (a few seconds per n)
Lemma 8.7 gives 2 + v^2 tau^2 <= M_k <= 2 + 2 v^2 sum_{i>=1} delta^(2i-2) tau^(2i)/(2i)!, delta^2 = d^2 (2 - d^2/v^2), d = n-1-k, v = v_k >= d.
W(tau, theta) is the resulting lower bound for the refined kernel.  Printed: the minimum of W / (F_n + cosh(m tau) - 1) for v_k = d_k,
and the largest minimum found by sequential linear programming over constant speeds (negative = the method fails with constant speeds),
with the place of the minimum and the ratios v_k/d_k.  For fixed (tau, theta) W is a concave function of (v_1^2, ..., v_m^2), because
v^2 delta^(2i-2) = d^(2i-2) v^2 (2 - d^2/v^2)^(i-1) is a convex function of v^2 >= d^2.  So the tangent planes at one point bound W from above
everywhere, and one linear programme without a trust region gives an upper bound for ALL constant speeds; it is printed as well
(negative = no constant speeds work, already on the grid).  The exact verification for n = 10 is in check_proof.py, part `refined`.
In the code b*v = delta."""
import numpy as np, sys
from scipy.optimize import linprog, minimize
def setup(n, nth=None, nx=90, xmax=None):
    m=n-1; k=np.arange(1,n); c=1-k/n; d=(m-k).astype(float)
    th=np.unique(np.concatenate([np.linspace(0,np.pi,16*n+1),2*np.pi*np.arange(1,n//2+1)/n]))
    tau=np.concatenate([[1e-3],np.linspace(.03,1.0,nx)*12.0/m]); C=np.cos(np.outer(th,k)); Fn=1+2*C@c
    return m,k,c,d,th,tau,C,Fn
def worst(e,S,full=False):
    m,k,c,d,th,tau,C,Fn=S; v2=d*d+np.maximum(e,0)*np.maximum(d,0)**2*0+np.maximum(e,0)       # v_k^2 = d_k^2 + e_k
    v=np.sqrt(v2); kap=np.where(v2>0,1-d*d/np.maximum(v2,1e-300),0); b2=1-kap**2; b2=np.maximum(b2,1e-9); b=np.sqrt(b2)
    lo=2+np.outer(tau**2,v2); up=2+(2*np.cosh(np.outer(tau,b*v))-2)/b2
    P=np.maximum(C,0); N=np.maximum(-C,0)
    W=np.cosh(m*tau)[:,None]+(lo*c)@P.T-(up*c)@N.T
    R=(W)/(np.maximum(Fn,0)[None,:]+np.cosh(m*tau)[:,None]-1)
    if full: i,j=np.unravel_index(np.argmin(R),R.shape); return R[i,j],tau[i]**2,th[j]*180/np.pi
    return R
def optimise(n,seed=0,it=400):
    S=setup(n); m,k,c,d,th,tau,C,Fn=S; e=np.zeros(n-1); best=worst(e,S).min(); step=np.ones(n-1)*2.0
    # sequential LP on the active constraints
    tr=2.0
    for q in range(it):
        R=worst(e,S); base=R.min(); idx=np.argwhere(R<base+0.25*max(.05,abs(base))+.05); 
        if len(idx)>4000: idx=idx[np.argsort(R[idx[:,0],idx[:,1]])[:4000]]
        G=np.zeros((len(idx),n-1)); h=1e-4
        for a in range(n-1):
            if d[a]==0: continue
            ee=e.copy(); ee[a]+=h; G[:,a]=(worst(ee,S)[idx[:,0],idx[:,1]]-R[idx[:,0],idx[:,1]])/h
        A=np.hstack([-G,np.ones((len(idx),1))]); r=linprog(np.r_[np.zeros(n-1),-1],A_ub=A,b_ub=R[idx[:,0],idx[:,1]],bounds=[(max(-tr,-e[a]),tr) if d[a]>0 else (0,0) for a in range(n-1)]+[(None,None)],method='highs')
        if r.status!=0: break
        ne=e+r.x[:-1]; nb=worst(ne,S).min()
        if nb>base+1e-9: e=ne; tr=min(tr*1.5,8)
        else: tr/=3
        if tr<1e-4: break
    R=worst(e,S); idx=np.argwhere(R<np.inf); idx=idx[np.argsort(R[idx[:,0],idx[:,1]])[:20000]]; G=np.zeros((len(idx),n-1)); h=1e-4
    for a in range(n-1):
        if d[a]>0: ee=e.copy(); ee[a]+=h; G[:,a]=(worst(ee,S)[idx[:,0],idx[:,1]]-R[idx[:,0],idx[:,1]])/h
    r=linprog(np.r_[np.zeros(n-1),-1],A_ub=np.hstack([-G,np.ones((len(idx),1))]),b_ub=R[idx[:,0],idx[:,1]],bounds=[(-e[a],None) if d[a]>0 else (0,0) for a in range(n-1)]+[(None,None)],method='highs')
    return worst(e,S,True),e,d,(r.x[-1] if r.status==0 else None)
if __name__=="__main__":
  for n in map(int,sys.argv[1:]):
    w,e,d,ub=optimise(n); S=setup(n); print('n =',n,' speeds d_k: %.4f'%worst(np.zeros(n-1),S).min(),' best constant speeds: %.4f at tau^2=%.3f theta=%.1f'%w,' upper bound for all constant speeds:',None if ub is None else '%.4f'%ub,' v_k/d_k:',np.round(np.sqrt((d*d+e)/np.maximum(d*d,1e-9))[:-1],3),flush=True)
