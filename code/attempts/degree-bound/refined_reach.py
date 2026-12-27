"""How far can the refined pair test (Lemma 8.6) reach?  NUMERICAL, floating point.
Usage: python3 refined_reach.py 6 8 10 11 12 14      (a few seconds per n)
One particular system: phi_k(t) = f_k(e^t)/e^(mt) is e^(d_k t), d_k = m-k, for odd k, and constant for even k.  The functions u_k enter V* only through
M_k = phi_k(t)/phi_k(s) + phi_k(s)/phi_k(t) + phi_k(t) phi_k(s) (u_k(t)-u_k(s))^2.  The more general (vector-valued) choices for which M_k depends on
tau = t-s only have the form
    M_k = 2cosh(d_k tau) + sum over xi of rho_k(xi) (2cosh(d_k tau) - 2cos(xi tau))      (k odd),    rho_k >= 0,
    M_k = 2 + a_k tau^2 + sum over xi of nu_k(xi) (2 - 2cos(xi tau))                     (k even),   a_k, nu_k >= 0,
and V* is linear in them.  The linear programme maximises delta such that V* >= delta (F_n(theta) + cosh(m tau) - 1) on a grid.
delta < 0: for this system no choice of this form (with the frequencies xi of the list) works."""
import numpy as np, sys
from scipy.optimize import linprog
def run(n, A, nt=60, nth=None, xis=None, tmax=None):
    m=n-1; c=1-np.arange(n)/n; d=m-np.arange(n)
    nth=nth or 12*n; th=np.linspace(0,np.pi,nth+1)
    th=np.unique(np.concatenate([th,2*np.pi*np.arange(1,n//2+1)/n]))
    tmax=tmax or 6.0/m*2.2; ts=np.concatenate([[1e-3],np.linspace(tmax/nt,tmax,nt)])
    xis=np.linspace(0.5*m/6,3.0*m,18) if xis is None else xis
    T,TH=np.meshgrid(ts,th,indexing='ij'); T=T.ravel(); TH=TH.ravel()
    Fn=1+2*sum(c[k]*np.cos(k*TH) for k in range(1,n))
    scale=np.maximum(Fn,0)+np.cosh(m*T)-1
    base=np.cosh(m*T)+sum(c[k]*(2*np.cosh(d[k]*T) if k in A else 2.0)*np.cos(k*TH) for k in range(1,n))
    cols=[];names=[]
    for k in range(1,n):
        ck=c[k]*np.cos(k*TH)
        if k in A:
            if d[k]==0: continue
            for xi in [0]+list(xis): cols.append(ck*(2*np.cosh(d[k]*T)-2*np.cos(xi*T))); names.append((k,'rho',xi))
        else:
            cols.append(ck*m*m*T*T); names.append((k,'tau2',0))
            for xi in xis: cols.append(ck*(2-2*np.cos(xi*T))); names.append((k,'nu',xi))
    M=np.array(cols).T/scale[:,None]; b=base/scale
    # maximise delta : -M v + delta <= b
    G=np.hstack([-M,np.ones((M.shape[0],1))]); obj=np.zeros(G.shape[1]); obj[-1]=-1
    r=linprog(obj,A_ub=G,b_ub=b,bounds=[(0,None)]*(G.shape[1]-1)+[(None,1)],method='highs')
    base_delta=(b).min()
    return (r.x[-1] if r.status==0 else None), base_delta, r
if __name__=='__main__':
    for n in map(int,sys.argv[1:]):
        m=n-1; A=set(range(1,n,2))
        dl,b0,r=run(n,A); print('n=%d  odd k at full speed, even k constant: best delta = %s   (all curves of speed |slope| only: %.4f)'%(n,None if dl is None else '%.5f'%dl,b0),flush=True)
