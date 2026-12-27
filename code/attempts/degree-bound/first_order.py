# Mirror-symmetric first-order problem.  Classes c = 0 (one point), 1..(pairs), n/2 (one point, n even).  Order of the classes by level, gaps D_l >= 0.
# For k = 1..n/2: P_k (N_k) = sum of the positive (negative) parts of D_l Lam_l(k), Lam_l(k) = sum over the l highest classes of mu_c cos(2 pi c k/n).
# Slopes in [sig,2m-sig], sig = 2k(n-k)/n, can balance the sum iff sig P <= (2m-sig) N and sig N <= (2m-sig) P.   LP for every order; usage: first_order.py n part parts
import numpy as np, sys, time, itertools
from scipy.optimize import linprog
n,part,parts=map(int,sys.argv[1:4]); m=n-1; t0=time.time(); h=n//2; cl=list(range(h+1)); mu=np.array([1 if c==0 or 2*c==n else 2 for c in cl]); K=np.arange(1,h+1); sig=2*K*(n-K)/n; hi=2*m-sig
W=mu[:,None]*np.cos(2*np.pi*np.outer(cl,K)/n); best=(-9,)
cnt=0
for i,o in enumerate(itertools.permutations(cl)):
    if i%parts!=part: continue
    cnt+=1; L=np.cumsum(W[list(o)],0)[:-1]; L[abs(L)<1e-12]=0; P=np.maximum(L,0).T; N=np.maximum(-L,0).T      # (h, classes-1)
    A=np.r_[-(hi[:,None]*N-sig[:,None]*P)/m,-(hi[:,None]*P-sig[:,None]*N)/m]; q=A.shape[1]
    r=linprog(np.r_[np.zeros(q),-1],A_ub=np.c_[A,np.ones(2*h)],b_ub=np.zeros(2*h),A_eq=np.r_[np.ones(q),0][None],b_eq=[1],bounds=[(0,None)]*q+[(None,None)],method='highs')
    if r.status==0 and -r.fun>best[0]+1e-12: best=(-r.fun,o,r.x[:-1])
print(f'n={n} part {part}: {cnt} orders, best margin {best[0]:.5f} order {best[1]} gaps {np.round(best[2],4)}  {time.time()-t0:.0f}s',flush=True)
