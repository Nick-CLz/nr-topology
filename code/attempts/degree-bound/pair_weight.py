# Local (r -> s) form of the pair test with a free weight exponent p: a_k = dlog f_k/dlog r in [k, 2m-k].
# Need p with  B_j - 2 p A_j > 0  for j = 1..floor(n/2),  A_j = sum c_k a_k cos(k theta_j), B_j = sum c_k a_k^2 cos(k theta_j), theta_j = 2 pi j/n.
import numpy as np, itertools, sys
rng=np.random.default_rng(1)
def gap(a,C):      # a (N,m): returns (upper bound for p) - (lower bound for p); infeasible iff <= 0
    A=a@C; B=(a*a)@C
    with np.errstate(divide='ignore',invalid='ignore'): q=B/(2*A)
    lo=np.where(A<0,q,-np.inf).max(1); hi=np.where(A>0,q,np.inf).min(1)
    return hi-lo,lo,hi
for n in range(3,16):
    m=n-1; k=np.arange(1,n); c=1-k/n; J=np.arange(1,n//2+1); C=(c[:,None]*np.cos(2*np.pi*np.outer(k,J)/n))
    lo_,hi_=k.astype(float),(2*m-k).astype(float); best=(9e9,None)
    # vertices (or random vertices) first
    if m<=12: V=np.array(list(itertools.product([0,1],repeat=m)),float)
    else: V=(rng.random((200000,m))<.5).astype(float)
    a=lo_+V*(hi_-lo_); g,_,_=gap(a,C); i=g.argmin(); best=(g[i],a[i])
    R=lo_+rng.random((200000,m))*(hi_-lo_); g,_,_=gap(R,C); i=g.argmin()
    if g[i]<best[0]: best=(g[i],R[i])
    # local improvement
    for it in range(60):
        x=best[1]+rng.normal(size=(4000,m))*(hi_-lo_)*10**rng.uniform(-3,-.3,(4000,1)); x=np.clip(x,lo_,hi_); g,_,_=gap(x,C); i=g.argmin()
        if g[i]<best[0]: best=(g[i],x[i])
    g,l,h=gap(best[1][None],C); print(n,'smallest interval length for p: %.4f'%g[0],' p in (%.3f, %.3f)'%(l[0],h[0]),' a =',np.round(best[1],2),flush=True)
