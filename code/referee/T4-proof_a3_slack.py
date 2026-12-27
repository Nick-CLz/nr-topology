import sys
sys.path.insert(0,'code/referee/T4-proof_*')
import numpy as np
from lib import Sys
from scipy.optimize import minimize
rng=np.random.default_rng(1)

def shc(x):  # (cosh x -1)
    return 2*np.sinh(x/2)**2
def quantities(S,lc1,lc2):
    """returns dict with ratio of rhs/lhs of (eq:slack) minus 1's, scaled safely"""
    m=S.m; C1,C2=np.exp(lc1),np.exp(lc2); tau=lc1-lc2; M=m*tau
    K=S.K(C1,C2); L=S.L(C1,C2)
    c=S.c
    # scale by cosh M -1 ; use exp to avoid overflow
    sc=lambda x: np.exp(np.logaddexp(x,-x)-np.logaddexp(M,-M)) # cosh x/cosh M
    # difference cosh L - cosh K = 2 sinh((L+K)/2) sinh((L-K)/2)
    if M<300:
        den=shc(M)
        rhs=shc(K[0])+2*(c[1:m]*np.abs(2*np.sinh((L+K)/2)*np.sinh((L-K)/2))[1:m]).sum()
        r=rhs/den
    else:
        r=(np.exp(K[0]-M)+2*(c[1:m]*np.abs(np.exp(L-M)-np.exp(K-M))[1:m]).sum())
    t1=min(lc1,np.log(2))-lc2; t2=tau-t1
    Kb=S.d*(t1/2+0.6*t2); e=S.eps*t1+0.6*S.q*S.d*t2
    r2=(Kb[0]**2+2*(c[1:m]*e[1:m]*(2*Kb[1:m]+e[1:m])).sum())/(m*tau)**2
    ok=[ (K<=Kb+1e-9*(1+Kb)).all(), (np.abs(L-K)<=e+1e-9*(1+Kb))[:m].all(), (K<=0.6*M+1e-9).all(), (L[:m]<=0.7*M+1e-9).all() ]
    return r,r2,ok
for m in (8,9,10,11,12,15,30):
    S=Sys(m)
    best=(-1,None); best2=(-1,None); allok=True
    # grid
    l2=np.log(2)
    pts=[]
    for lc2 in np.concatenate([np.linspace(l2-1e-6,l2-1,60),np.linspace(l2-1,l2-12,60)]):
        for lc1 in np.concatenate([lc2+np.geomspace(1e-5,2*l2-lc2,60)]):
            if lc1>2*l2+1e-12: continue
            r,r2,ok=quantities(S,min(lc1,2*l2),lc2)
            allok&=all(ok)
            if r>best[0]: best=(r,(np.exp(lc1),np.exp(lc2)))
            if r2>best2[0]: best2=(r2,(np.exp(lc1),np.exp(lc2)))
    print('m=%2d KLbounds & K<=.6M, L<=.7M ok: %s | max RHS/LHS of (slack) = %.5f at C1=%.4g C2=%.4g | max RHS/LHS of (slack2) = %.5f at C1=%.4g C2=%.4g'%(m,allok,best[0],*best[1],best2[0],*best2[1]))
