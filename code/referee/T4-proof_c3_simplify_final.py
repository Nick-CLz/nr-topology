import sys
sys.path.insert(0,'code/referee/T4-proof_*')
import numpy as np
from lib import Sys
l2=np.log(2)
for m in (6,7,8,9,10,11,15,30,60):
    S=Sys(m); r1=r2=r3=r4=-1; r5=-1; w=None
    for lc2 in np.concatenate([np.linspace(l2-1e-7,l2-2,40),np.linspace(l2-2.1,l2-12,30)]):
        for lc1 in np.concatenate([lc2+np.geomspace(1e-4,2*l2-lc2,50),[2*l2]]):
            lc1=min(lc1,2*l2); C1,C2=np.exp(lc1),np.exp(lc2); tau=lc1-lc2; M=m*tau
            a=np.log((C1+2)/(C2+2)); E=tau-a
            K=S.K(C1,C2);L=S.L(C1,C2)
            tol=1e-10
            r1=max(r1,((np.abs(L-K)[:m]-tol)/E).max())         # claim 2
            r2=max(r2,(K/(m*a)).max())                        # claim 1
            r3=max(r3,(L[:m]/M).max())                        # claim 3
            lhs=(m*a)**2+2*(S.c[1:m]*np.abs(L**2-K**2)[1:m]).sum()
            r4=max(r4,lhs/M**2)
            bound=(m*a)**2+m*E*(2*m*a+E)
            r5=max(r5,bound/M**2)
    print('m=%2d max|L-K|/E=%.5f  max K_k/(m a)=%.6f  max L_k/M=%.4f (<=%.4f)  max true ratio (sq.)=%.4f  max bound/M^2=%.5f'%(m,r1,r2,r3,0.6+0.4/m,r4,r5))
