import sys; sys.path.insert(0,'.')
import numpy as np
from lib import Sys
from scipy.integrate import quad
# check closed form of K against quadrature
S=Sys(9)
for (C1,C2) in ((3.7,0.3),(1.5,0.01),(4,1.9)):
    K=S.K(C1,C2)
    Kq=[quad(lambda t:S.kappa(np.exp(t))[k],np.log(C2),np.log(C1),epsabs=1e-12)[0] for k in range(10)]
    print(np.abs(K-np.array(Kq)).max())
# Lemma 9.3 and Corollary 9.4, and KLbounds, sup of ratios
for m in (4,5,6,7,8,9,10,15,30,60):
    S=Sys(m)
    odd=(m-S.k)%2==1
    w1=[1e9,-1e9]; w2=[1e9,-1e9]; w3=[1e9,-1e9]; r=-1; r2=-1
    for C in np.concatenate([np.exp(np.linspace(np.log(1e-4),np.log(2),1500)),[2.0]]):
        d=S.beta(C)-S.kappa(C)
        w1[0]=min(w1[0],d[odd].min()); w1[1]=max(w1[1],d[odd].max())
        ev=~odd
        w2[0]=min(w2[0],d[ev].min()); w2[1]=max(w2[1],d[ev].max())
        r=max(r,(S.kappa(C)[:-1]/(S.d[:-1]/2)).max())
    for C in np.linspace(2,4,1500):
        b=S.beta(C)[:-1];k=S.kappa(C)[:-1]
        q=(b/k-1)*(2*m-3)
        w3[0]=min(w3[0],q.min()); w3[1]=max(w3[1],q.max())
        r2=max(r2,(k/(S.d[:-1]*C/(C+2))).max())
    print('m=%d odd: %.4f..%.4f (need 0..1) even: %.4f..%.4f (need +-1/3) C in[2,4]: (beta/kappa-1)(2m-3) in %.4f..%.4f (need 0..1); kappa/(d/2)<=%.6f, kappa(C+2)/(dC)<=%.6f'%(m,*w1,*w2,*w3,r,r2))
