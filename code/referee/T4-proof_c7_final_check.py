import sys
sys.path.insert(0,'code/referee/T4-proof_*')
import numpy as np
from lib import Sys
rng=np.random.default_rng(7)
l2=np.log(2); w1=w2=w3=-1; w4=-1
for m in list(range(8,41,1)):
    S=Sys(m); rho=0.5*1.5**(1+S.q); br=(2*m-1)/(m+1)*rho**m+.25+m*2.0**(-m-1)
    for t in range(60):
        lc2=l2-rng.choice([rng.exponential(.02),rng.exponential(1),rng.exponential(4)]); lc1=2*l2+rng.choice([0,rng.exponential(.1),rng.exponential(3)])
        L=S.L(np.exp(lc1),np.exp(lc2)); tau=lc1-lc2; M=m*tau
        x=np.exp(L-M)
        w1=max(w1,(x[1:]/np.minimum(rho**m,2.0**-S.k[1:])).max())
        q=(S.c[1:]*(x+np.exp(-L-M))[1:]).sum()
        w2=max(w2,q/br); w3=max(w3,q)
    # case C1<=4 random
    for t in range(60):
        lc2=l2-rng.choice([rng.exponential(.02),rng.exponential(1),rng.exponential(3)]); lc1=lc2+(2*l2-lc2)*rng.random()**rng.choice([1,3])
        C1,C2=np.exp(lc1),np.exp(lc2);tau=lc1-lc2;M=m*tau
        if M>300 or M<1e-3: continue
        K0=m*np.log((C1+2)/(C2+2));E=tau-K0/m;K=S.K(C1,C2);L=S.L(C1,C2)
        lhs=2*(S.c[1:m]*np.abs(2*np.sinh((L+K)/2)*np.sinh((L-K)/2))[1:m]).sum()
        w4=max(w4,lhs/(m*2*np.sinh(K0+E/2)*np.sinh(E/2)))
        assert m*2*np.sinh(K0+E/2)*np.sinh(E/2)<=2*np.sinh((M+K0)/2)*np.sinh((M-K0)/2)*(1+1e-9)
        assert (np.abs(L-K)[:m]<=E*(1+1e-7)+1e-11).all() and (K<=K0*(1+1e-7)).all()
print('case C1>=4: max e^(L-M)/min(rho^m,2^-k)=%.4f, max (2 sum c cosh L e^-M)/bracket=%.4f, max value %.4f (<1/2)'%(w1,w2,w3))
print('case C1<=4: max 2 sum c|cosh L-cosh K| / [m(cosh(K0+E)-cosh K0)] = %.4f (<1)'%w4)
