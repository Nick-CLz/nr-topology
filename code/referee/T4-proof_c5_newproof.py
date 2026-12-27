import sys
sys.path.insert(0,'code/referee/T4-proof_*')
import numpy as np
from lib import Sys
from fractions import Fraction as F
l2=np.log(2)
def dcosh(K,E): # cosh(K+E)-cosh K
    return 2*np.sinh(K+E/2)*np.sinh(E/2)
for m in (6,7,8,9,10,15,30,60):
    S=Sys(m); r=[-1]*5
    for lc2 in np.concatenate([np.linspace(l2-1e-7,l2-2,30),np.linspace(l2-2.1,l2-9,20)]):
        for lc1 in np.concatenate([lc2+np.geomspace(1e-3,2*l2-lc2,40),[2*l2]]):
            lc1=min(lc1,2*l2);C1,C2=np.exp(lc1),np.exp(lc2);tau=lc1-lc2;M=m*tau
            K=S.K(C1,C2);L=S.L(C1,C2); K0=m*np.log((C1+2)/(C2+2)); E=tau-K0/m
            if M>300: continue
            r[0]=max(r[0],abs(K[0]-K0)/K0)
            r[1]=max(r[1],((np.abs(L-K)[1:m]-1e-11)/E).max())
            d=np.abs(2*np.sinh((L+K)/2)*np.sinh((L-K)/2))[1:m]
            r[2]=max(r[2],(d/dcosh(K0,E)).max())
            den=2*np.sinh((M+K0)/2)*np.sinh((M-K0)/2)   # cosh M - cosh K0
            r[3]=max(r[3],m*dcosh(K0,E)/den)
            r[4]=max(r[4],2*(S.c[1:m]*d).sum()/den)
    print('m=%2d K0 err %.1e |L-K|/E<=%.5f  |coshL-coshK|/(cosh(K0+E)-coshK0)<=%.5f  m(...)/(coshM-coshK0)<=%.5f  final ratio<=%.4f'%(m,*r))
# second case
rho=lambda m:0.5*1.5**(1+1/(2*m-3))
for m in (8,9,10,15,30):
    print('m=%d bracket=%.4f (<1/2)'%(m,(2*m-1)/(m+1)*rho(m)**m+.25+m*2.0**(-m-1)), ' with (4/3)(3/4)^m: %.4f'%((2*m-1)/(m+1)*4/3*.75**m+.25+m*2.0**(-m-1)))
# exact at m=8 with 0.774
b=F(15,9)*F(774,1000)**8+F(1,4)+F(8,512); print('exact m=8:',float(b),b<F(49,100))
b=F(15,9)*F(4,3)*F(3,4)**8+F(1,4)+F(8,512); print('exact m=8 alt:',float(b),b<F(49,100))
# monotone decrease of bracket for m>=8: ratio of (2m-1)/(m+1) x^m
print(all(F((2*m+1)*(m+1),(m+2)*(2*m-1))*F(774,1000)<1 for m in range(8,1000)))
# true value of the second-case quantity for comparison
for m in (8,9,10,15):
    S=Sys(m);L=S.L(4.0,2.0);M=m*l2
    q=(S.c[1:]*(np.exp(L-M))[1:]);bd=np.minimum(2.0**-S.k[1:],rho(m)**m)
    assert (np.exp(L-M)[1:]<=bd*(1+1e-12)).all()
    print(m,'true sum c e^(L-M)=%.4f'%q.sum())
