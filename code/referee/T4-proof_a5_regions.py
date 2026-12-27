import sys
sys.path.insert(0,'code/referee/T4-proof_*')
import numpy as np
from lib import Sys
def shc(x): return 2*np.sinh(x/2)**2
def Fej(n,th):
    s=np.sin(th/2)
    with np.errstate(divide='ignore',invalid='ignore'):
        v=(np.sin(n*th/2)/s)**2/n
    return np.where(np.abs(s)<1e-12,float(n),v)
l2=np.log(2)
for m in (8,9,10,15,30):
    S=Sys(m); n=m+1
    TH=np.unique(np.concatenate([np.linspace(0,np.pi,12*n+1),2*np.pi*np.arange(1,n//2+1)/n]))
    cosm=np.cos(np.outer(TH,np.arange(1,m+1)))
    F=Fej(n,TH)
    # region I : C2<2, C1<=4
    b=(9,None); bN=(9,None)
    lc2s=np.concatenate([np.linspace(l2-1e-9,l2-1.5,25),np.linspace(l2-1.6,l2-9,20)])
    for lc2 in lc2s:
        L2=S.logg(np.exp(lc2)); K2=S.Kprim(np.exp(lc2),None) if False else S.Kprim(0,np.exp(lc2)) if False else None
        for lc1 in lc2+np.geomspace(1e-4,2*l2-lc2,30):
            lc1=min(lc1,2*l2)
            M=m*(lc1-lc2); den=shc(M)
            L=S.logg(np.exp(lc1))-L2
            v=F/den+1+2*(cosm@(shc(L)[1:]/den*S.c[1:]))
            i=v.argmin()
            if v[i]<b[0]: b=(v[i],(np.exp(lc1),np.exp(lc2),TH[i]*n/2/np.pi))
            K=S.K(np.exp(lc1),np.exp(lc2))
            Nn=(shc(K[0])+2*(cosm@(shc(K)[1:]*S.c[1:])))/shc(K[0])   # (N-F_n)/(cosh K0-1)
            i=Nn.argmin()
            if Nn[i]<bN[0]: bN=(Nn[i],(np.exp(lc1),np.exp(lc2),TH[i]*n/2/np.pi))
    # region II: C2<2, C1>=4 : 2 sum c_k cosh L_k / (exp(m tau)/2)  versus 0.92
    b2=(-1,None); b3=(9,None); bd=(-1,None)
    rho=0.5*1.5**(1+S.q)
    for lc2 in np.concatenate([np.linspace(l2-1e-9,l2-1.5,25),np.linspace(l2-1.6,l2-9,15)]):
        L2=S.logg(np.exp(lc2))
        for lc1 in 2*l2+np.concatenate([[0],np.geomspace(1e-3,12,25)]):
            L=S.logg(np.exp(lc1))-L2; M=m*(lc1-lc2)
            x=(S.c[1:]*(np.exp(L-M)+np.exp(-L-M))[1:]).sum()*2   # 2 sum c cosh L / (e^M/2)
            if x>b2[0]: b2=(x,(np.exp(lc1),np.exp(lc2)))
            v=1+2*(cosm@(S.c[1:]*(np.exp(L-M)+np.exp(-L-M))[1:]))/(1+np.exp(-2*M))
            i=v.argmin()
            if v[i]<b3[0]: b3=(v[i],(np.exp(lc1),np.exp(lc2),TH[i]*n/2/np.pi))
            # bound for L_k
            bnd=np.where(S.k>=m/2,4/9,1.0)*rho**m
            r=(np.exp(L-M)/bnd)[:m].max()
            if r>bd[0]: bd=(r,(np.exp(lc1),np.exp(lc2)))
    paper=m*2.0**-m+31/36*m*rho**m
    print('m=%2d I: min V/(cosh M-1)=%.4f at %s; min (N-F)/(coshK0-1)=%.4f at %s'%(m,b[0],np.round(b[1],4),bN[0],np.round(bN[1],4)))
    print('      II: max 2sum c cosh L/(e^M/2)=%.4f at %s (paper bound %.4f <0.92); min V/coshM=%.4f; max e^(L-M)/bound=%.4f'%(b2[0],np.round(b2[1],4),paper,b3[0],bd[0]))
