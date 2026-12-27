import sys
sys.path.insert(0,'code/referee/T4-proof_*')
import numpy as np
from lib import Sys
from scipy.optimize import minimize
def shc(x): return 2*np.sinh(x/2)**2
def Fej(n,th):
    s=np.sin(th/2)
    with np.errstate(divide='ignore',invalid='ignore'):
        v=(np.sin(n*th/2)/s)**2/n
    return np.where(np.abs(s)<1e-12,float(n),v)
def normV(S,lc1,lc2,TH,cosm):
    m=S.m; tau=lc1-lc2; M=m*tau
    L=S.L(np.exp(lc1),np.exp(lc2))
    if M<300:
        den=shc(M)
        a=shc(L)[1:]/den*S.c[1:]
        return Fej(m+1,TH)/den+1+2*(cosm@a)
    else:
        a=np.exp(L-M)[1:]*S.c[1:]
        return 1+2*(cosm@a)
def run(m,verbose=True):
    S=Sys(m); n=m+1
    TH=np.unique(np.concatenate([np.linspace(0,np.pi,40*n+1),2*np.pi*np.arange(1,n//2+1)/n]))
    cosm=np.cos(np.outer(TH,np.arange(1,m+1)))
    best=(9,None)
    l2=np.log(2)
    for lc2 in np.concatenate([np.linspace(l2+6,l2-3,80),np.linspace(l2-3,l2-14,30)]):
        for dt in np.geomspace(1e-4,14,70):
            v=normV(S,lc2+dt,lc2,TH,cosm)
            i=v.argmin()
            if v[i]<best[0]: best=(v[i],(lc2+dt,lc2,TH[i]))
    # refine
    f=lambda p:(lambda th: normV(S,p[0]+np.exp(p[1]),p[0],np.array([th]),np.cos(np.outer([th],np.arange(1,m+1))))[0])(p[2])
    p0=np.array([best[1][1],np.log(best[1][0]-best[1][1]),best[1][2]])
    r=minimize(f,p0,method='Nelder-Mead',options=dict(xatol=1e-9,fatol=1e-13,maxiter=6000,maxfev=6000))
    C2=np.exp(r.x[0]);C1=C2*np.exp(np.exp(r.x[1]))
    return min(best[0],r.fun),(C1,C2,r.x[2]),best
for m in (3,4,5,6,7,8,9,10,15,30):
    v,p,b=run(m)
    print('m=%2d min V/(cosh(m tau)-1) = %.6f at C1=%.5g C2=%.5g theta=%.5f (theta n/2pi=%.4f)  grid min %.6f'%(m,v,*p,p[2]*(m+1)/2/np.pi,b[0]))
