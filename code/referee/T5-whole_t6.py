# Theorem 9.1 numerically, all n from 3 on; also refined numbers for n=6,7,8
import numpy as np
from math import factorial
def gs(m,C):
    out=[]
    for k in range(m+1):
        s=0.0
        for l in range((m-k)//2+1):
            s+=factorial(m)//(factorial(l)*factorial(l+k)*factorial(m-2*l-k))*C**(m-2*l-k)
        out.append(s)
    return np.array(out)
th=np.linspace(0,np.pi,361)
for n in list(range(3,16))+[20,30,45]:
    m=n-1
    ks=np.arange(1,m+1); cosm=np.cos(np.outer(th,ks)); c=1-ks/n
    best=(9e9,)
    grid=np.exp(np.linspace(np.log(1e-3),np.log(60),70))
    G=[gs(m,C) for C in grid]
    for i,C1 in enumerate(grid):
        for j in range(i):
            C2=grid[j]; tau=np.log(C1/C2)
            L=np.log(G[i][1:]/G[j][1:])
            # normalized by cosh(m tau)
            e=np.exp(-m*tau)
            num=(1+e*e)/2+2*cosm@(c*(np.exp(L-m*tau)+np.exp(-L-m*tau))/2)
            den=(1+e*e)/2-e
            v=num.min()
            r=(num/((1+e*e)/2)).min()
            if r<best[0]: best=(r,C1,C2,th[num.argmin()])
    # small increments
    for C in np.concatenate([np.linspace(0.05,4,80),[6,10,30]]):
        for d in [0.02,0.1,0.3]:
            tau=d; C1=C*np.exp(d)
            L=np.log(gs(m,C1)[1:]/gs(m,C)[1:])
            num=np.cosh(m*tau)+2*cosm@(c*np.cosh(L))
            r=(num/np.cosh(m*tau)).min()
            if r<best[0]: best=(r,C1,C,th[num.argmin()])
    print(n,[float(np.round(x,6)) for x in best])
