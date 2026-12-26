# direct high-precision test of the final inequality  V_0 >= cosh(mD)-cosh(L_0)+F_n(theta)  (all n, y1>y2>=0, theta)
# i.e. S(theta)=sum_{|k|<=m} c_k (cosh L_k -1) e^{ik theta} >= 0 ; also the coefficients a_j>=0 of the Newton form
import numpy as np, sys
from mpmath import mp, mpf, log, exp, binomial, cosh, cos, pi
mp.dps=50
def logh(m,y):
    out=[]
    for k in range(m+1):
        s=mpf(0)
        for b in range(m-k+1): s+=binomial(m,b)*binomial(m,b+k)*exp((2*b+k-m)*y)
        out.append(log(s))
    return out
worst=None;cnt=0;amin=None
for n in (3,4,5,6,8,11,16,25,40):
    m=n-1
    ys=[mpf(v) for v in ('0','0.02','0.1','0.3','0.7','1.2','2','3','5')]
    LH={y:logh(m,y) for y in ys}
    extra=[mpf(v) for v in ('0.001','0.5','3')]
    for y2 in ys:
        for y1 in [y for y in ys if y>y2]+[y2+d for d in extra]:
            h1=LH.get(y1) or logh(m,y1)
            L=[p-q for p,q in zip(h1,LH[y2])]
            phi=[cosh(v)-1 for v in L]
            # Newton divided differences at nodes nu_i=(m-i)^2
            nodes=[(m-i)**2 for i in range(m+1)]; dd=[phi[m-i] for i in range(m+1)]
            a=[dd[0]]
            tab=dd[:]
            for j in range(1,m+1):
                tab=[(tab[i+1]-tab[i])/(nodes[i+j]-nodes[i]) for i in range(len(tab)-1)]
                a.append((-1)**j*tab[0]*mpf(m*m)**j/phi[0])
            am=min(a[1:]); amin=am if amin is None else min(amin,am)
            for t in range(0,121):
                th=pi*t/120
                S=phi[0]+2*sum((1-mpf(k)/n)*phi[k]*cos(k*th) for k in range(1,m+1))
                r=S/phi[0]; cnt+=1
                if worst is None or r<worst[0]: worst=(r,n,y1,y2,t)
print('S(theta)/(cosh L_0-1): min over',cnt,'points =',[mp.nstr(v,6) if not isinstance(v,int) else v for v in worst])
print('smallest scaled Newton coefficient (-1)^j phi[nu_0..nu_j] m^(2j)/phi(0):',mp.nstr(amin,5))
