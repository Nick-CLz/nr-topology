# P_j(theta) = sum_{|k|<=m} (n-|k|) (m^2-k^2)^j e^{ik theta},  n=m+1.   Is it >= 0 for all j>=1, m>=2 ?
import numpy as np
worst={}
bad=[]
for m in list(range(1,41))+[50,64,80,100,150,200,300,500,1000]:
    n=m+1
    k=np.arange(0,m+1)
    N=max(4000,40*m)
    th=np.linspace(0,np.pi,N+1)
    C=np.cos(np.outer(th,k)) if m<=300 else None
    for j in [1,2,3,4,5,6,7,8,10,12,16,20,30,40,60,100,200,400,1000,3000]:
        c=(n-k)*(1-(k/m)**2)**j; c=c.astype(float); w=c.copy(); w[1:]*=2
        if C is not None: P=C@w
        else:
            P=np.array([np.dot(np.cos(t*k),w) for t in th[::4]])
        mn=P.min()/n; i=P.argmin()
        t=(th if C is not None else th[::4])[i]
        # normalised value: P * (1+ (m theta)^2)... print the minimum relative to n
        worst.setdefault(j,[]).append((mn,m,t))
        if mn<0: bad.append((m,j,mn,t))
print("negatives:",len(bad)); print(bad[:60])
for j in sorted(worst):
    print(j, min(worst[j]))
