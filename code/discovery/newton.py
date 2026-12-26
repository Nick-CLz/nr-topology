import sys
from mpmath import mp, mpf, log, exp, binomial, cosh, nstr
mp.dps=int(sys.argv[1]); ns=[int(v) for v in sys.argv[2].split(',')]
def logh(m,y):
    e=exp(y); out=[]
    for k in range(m+1):
        s=mpf(0); p=e**(k-m); q=e*e
        for b in range(m-k+1):
            s+=binomial(m,b)*binomial(m,b+k)*p; p*=q
        out.append(log(s))
    return out
for n in ns:
    m=n-1; amin=None; neg=0; cnt=0
    for (y2,d) in (('0','0.001'),('0','0.3'),('0','3'),('0.02','0.05'),('0.3','0.01'),('0.7','1'),('1.5','0.2'),('3','0.001'),('3','2'),('6','0.5')):
        y2=mpf(y2); y1=y2+mpf(d)
        L=[p-q for p,q in zip(logh(m,y1),logh(m,y2))]
        phi=[cosh(v)-1 for v in L]
        nodes=[(m-i)**2 for i in range(m+1)]; tab=[phi[m-i] for i in range(m+1)]
        for j in range(1,m+1):
            tab=[(tab[i+1]-tab[i])/(nodes[i+j]-nodes[i]) for i in range(len(tab)-1)]
            a=(-1)**j*tab[0]*mpf(m*m)**j/phi[0]; cnt+=1
            if a<0: neg+=1
            amin=a if amin is None else min(amin,a)
    print('n=%d digits=%d: %d Newton coefficients, negative: %d, smallest (scaled): %s'%(n,mp.dps,cnt,neg,nstr(amin,5)))
