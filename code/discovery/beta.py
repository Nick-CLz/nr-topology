import sys
sys.argv=['x']
exec(open('sos.py').read().split("cands=")[0])
def fac(q):
    q=F(q); s=''
    def pf(n):
        d={};p=2;n=abs(n)
        while p*p<=n:
            while n%p==0: d[p]=d.get(p,0)+1; n//=p
            p+=1
        if n>1: d[n]=d.get(n,0)+1
        return '*'.join('%d^%d'%(p,e) if e>1 else str(p) for p,e in d.items()) or '1'
    if q==0: return '0'
    return ('-' if q<0 else '')+pf(q.numerator)+('/'+pf(q.denominator) if q.denominator!=1 else '')
for typ,sv in (('A',solveA),('B',solveB)):
    print('=== basis',typ)
    for lam in (1,2,3,4,5):
        for N in range(1,7):
            b=sv(T(N,lam),N,F(lam+1)/2)
            print('lam',lam,'N',N,[fac(v) for v in b])
# larger sweep of nonnegativity for basis A and B
import time
t=time.time(); bad=[];cnt=0
for N in range(1,19):
    for lam in list(range(1,13))+[20,50]:
        for typ,sv in (('A',solveA),('B',solveB)):
            if typ=='B' and N>12: continue
            b=sv(T(N,lam),N,F(lam+1)/2); cnt+=1
            if min(b)<0: bad.append((typ,N,lam))
print('sweep',cnt,'bad',bad[:10],'time',time.time()-t)
