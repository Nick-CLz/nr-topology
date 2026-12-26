# T_N^{lam}(theta) = sum_{|k|<=N} (lam+1)_{N-|k|}/(N-|k|)! * (lam)_{N+|k|}/(N+|k|)! e^{ik theta},  lam=j+1, N=m-j.
# With x=cos(theta/2): even polynomial in x of degree 2N.  Try T = sum_i beta_i [C_i^{(l')}(x)]^2  (basis A)
# or T = sum_i beta_i (1-x^2)^i [C_{N-i}^{(l'+i)}(x)]^2 (basis B); look for l' with all beta_i>=0. Exact rationals.
from fractions import Fraction as F
import sys
def rf(a,n):
    r=F(1)
    for i in range(n): r*=a+i
    return r
def fact(n):
    r=1
    for i in range(2,n+1): r*=i
    return r
def padd(a,b,c=1):
    n=max(len(a),len(b)); r=[F(0)]*n
    for i,v in enumerate(a): r[i]+=v
    for i,v in enumerate(b): r[i]+=c*v
    return r
def pmul(a,b):
    r=[F(0)]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        if u:
            for k,v in enumerate(b): r[i+k]+=u*v
    return r
def cheb(k):   # T_{2k}(x) as polynomial in z=x^2 : cos(k theta) with cos theta = 2z-1
    a=[F(1)]; b=[F(-1),F(2)]
    if k==0: return a
    for _ in range(k-1): a,b=b,padd(pmul([F(-2),F(4)],b),a,-1)
    return b
def T(N,lam):
    r=[F(0)]
    for k in range(N+1):
        c=rf(F(lam)+1,N-k)/fact(N-k)*rf(F(lam),N+k)/fact(N+k)*(1 if k==0 else 2)
        r=padd(r,cheb(k),c)
    return r+[F(0)]*(N+1-len(r))
def geg2(i,l):  # [C_i^{(l)}(x)]^2 as polynomial in z=x^2
    l=F(l); c=[F(0)]*(i+1)
    for s in range(i//2+1): c[i-2*s]=(-1)**s*rf(l,i-s)/(fact(s)*fact(i-2*s))*2**(i-2*s)
    q=pmul(c,c); return q[0::2]
def solveA(t,N,l):
    t=t[:]; b=[F(0)]*(N+1)
    for i in range(N,-1,-1):
        g=geg2(i,l); b[i]=t[i]/g[i]
        for s,v in enumerate(g): t[s]-=b[i]*v
    return b
def solveB(t,N,l):
    # basis (1-z)^i geg2(N-i, l+i): full degree N each -> linear solve
    cols=[]
    for i in range(N+1):
        p=geg2(N-i,F(l)+i)
        for _ in range(i): p=pmul(p,[F(1),F(-1)])
        cols.append(p+[F(0)]*(N+1-len(p)))
    A=[[cols[c][r] for c in range(N+1)]+[t[r]] for r in range(N+1)]
    n=N+1
    for c in range(n):
        p=next((r for r in range(c,n) if A[r][c]!=0),None)
        if p is None: return None
        A[c],A[p]=A[p],A[c]; pv=A[c][c]; A[c]=[v/pv for v in A[c]]
        for r in range(n):
            if r!=c and A[r][c]!=0:
                f=A[r][c]; A[r]=[u-f*v for u,v in zip(A[r],A[c])]
    return [A[r][n] for r in range(n)]
cands={'(lam+1)/2':lambda l:F(l+1)/2,'lam/2':lambda l:F(l)/2,'lam':lambda l:F(l),'lam/2+1':lambda l:F(l)/2+1,'lam+1':lambda l:F(l+1),'lam+1/2':lambda l:F(2*l+1)/2,'(lam+1/2)/2':lambda l:F(2*l+1)/4,'1':lambda l:F(1),'1/2':lambda l:F(1,2)}
for name,f in cands.items():
    for typ,sv in (('A',solveA),('B',solveB)):
        bad=[];
        for N in range(1,9):
            for lam in range(1,9):
                b=sv(T(N,lam),N,f(lam))
                if b is None: bad.append((N,lam,'sing')); continue
                if min(b)<0: bad.append((N,lam))
        print(name,typ,'failures',len(bad),'of 64; first',bad[:8])
