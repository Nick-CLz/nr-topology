# Lemma 7.6: coefficient of w^k, ODE, recursion, positivity of the denominator, membership in the cone; exact arithmetic
from fractions import Fraction as F
from math import factorial as f, comb
import sympy as sp
C=sp.symbols('C')
def gam(m,k,l): return F(f(m),f(l)*f(l+k)*f(m-2*l-k))
def gpoly(m,k):
    """coefficients list q_j of C^j, from the multinomial formula of the paper"""
    q=[F(0)]*(m+3)
    for l in range(0,(m-k)//2+1): q[m-2*l-k]+=gam(m,k,l)
    return q
def gdirect(m):
    """expand (C+w+1/w)^m from scratch: dict k-> coefficient list in C"""
    cur={0:[1]}
    for _ in range(m):
        nxt={}
        for k,p in cur.items():
            for dk in (1,-1):
                t=nxt.setdefault(k+dk,[]); 
                while len(t)<len(p): t.append(0)
                for i,c in enumerate(p): t[i]+=c
            t=nxt.setdefault(k,[])
            while len(t)<len(p)+1: t.append(0)
            for i,c in enumerate(p): t[i+1]+=c
        cur=nxt
    return cur
def strip(p):
    p=list(p)
    while p and p[-1]==0: p.pop()
    return p
M=31
for m in range(0,M):
    G=gdirect(m)
    for k in range(m+1):
        assert strip(G[k])==strip(gpoly(m,k)) and G[k]==G[-k]
        q=gpoly(m,k)+[F(0)]*3
        # ODE coefficientwise: j^2-2mj+m^2-k^2 ...
        for j in range(0,m+3):
            lhs=q[j]*(j*(j-1)+(1-2*m)*j+m*m-k*k)-4*(j+1)*(j+2)*q[j+2]
            assert lhs==0
            assert 4*(j+1)*(j+2)*q[j+2]==((m-j)**2-k*k)*q[j]
        for l in range(1,(m-k)//2+1):
            j=m-2*l-k
            assert (m-j)**2-k*k==4*l*(l+k)
            assert gam(m,k,l-1)/gam(m,k,l)==F(l*(l+k),(j+1)*(j+2))
print("coefficients and ODE ok for m <",M)
def ev(p,c):
    r=F(0)
    for a in reversed(p): r=r*c+a
    return r
def der(p): return [i*p[i] for i in range(1,len(p))]
def beta(m,k,c):
    q=gpoly(m,k); return c*ev(der(q),c)/ev(q,c)
def P(m,j,k):
    r=1
    for i in range(j): r*=((m-i)**2-k*k)
    return r
def coeffs(m,phi):
    a=[]
    for j in range(m+1):
        k=m-j
        a.append((F(phi[k])-sum(a[i]*P(m,i,k) for i in range(j)))/P(m,j,k))
    return a
Cs=[F(1,100),F(1,2),F(1),F(3,2),F(199,100),F(2),F(2001,1000),F(9,4),F(3),F(5),F(20),F(10**6)]
neg={}
for c in Cs:
    for m in range(0,M-1):
        b=[beta(m,k,c) for k in range(m+1)]; b1=[beta(m+1,k,c) for k in range(m+2)]
        assert b1[m+1]==0
        for k in range(m+1):
            d=2*m+1-(1-4/c**2)*b[k]
            assert d>0 and b1[k]==((m+1)**2-k*k)/d
        a=coeffs(m,b)
        if c>=2:
            assert all(x>=0 for x in a),(c,m)
            if m>=1: assert a[0]==0 and (all(x>0 for x in a[1:]) or c==2)
        else:
            if any(x<0 for x in a): neg.setdefault(c,m)
    if c==2:
        print("C=2: beta_{m,k} for m=4:",[str(beta(4,k,c)) for k in range(5)],"; a:",[str(x) for x in coeffs(4,[beta(4,k,c) for k in range(5)])])
print("recursion ok; cone membership ok for all C>=2 tested, m <",M-1)
print("first m where membership FAILS for C<2:",{str(k):v for k,v in neg.items()})
