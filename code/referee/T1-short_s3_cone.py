# The cone K_m : exact tests of (eq:cone) and of Lemma 7.5 (i),(ii),(iii).
from fractions import Fraction as F
import random, itertools
random.seed(12345)
def P(m,j,k):
    r=1
    for i in range(j): r*=((m-i)**2-k*k)
    return r
def coeffs(m,phi):
    """coordinates a_0..a_m of phi (list of m+1 values) in the basis P_{m,j}: triangular solve at k=m,m-1,..,0"""
    a=[]
    for j in range(m+1):
        k=m-j
        s=F(phi[k])-sum(a[i]*P(m,i,k) for i in range(j))
        a.append(s/P(m,j,k))
    # check
    for k in range(m+1): assert sum(a[i]*P(m,i,k) for i in range(m+1))==phi[k]
    return a
def divdiff(nodes,vals):
    t=list(map(F,vals)); out=[t[0]]
    n=len(nodes)
    for o in range(1,n):
        t=[(t[i+1]-t[i])/(nodes[i+o]-nodes[i]) for i in range(n-o)]
        out.append(t[0])
    return out
def inK(m,phi): return all(x>=0 for x in coeffs(m,phi))
# (0) a_j = (-1)^j divided difference at m^2,...,(m-j)^2
for m in range(0,13):
    phi=[F(random.randint(-50,50),random.randint(1,9)) for _ in range(m+1)]
    a=coeffs(m,phi); dd=divdiff([(m-i)**2 for i in range(m+1)],[phi[m-i] for i in range(m+1)])
    assert a==[(-1)**j*dd[j] for j in range(m+1)]
# (1) equivalence (eq:cone): for arbitrary phi with a=phi(m), phi1(k)=(phi(k)-a)/(m^2-k^2): coefficients of phi1 in K_{m-1} are a_1..a_m
for m in range(1,13):
    for _ in range(20):
        phi=[F(random.randint(-50,50),random.randint(1,9)) for _ in range(m+1)]
        a=coeffs(m,phi)
        phi1=[(phi[k]-phi[m])/F(m*m-k*k) for k in range(m)]
        assert a[0]==phi[m] and coeffs(m-1,phi1)==a[1:]
print("Newton description and (eq:cone) ok")
# (i) restriction of extreme rays
for m in range(1,41):
    for j in range(m+1):
        assert inK(m-1,[P(m,j,k) for k in range(m)])
print("(i) restriction ok on all extreme rays, m<=40")
# (ii) products of extreme rays
for m in range(0,17):
    for i in range(m+1):
        for j in range(i,m+1):
            assert inK(m,[P(m,i,k)*P(m,j,k) for k in range(m+1)])
print("(ii) products ok on all pairs of extreme rays, m<=16")
# (iii) resolvent: extreme rays and random elements, a slightly above b*max phi
cnt=0
for m in range(0,13):
    gens=[[F(P(m,j,k)) for k in range(m+1)] for j in range(m+1)]
    tests=list(gens)
    for _ in range(25):
        c=[F(random.randint(0,6),random.randint(1,7))*random.choice([0,1,1])/F(max(1,P(m,j,0))) for j in range(m+1)]
        tests.append([sum(c[j]*gens[j][k] for j in range(m+1)) for k in range(m+1)])
    for phi in tests:
        assert inK(m,phi)
        M=max(phi)
        for b in (F(0),F(1),F(3,7)):
            for eps in (F(1,10**6),F(1,10),F(1),F(100)):
                a=b*M+eps*(1+M)
                psi=[1/(a-b*x) for x in phi]
                assert all(x>0 for x in psi)
                assert inK(m,psi),(m,phi,a,b); cnt+=1
print("(iii) ok",cnt)
# is an element of K_m nonincreasing in k and is max at k=0 ? (sanity) and is a-b*phi>0 needed only at k=0
