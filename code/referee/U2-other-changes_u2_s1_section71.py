# Independent check of Section 7.1: formula for b_k (symbolic), identity (eq:minimum), Lemma lem:cone, Lemma lem:betacone.
import sympy as sp, random, sys
from fractions import Fraction as F
from math import comb, factorial
m,j,k=sp.symbols('m j k')
# --- 1. symbolic b_k
q=sp.Symbol('q')
q1=(m-j-k)*(m+k+1)/((m+1-k)*(m-j+k+1))*q
q2=(m-j-k-1)*(m+k+2)/((m-k)*(m-j+k+2))*q1
D=(m-j)*(m+2)
b=(D-j*k)*q-2*D*q1+(D+j*(k+2))*q2
claim=2*j*k*((j+1)*(k+1)*(k+2)*(2*k+1)+(m-j)*(m-k)*(m-j-k))/((m-k)*(m+1-k)*(m-j+k+1)*(m-j+k+2))*q
print('b_k formula symbolic difference:',sp.factor(sp.together(b-claim)))
# --- 2. exact: ratio formulas, b_k>=0, identity of Fourier coefficients, for all j<=m<=M
def P(m,j,k):
    r=1
    for i in range(j): r*=(m-i)**2-k*k
    return r
bad=0; cnt=0
for M in range(1,41):
    for J in range(0,M+1):
        # P formula with binomials and sign pattern
        for K in range(0,M+1):
            assert P(M,J,K)==factorial(J)**2*comb(M-K,J)*comb(M+K,J)
            assert (P(M,J,K)==0)==(K>M-J) and P(M,J,K)>=0
        Q=[(M+1-K)*P(M,J,K) for K in range(M+1)]+[0,0,0]
        if J==M:
            assert all(Q[K]==0 for K in range(1,M+1)) and Q[0]>0; continue
        DD=(M-J)*(M+2)
        B=[(DD-J*K)*Q[K]-2*DD*Q[K+1]+(DD+J*(K+2))*Q[K+2] for K in range(M+1)]
        for K in range(M):
            # ratios as printed (valid for 0<=k<m)
            assert F(Q[K+1])==F((M-J-K)*(M+K+1),(M+1-K)*(M-J+K+1))*Q[K]
            assert F(Q[K+2])==F((M-J-K-1)*(M+K+2),(M-K)*(M-J+K+2))*Q[K+1]
            rhs=F(2*J*K*((J+1)*(K+1)*(K+2)*(2*K+1)+(M-J)*(M-K)*(M-J-K)),(M-K)*(M+1-K)*(M-J+K+1)*(M-J+K+2))*Q[K]
            assert B[K]==rhs and B[K]>=0
        assert B[M]==(DD if J==0 else 0)
        # identity: compare complex Fourier coefficients of  D(1-cos)q + j sin q'
        def qq(K): 
            K=abs(K); return Q[K] if K<=M else 0
        for K in range(0,M+2):
            lhs=F(DD)*(F(qq(K))-F(qq(K-1)+qq(K+1),2))+F(J)*F((K-1)*qq(K-1)-(K+1)*qq(K+1),2)
            if K==0: rhs=F(sum(B))
            else: rhs=-F(B[K-1],2)
            assert lhs==rhs
        cnt+=1
print('ratios, b_k, identity (eq:minimum) exact for',cnt,'pairs (m,j), m<=40')
# --- 3. divided differences / the cone
def coeffs(phi):  # a_j of phi on {0..m}: a_j=(-1)^j phi[nu_0..nu_j], nu_i=(m-i)^2
    M=len(phi)-1
    nodes=[(M-i)**2 for i in range(M+1)]
    t=[F(phi[M-i]) for i in range(M+1)]
    out=[t[0]]
    for r in range(1,M+1):
        t=[(t[i+1]-t[i])/F(nodes[i+r]-nodes[i]) for i in range(len(t)-1)]
        out.append((-1)**r*t[0])
    return out
rnd=random.Random(1)
for trial in range(300):
    M=rnd.randint(0,8)
    a=[F(rnd.randint(0,5),rnd.randint(1,7)) for _ in range(M+1)]
    phi=[sum(a[J]*P(M,J,K) for J in range(M+1)) for K in range(M+1)]
    assert coeffs(phi)==a
    # (i) restriction
    if M>=1: assert min(coeffs(phi[:-1]))>=0
    # (ii) product
    a2=[F(rnd.randint(0,5),rnd.randint(1,7)) for _ in range(M+1)]
    chi=[sum(a2[J]*P(M,J,K) for J in range(M+1)) for K in range(M+1)]
    assert min(coeffs([x*y for x,y in zip(phi,chi)]))>=0
    # (iii)
    Bc=F(rnd.randint(0,9),10); mx=max(phi) if max(phi)>0 else F(1)
    A=Bc*mx*F(rnd.randint(101,200),100)+F(1,rnd.randint(1,1000))
    assert all(A-Bc*x>0 for x in phi)
    assert min(coeffs([1/(A-Bc*x) for x in phi]))>=0
    # equivalence (eq:cone): decomposition a+(m^2-k^2)phi1
    if M>=1:
        phi1=[(phi[K]-phi[M])/F(M*M-K*K) for K in range(M)]
        assert phi[M]>=0 and min(coeffs(phi1))>=0
print('Lemma cone (i)-(iii), Newton coefficients: 300 random exact trials ok')
# --- 4. Lemma betacone: ODE, recursion, cone membership for C>=2, exact
def g(M,K,C):  # coefficient of w^K in (C+w+1/w)^M, computed by repeated multiplication
    v={0:F(1)}
    for _ in range(M):
        nv={}
        for e,c in v.items():
            for de,cc in ((0,C),(1,1),(-1,1)):
                nv[e+de]=nv.get(e+de,0)+c*cc
        v=nv
    return v.get(K,F(0))
Cs=sp.Symbol('C'); w=sp.Symbol('w')
for M in range(0,9):
    ex=sp.Poly(sp.expand((Cs*w+w**2+1)**M),w)
    for K in range(0,M+1):
        gg=ex.coeff_monomial(w**(M+K))
        assert sp.expand((Cs**2-4)*sp.diff(gg,Cs,2)+(1-2*M)*Cs*sp.diff(gg,Cs)+(M*M-K*K)*gg)==0
print('ODE (eq:odeC) symbolic for m<=8')
def beta_all(Mmax,C):
    # polynomials in C from multinomial formula, exact values
    out=[]
    for M in range(Mmax+1):
        row=[]
        for K in range(M+1):
            num=F(0);den=F(0)
            for l in range((M-K)//2+1):
                gam=F(factorial(M),factorial(l)*factorial(l+K)*factorial(M-2*l-K))
                e=M-2*l-K
                den+=gam*C**e; num+=gam*e*C**e
            row.append(num/den)
        out.append(row)
    return out
for C in [F(1,10),F(1),F(19,10),F(2),F(21,10),F(3),F(4),F(17,3),F(100)]:
    bt=beta_all(22,C)
    for M in range(0,22):
        for K in range(M+1):
            den=2*M+1-(1-4/C**2)*bt[M][K]
            assert den>0
            assert bt[M+1][K]==F((M+1)**2-K*K)/den
        assert bt[M+1][M+1]==0
    if C>=2:
        for M in range(0,23): assert min(coeffs(bt[M]))>=0
    else:
        neg=[M for M in range(0,23) if min(coeffs(bt[M]))<0]
        print('  C=',C,'cone property fails for m in',neg[:6],'...' if len(neg)>6 else '')
print('recursion (all C) and cone property (C>=2) exact for m<=22')
