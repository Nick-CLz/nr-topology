# verified simplifications: factorised R, formula without l, and (iii) by geometric series
import sympy as sp
from fractions import Fraction as F
import random
random.seed(7)
j,k,l,m=sp.symbols('j k l m')
R=j*(2*k**3+7*k**2+k*l+7*k+l**2+2)+2*k**3+7*k**2+k*l**2+7*k+l**3+2
R2=(j+1)*(k+1)*(k+2)*(2*k+1)+l*(k+l)*(l+j)
print("R = (j+1)(k+1)(k+2)(2k+1)+l(k+l)(l+j):",sp.expand(R-R2)==0)
def P(m,j,k):
    r=1
    for i in range(j): r*=((m-i)**2-k*k)
    return r
cnt=0
for M in range(1,61):
    for J in range(0,M):
        q=[(M+1-K)*P(M,J,K) for K in range(M+1)]+[0,0]
        D=(M-J)*(M+2)
        for K in range(0,M):           # all k<m, also k>m-j
            assert F(q[K+1])==F((M-J-K)*(M+K+1),(M+1-K)*(M-J+K+1))*q[K]
            assert F(q[K+2])==F((M-J-K-1)*(M+K+2),(M-K)*(M-J+K+2))*q[K+1]
            b=(D-J*K)*q[K]-2*D*q[K+1]+(D+J*(K+2))*q[K+2]
            assert F(b)==F(2*J*K*((J+1)*(K+1)*(K+2)*(2*K+1)+(M-J)*(M-K)*(M-J-K))*q[K],(M-K)*(M+1-K)*(M-J+K+1)*(M-J+K+2))
            cnt+=1
        K=M; b=(D-J*K)*q[K]; assert b==(D if J==0 else 0)
print("formulas in m,j,k ok for ALL 0<=k<m (no exceptions needed), and b_m = D if j=0, 0 if j>0;",cnt,"triples")
# (iii) as geometric series: phi>=0 on {0..m}, a>b*phi>=0
for M in range(0,41):
    for J in range(M+1):
        assert all(P(M,J,K)>=0 for K in range(M+1))
print("P_{m,j}>=0 on {0..m}: ok, so phi>=0, a>0, 0<=b*phi/a<1 and 1/(a-b phi)=sum b^i phi^i/a^{i+1}")
