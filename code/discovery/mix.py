# Is (m+1-k)(m^2-k^2)^(j+1) = sum_{M=k+1..m} W_M (M+1-k)(M^2-k^2)^j for k=0..m-1 with W_M>=0 ?  exact rationals
from fractions import Fraction as F
import sys
def solve(m,j):
    W={}
    for k in range(m-1,-1,-1):
        rhs=F((m+1-k)*(m*m-k*k)**(j+1))
        for M in range(k+2,m+1): rhs-=W[M]*(M+1-k)*(M*M-k*k)**j
        W[k+1]=rhs/(2*((k+1)**2-k*k)**j)
    return W
for j in range(1,9):
    neg=[]
    for m in range(2,31):
        W=solve(m,j)
        b=[M for M in W if W[M]<0]
        if b: neg.append((m,b[:6]))
    print("j=%d->%d  m with negative weights:"%(j,j+1), neg[:12], "count",len(neg))
W=solve(12,1); print([float(W[M]) for M in sorted(W)])
W=solve(12,3); print([float(W[M]) for M in sorted(W)])
