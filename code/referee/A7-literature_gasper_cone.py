r"""
A7-literature, question 4: is T_N^lambda >= 0 contained in a classical theorem on positive Jacobi sums?

Gasper 1977 (Theorems 5 and 4) = DLMF (18.14.25), (18.14.26):
   G_n(x) = sum_{k<=n} (c+1)_{n-k}/(n-k)! * (c+1)_k/k! * P_k^{(a,b)}(x)/P_k^{(b,a)}(1)  >= 0   on [-1,1]
   for a+b >= c >= 0, b >= -1/2   (c = 0: plain partial sums).

T_N^lambda is not itself one of these sums (except lambda = 1), but one can ask whether
   T_N^lambda = sum_n d_n G_n   with all d_n >= 0.
Everything below is EXACT rational arithmetic for the listed parameters only.  It is evidence,
NOT a proof for all lambda and N.

 (A) a = lambda/2, b = -1/2, c = 0     : the natural choice, P_k^{(a,-1/2)}(cos th) ~ C_{2k}^{((lambda+1)/2)}(cos(th/2))
 (B) a = (lambda+1)/4, b = -1/2, c = (lambda-1)/4
 (C) control: for lambda < 1 the sum T_N^lambda takes negative values, so no admissible expansion may work.
"""
from fractions import Fraction as F
from math import factorial


def poch(a, n):
    r = F(1)
    for i in range(n):
        r *= a + i
    return r


def T_poly(N, lam):
    """T_N^lambda as a polynomial in t = sin^2(theta/2), via cos(k theta) = 2F1(-k,k;1/2;t)."""
    out = [F(0)]*(N + 1)
    for k in range(N + 1):
        a = poch(lam + 1, N - k)/factorial(N - k)*poch(lam, N + k)/factorial(N + k)*(1 if k == 0 else 2)
        for s in range(k + 1):
            out[s] += a*poch(F(-k), s)*poch(F(k), s)/(poch(F(1, 2), s)*factorial(s))
    return out


def jac(n, a, b):
    """P_n^{(a,b)}(1-2t)/P_n^{(b,a)}(1)"""
    c = poch(a + 1, n)/poch(b + 1, n)
    return [c*poch(F(-n), s)*poch(n + a + b + 1, s)/(poch(a + 1, s)*factorial(s)) for s in range(n + 1)]


def gasper(n, a, b, c):
    out = [F(0)]*(n + 1)
    for k in range(n + 1):
        w = poch(c + 1, n - k)/factorial(n - k)*poch(c + 1, k)/factorial(k)
        for s, v in enumerate(jac(k, a, b)):
            out[s] += w*v
    return out


def expand(p, basis):
    p = p[:]
    d = [F(0)]*len(p)
    for n in range(len(p) - 1, -1, -1):
        d[n] = p[n]/basis[n][n]
        for s in range(n + 1):
            p[s] -= d[n]*basis[n][s]
    assert all(v == 0 for v in p)
    return d


def scan(lam, a, b, c, Ns):
    assert a + b >= c >= 0 and b >= F(-1, 2)          # Gasper's hypotheses
    basis = [gasper(n, a, b, c) for n in range(max(Ns) + 1)]
    return [N for N in Ns if any(v < 0 for v in expand(T_poly(N, lam), basis[:N + 1]))]


print("(A) a=lambda/2, b=-1/2, c=0, N=1..14: list of N with a negative coefficient")
for lam in [F(4), F(9, 2), F(5), F(6), F(8), F(12), F(20)]:
    bad = scan(lam, lam/2, F(-1, 2), F(0), range(1, 15))
    print("   lambda =", lam, " ", bad)
    assert not bad
for lam in [F(2), F(3)]:
    print("   lambda =", lam, "(fails)", scan(lam, lam/2, F(-1, 2), F(0), range(1, 15)))

print("(B) a=(lambda+1)/4, b=-1/2, c=(lambda-1)/4, N=1..12")
for lam in [F(11, 10), F(3, 2), F(2), F(3), F(4), F(5)]:
    bad = scan(lam, (lam + 1)/4, F(-1, 2), (lam - 1)/4, range(1, 13))
    print("   lambda =", lam, " ", bad)
    assert not bad
print("   lambda = 9 (fails)", scan(F(9), F(5, 2), F(-1, 2), F(2), range(1, 13)))

print("(C) control, lambda = 1/2 and 9/10: every admissible choice must fail for large N")
for lam in [F(1, 2), F(9, 10)]:
    for a, c in [(F(1, 2), F(0)), (F(3, 4), F(0)), (F(3, 4), F(1, 4)), (F(1), F(1, 2))]:
        bad = scan(lam, a, F(-1, 2), c, range(6, 11))
        assert bad == list(range(6, 11)), (lam, a, c, bad)
print("   ok")
print("ALL PASS (exact, for the listed parameters only)")
