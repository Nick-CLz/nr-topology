r"""
A7-literature: a half-page elementary proof of T_N^lambda >= 0 for all real lambda >= 1 (Proposition prop:Q and
the positivity part of Theorem thm:squares), modelled on the differential inequality that Khandhawit and
Nikolov use for a Fourier integral (Zenodo 25335617, Lemma 3).  This script checks every step.

Notation: A_k = (lam+1)_{N-k}/(N-k)! * (lam)_{N+k}/(N+k)!  (0<=k<=N), A_{N+1}=0,
          T = A_0 + 2 sum_{k>=1} A_k cos(k th),   rho = (lam-1)/(N(N+lam)),
          g_k = A_k - A_{k+1} - rho*( k A_k + (k+1) A_{k+1} ),  0<=k<=N.
Step 1    2 rho cos(th/2) T' + 2 sin(th/2) T = 2 sum_{k=0}^N g_k sin((k+1/2)th).
Step 2    g_k = A_k G(k)/((N-k+lam)(N+k+1)),  G(k) = N+k+1 + rho k(2k^2+2k-N).
Step 3    g_k-g_{k+1} = A_k D(k)/((N-k+lam)(N+k+1)(N-k-1+lam)(N+k+2)),  0<=k<=N-1,
          D(k) = 2(k+1) rho { r + (lam-1) q },   with j = N-k >= 1,
          r = j^3 + k j^2 - (2k+1) j + k(k+1)(2k+1),   q = N^2 - (3k+1) N + k(2k+1)(k+2).
Step 4    r >= 0 and q >= 0 for integers k >= 0, j >= 1   (by hand, see the report), and g_N = A_N (N+1)/(N+lam) > 0.
Step 5    sin(th/2) * sum g_k 2 sin((k+1/2)th) = sum g_k (cos k th - cos (k+1) th) >= g_0 - sum (g_{k-1}-g_k) - g_N = 0.
Step 6    hence (cos(th/2)^(-2/rho) T)' >= 0 on (0,pi) for lam > 1, that is
          T(th) >= T(0) cos(th/2)^( 2N(N+lam)/(lam-1) ),   0 <= th <= pi.      (lam = 1: Step 5 itself gives T >= 0.)
"""
from fractions import Fraction as F
from math import factorial
import sympy as sp
import mpmath as mp

# ------------------------------------------------------------------ Part 1: symbolic identities (EXACT)
N, k, mu = sp.symbols('N k mu')
lam = 1 + mu
rho = mu/(N*(N + lam))
ratio = (N - k)*(N + k + lam)/((N - k + lam)*(N + k + 1))         # A_{k+1}/A_k
G = lambda x: N + x + 1 + rho*x*(2*x**2 + 2*x - N)
lhs2 = 1 - rho*k - ratio*(1 + rho*(k + 1))                         # g_k/A_k
ok2 = sp.simplify(lhs2 - G(k)/((N - k + lam)*(N + k + 1))) == 0
D = G(k)*(N - k - 1 + lam)*(N + k + 2) - G(k + 1)*(N - k)*(N + k + lam)
j = N - k
r = j**3 + k*j**2 - (2*k + 1)*j + k*(k + 1)*(2*k + 1)
q = N**2 - (3*k + 1)*N + k*(2*k + 1)*(k + 2)
ok3 = sp.simplify(D - 2*(k + 1)*rho*(r + mu*q)) == 0
okN = sp.simplify(G(N)/(lam*(2*N + 1)) - (N + 1)/(N + lam)) == 0
print("Part 1 EXACT (sympy): Step 2", ok2, " Step 3", ok3, " g_N", okN)
assert ok2 and ok3 and okN

# ratio A_{k+1}/A_k and Step 1, exactly, for rational lambda


def poch(a, n):
    p = F(1)
    for i in range(n):
        p *= a + i
    return p


def coeff(NN, la):
    return [poch(la + 1, NN - s)/factorial(NN - s)*poch(la, NN + s)/factorial(NN + s) for s in range(NN + 1)] + [F(0)]


def lap_mul(a, b):
    c = {}
    for x, u in a.items():
        for y, v in b.items():
            c[x + y] = c.get(x + y, 0) + u*v
    return {x: u for x, u in c.items() if u != 0}


tests = fails = 0
for la in [F(1), F(21, 20), F(3, 2), F(2), F(5, 2), F(3), F(7), F(31, 3), F(100)]:
    for NN in list(range(1, 13)) + [25]:
        A = coeff(NN, la)
        rh = (la - 1)/(NN*(NN + la))
        g = [A[s] - A[s + 1] - rh*(s*A[s] + (s + 1)*A[s + 1]) for s in range(NN + 1)]
        # Step 1 in w = exp(i th/2); all functions below are (real) or (real)/i, compare i*(both sides)
        T = {2*s: A[abs(s)] for s in range(-NN, NN + 1)}
        iTp = {2*s: -F(s)*A[abs(s)] for s in range(-NN, NN + 1) if s}          # i*T' = -sum s A_s w^{2s}
        two_cos = {1: F(1), -1: F(1)}                                           # 2 cos(th/2)
        i2sin = {1: F(1), -1: F(-1)}                                            # 2i sin(th/2)
        left = {}
        for part in (lap_mul({x: rh*u for x, u in two_cos.items()} if rh else {}, iTp), lap_mul(i2sin, T)):
            for x, u in part.items():
                left[x] = left.get(x, 0) + u
        right = {}
        for s in range(NN + 1):                                                 # i*2 g sin((s+1/2)th) = g (w^{2s+1}-w^{-2s-1})
            right[2*s + 1] = right.get(2*s + 1, 0) + g[s]
            right[-2*s - 1] = right.get(-2*s - 1, 0) - g[s]
        keys = set(left) | set(right)
        c1 = all(left.get(x, 0) == right.get(x, 0) for x in keys)
        c2 = all(g[s] == A[s]*((NN + s + 1) + rh*s*(2*s*s + 2*s - NN))/((NN - s + la)*(NN + s + 1)) for s in range(NN + 1))
        c3 = all(g[s] >= g[s + 1] for s in range(NN)) and g[NN] == A[NN]*(NN + 1)/(NN + la) > 0
        tests += 1
        fails += not (c1 and c2 and c3)
print(f"Part 2 EXACT (rational): Steps 1-4 for {tests} pairs (N, lambda), failures {fails}")
assert fails == 0

bad = [(kk, jj) for kk in range(0, 200) for jj in range(1, 400)
       if jj**3 + kk*jj**2 - (2*kk + 1)*jj + kk*(kk + 1)*(2*kk + 1) < 0
       or (kk + jj)**2 - (3*kk + 1)*(kk + jj) + kk*(2*kk + 1)*(kk + 2) < 0]
print("Part 3 EXACT: r, q >= 0 for 0<=k<200, 1<=j<400, violations:", len(bad), "(the proof for all k, j is by hand)")
assert not bad

mp.mp.dps = 40
worst = mp.inf
cnt = 0
for la in [F(3, 2), F(2), F(3), F(6), F(25)]:
    for NN in [1, 2, 3, 6, 12, 30]:
        A = [mp.mpf(a.numerator)/a.denominator for a in coeff(NN, la)[:-1]]
        T0 = A[0] + 2*sum(A[1:])
        e = 2*mp.mpf(NN)*(NN + mp.mpf(la.numerator)/la.denominator)/(mp.mpf(la.numerator)/la.denominator - 1)
        for i in range(1, 400):
            th = mp.pi*i/400
            v = (A[0] + 2*sum(A[s]*mp.cos(s*th) for s in range(1, NN + 1)))/T0 - mp.cos(th/2)**e
            worst = min(worst, v)
            cnt += 1
print(f"Part 4 NUMERICAL (40 digits): T(th)/T(0) - cos(th/2)^(2N(N+lam)/(lam-1)) at {cnt} points, minimum {mp.nstr(worst, 5)}")
assert worst > -mp.mpf(10)**(-30)

# control: for lam < 1 no rho >= 0 makes g nonincreasing (N >= 2)
la = F(9, 10)
empty = True
for NN in range(2, 12):
    A = coeff(NN, la)
    u = [A[s] - A[s + 1] for s in range(NN + 1)] + [F(0)]
    v = [s*A[s] + (s + 1)*A[s + 1] for s in range(NN + 1)] + [F(0)]
    lo, hi = F(0), None
    for s in range(NN + 1):
        du, dv = u[s] - u[s + 1], v[s] - v[s + 1]
        if dv > 0:
            hi = du/dv if hi is None else min(hi, du/dv)
        elif dv < 0:
            lo = max(lo, du/dv)
    empty &= hi is not None and lo > hi
print("Control EXACT: lambda = 9/10, N = 2..11: no admissible rho:", empty)
assert empty
print("ALL PASS")
