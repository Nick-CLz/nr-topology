"""Checker L1-many-n, script 1: exact / symbolic checks for part (ii) of Theorem thm:limits.

Everything in this script is exact (integers, rationals, Laurent polynomials, sympy identities),
except the last block I, which is floating point.

A  exponents of the criterion: p_j * a^(-2(N-l+1)) = a^(2(l-j)-1), radii distinct
B  closed forms of T_l(k) as identities of Laurent polynomials in z = exp(i kappa)
C  T_{M+1}(k) = 0 (odd n) and T_M(k) = 0 (even n), exact in Z[x]/(cyclotomic polynomial)
D  behaviour under k -> n-k, exact in the same ring
E  the sign pattern "T_first(k) > 0 > T_l(k)" for 2 <= k <= n-2, integer arithmetic, n <= 400,
   and the statements on the arithmetic progression including the end points
F  second-order expansions for k = 1 and k = n-1, odd and even n
G  the identity for Q and the signs of Q
H  the five lines for n = 6
I  floating point: all sign conditions after the change of the angles with eps = 1/(10n), 5 <= n <= 200, n != 6
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
from fractions import Fraction
import sympy as sp

ok = True


def check(name, cond):
    global ok
    print(("ok    " if cond else "FAIL  ") + name)
    ok = ok and bool(cond)


# ---------------------------------------------------------------- A
good = True
for N in range(2, 11):
    for a in range(2, 7):
        p = {j: a ** (2 * (N - j) + 1) for j in range(1, N)}
        p[N] = 0
        for j in range(1, N):
            for l in range(2, N + 1):
                lhs = Fraction(p[j], a ** (2 * (N - l + 1)))
                e = 2 * (l - j) - 1
                rhs = Fraction(a) ** e
                good &= lhs == rhs
                good &= (e <= -1) if l <= j else (e >= 1)
        # -2 log r_l = a^(-2(N-l+1)) for l >= 2 and 0 for l = 1: strictly increasing in l
        logs = [Fraction(0)] + [Fraction(1, a ** (2 * (N - l + 1))) for l in range(2, N + 1)]
        good &= all(u < v for u, v in zip(logs, logs[1:]))
        # exponents p_j are distinct nonnegative integers, only p_N is 0
        good &= len(set(p.values())) == N and all((p[j] > 0) == (j < N) for j in p)
check("A  p_j a^(-2(N-l+1)) = a^(2(l-j)-1), exponent <= -1 iff l <= j, r_1 > r_2 > ... > r_N, p_j distinct (N<=10, a<=6)", good)


# ---------------------------------------------------------------- B
def add(P, e, c):
    P[e] = P.get(e, 0) + c
    if P[e] == 0:
        del P[e]


def mul_z_minus_zinv(P):
    R = {}
    for e, c in P.items():
        add(R, e + 1, c)
        add(R, e - 1, -c)
    return R


good = True
S = {}
for l in range(1, 200):
    add(S, 2 * l - 1, 1)
    add(S, -(2 * l - 1), 1)            # 2 cos((2l-1) kappa)
    good &= mul_z_minus_zinv(S) == {2 * l: 1, -2 * l: -1}
check("B  odd n:  2 sum_{q<=l} cos((2q-1)kappa) = sin(2l kappa)/sin kappa, l < 200", good)
good = True
S = {0: 1}
good &= mul_z_minus_zinv(S) == {1: 1, -1: -1}
for l in range(1, 200):
    add(S, 2 * l, 1)
    add(S, -2 * l, 1)
    good &= mul_z_minus_zinv(S) == {2 * l + 1: 1, -(2 * l + 1): -1}
check("B  even n: 1 + 2 sum_{q<=l} cos(2q kappa) = sin((2l+1) kappa)/sin kappa, 0 <= l < 200", good)

# ---------------------------------------------------------------- C, D: ring Z[x]/Phi_{2n}(x), x = exp(i pi/n)
x = sp.symbols("x")


def reducer(n):
    """return function: dict exponent->coeff (exponents mod 2n) -> reduced coefficient tuple"""
    phi = sp.Poly(sp.cyclotomic_poly(2 * n, x), x)
    d = phi.degree()
    low = [int(c) for c in reversed(phi.all_coeffs())][:-1]     # x^d = - sum low_i x^i
    table = []
    cur = [0] * d
    cur[0] = 1
    for _ in range(2 * n):
        table.append(tuple(cur))
        top = cur[-1]
        cur = [0] + cur[:-1]
        cur = [c - top * lo for c, lo in zip(cur, low)]
    assert tuple(cur) == table[0]        # x^(2n) = 1

    def red(P):
        out = [0] * d
        for e, c in P.items():
            t = table[e % (2 * n)]
            for i in range(d):
                out[i] += c * t[i]
        return tuple(out)
    return red


goodC = goodD = True
for n in range(5, 34):
    red = reducer(n)
    zero = red({})
    M = n // 2
    T = {}
    for k in range(1, n):
        P = {}
        if n % 2:                       # Lambda_l = exp(+-i(2l-1)pi/n), Lambda_{M+1} = {-1}
            for l in range(1, M + 1):
                for s in (1, -1):
                    e = (s * (2 * l - 1) * k) % (2 * n)
                    P[e] = P.get(e, 0) + 1
                T[l, k] = red(P)
            P[(n * k) % (2 * n)] = P.get((n * k) % (2 * n), 0) + 1
            goodC &= red(P) == zero
        else:
            P[0] = 1
            T[0, k] = red(P)
            for l in range(1, M):
                for s in (1, -1):
                    e = (s * 2 * l * k) % (2 * n)
                    P[e] = P.get(e, 0) + 1
                T[l, k] = red(P)
            P[(n * k) % (2 * n)] = P.get((n * k) % (2 * n), 0) + 1
            goodC &= red(P) == zero
    for (l, k), v in T.items():
        w = T[l, n - k]
        goodD &= (v == tuple(-c for c in w)) if n % 2 else (v == w)
check("C  the last partial sum T(k) is exactly 0 for all 1 <= k <= n-1, 5 <= n <= 33", goodC)
check("D  T_l(n-k) = -T_l(k) (n odd, l<=M), T_l(n-k) = T_l(k) (n even, l<=M-1), exact, 5 <= n <= 33", goodD)


# ---------------------------------------------------------------- E: sign of sin(j pi / n) from j mod 2n
def sgn_sin(j, n):
    j %= 2 * n
    return 0 if j % n == 0 else (1 if j < n else -1)


good = goodAP = True
eq2pi = []
for n in range(5, 401):
    M = n // 2
    for k in range(2, n - 1):
        if n % 2:
            members = [2 * l * k for l in range(1, M + 1)]      # in units of pi/n
        else:
            members = [(2 * l + 1) * k for l in range(0, M)]
        signs = [sgn_sin(j, n) for j in members]                # sin kappa > 0, so these are the signs of T_l(k)
        good &= (1 in signs) and (-1 in signs)
        half = (2 * k < n) if n % 2 else (2 * k <= n)
        if half:
            good &= signs[0] == 1
            # arithmetic progression, pi = n units
            d = 2 * k
            goodAP &= (d < n) if n % 2 else (d <= n)
            goodAP &= (0 < members[0] < n) if n % 2 else (0 < members[0] and 2 * members[0] <= n)
            goodAP &= members[-1] == k * n - k and members[-1] > n
            first = next(j for j in members if j > n)
            goodAP &= n < first < 2 * n
            goodAP &= sgn_sin(first, n) == -1
            if n % 2 == 0 and 2 * k == n:
                goodAP &= all(j % n != 0 for j in members)
check("E  for 2<=k<=n-2 both signs occur among T_l(k) before the last sum, first sum > 0 if k <= n/2; 5 <= n <= 400", good)
check("E  progression: difference, first member, last member k*pi-kappa > pi, first member > pi lies in (pi,2pi); 5 <= n <= 400", goodAP)

# ---------------------------------------------------------------- F
t1, t2, e, mm = sp.symbols("theta1 theta2 epsilon m", real=True)
Q = sp.sin(t2) ** 2 * sp.cos(t1) + sp.sin(t1) ** 2 * sp.cos(t2)
d1, d2 = e * sp.sin(t2), -e * sp.sin(t1)


def coeffs(expr):
    return [sp.simplify(sp.expand_trig(sp.diff(expr, e, i).subs(e, 0) / sp.factorial(i))) for i in range(3)]


k1 = 2 * sp.cos(t1 + d1) + 2 * sp.cos(t2 + d2) - 2 * sp.cos(t1) - 2 * sp.cos(t2)
c = coeffs(k1)
check("F  k=1:   change of the last sum = -eps^2 Q + O(eps^3)", c[0] == 0 and c[1] == 0 and sp.simplify(c[2] + Q) == 0)
# k = n-1 =: m.  odd n: 2cos(m(theta+t)) = -2cos(theta - m t);  even n: = +2cos(theta - m t)
kn = 2 * sp.cos(t1 - mm * d1) + 2 * sp.cos(t2 - mm * d2) - 2 * sp.cos(t1) - 2 * sp.cos(t2)
c = coeffs(kn)
check("F  k=n-1: odd n change = +(n-1)^2 eps^2 Q, even n change = -(n-1)^2 eps^2 Q (order 2, first order cancels)",
      c[0] == 0 and c[1] == 0 and sp.simplify(c[2] + mm ** 2 * Q) == 0)
L, n_ = sp.symbols("l n", integer=True)
t = sp.symbols("t", real=True)
odd = sp.cos((n_ - 1) * t + (2 * L - 1) * sp.pi - t1) + sp.cos(t1 - (n_ - 1) * t)      # (n-1)theta_l = (2l-1)pi - theta_l
evn = sp.cos((n_ - 1) * t + 2 * L * sp.pi - t1) - sp.cos(t1 - (n_ - 1) * t)            # (n-1)theta_l = 2 pi l - theta_l
check("F  reflection formulas cos((n-1)(theta_l+t)) = -+cos(theta_l-(n-1)t)",
      sp.simplify(sp.expand_trig(odd)) == 0 and sp.simplify(sp.expand_trig(evn)) == 0)
check("F  (n-1)theta_l + theta_l is an odd multiple of pi (n odd) / an even multiple (n even)",
      sp.simplify(n_ * ((2 * L - 1) * sp.pi / n_) - (2 * L - 1) * sp.pi) == 0 and sp.simplify(n_ * (2 * L * sp.pi / n_) - 2 * L * sp.pi) == 0)

# ---------------------------------------------------------------- G
C = sp.symbols("C")       # C = cos(pi/n), s^2 = 1 - C^2
sin2_1, cos_1 = 1 - C ** 2, C
sin2_3, cos_3 = (1 - C ** 2) * (4 * C ** 2 - 1) ** 2, 4 * C ** 3 - 3 * C     # sin 3x = s(4C^2-1), cos 3x = 4C^3-3C
cos_2 = 2 * C ** 2 - 1
lhs = sin2_3 * cos_1 + sin2_1 * cos_3
rhs = 2 * sin2_1 * cos_1 * cos_2 * (3 + 2 * cos_2)
check("G  Q(pi/n,3pi/n) = 2 sin^2(pi/n) cos(pi/n) cos(2pi/n) (3+2cos(2pi/n)) as polynomial identity", sp.expand(lhs - rhs) == 0)
y = sp.symbols("y", real=True)
check("G  same identity in the angle", sp.simplify(sp.expand_trig(sp.sin(3 * y) ** 2 * sp.cos(y) + sp.sin(y) ** 2 * sp.cos(3 * y)
      - 2 * sp.sin(y) ** 2 * sp.cos(y) * sp.cos(2 * y) * (3 + 2 * sp.cos(2 * y)))) == 0)
check("G  n=4 gives Q=0 and n=3 gives Q<0 (so n>4 is really used)",
      sp.simplify(rhs.subs(C, sp.cos(sp.pi / 4))) == 0 and sp.simplify(rhs.subs(C, sp.cos(sp.pi / 3))) < 0)
Q6 = Q.subs({t1: sp.pi / 3, t2: 2 * sp.pi / 3})
check("G  even family at n=6 has Q = 0 (so n=6 really needs a separate construction)", sp.simplify(Q6) == 0)
Q8 = sp.simplify(Q.subs({t1: sp.pi / 4, t2: sp.pi / 2}))
check("G  even family at n=8 (theta_2 = pi/2, end point): Q = sqrt(2)/2 > 0", sp.simplify(Q8 - sp.sqrt(2) / 2) == 0)

# ---------------------------------------------------------------- H
E = sp.symbols("epsilon", positive=True)


def s6(l, k):
    if l == 1:
        return 2 * sp.cos(k * (sp.pi / 2 + E))
    if l == 2:
        return 2 * sp.cos(k * sp.pi / 4)
    return sp.Integer(1)


def T6(l, k):
    return sum(s6(q, k) for q in range(1, l + 1))


claims = {
    (1, 1): -2 * sp.sin(E), (2, 1): sp.sqrt(2) - 2 * sp.sin(E),
    (1, 2): -2 * sp.cos(2 * E), (4, 2): 2 - 2 * sp.cos(2 * E),
    (1, 3): 2 * sp.sin(3 * E), (2, 3): 2 * sp.sin(3 * E) - sp.sqrt(2),
    (1, 4): 2 * sp.cos(4 * E), (2, 4): 2 * sp.cos(4 * E) - 2,
    (1, 5): -2 * sp.sin(5 * E), (4, 5): 2 - sp.sqrt(2) - 2 * sp.sin(5 * E),
}
good = all(sp.simplify(T6(l, k) - v) == 0 for (l, k), v in claims.items())
check("H  n=6: all ten closed forms are exact identities in epsilon; 2+2+1+1 = 6 elements", good)
# signs on an explicit interval 0 < eps <= 1/20
# sin(5 eps) <= 5 eps <= 1/4 < 1 - sqrt(2)/2 ; the other bounds are weaker
check("H  n=6: signs hold for 0 < eps <= 1/20 (5 eps <= 1/4 < 1-sqrt(2)/2, 3 eps < pi/4, 4 eps < pi/2)",
      sp.Rational(1, 4) < 1 - sp.sqrt(2) / 2 and sp.Rational(3, 20) < sp.Rational(3, 4) and sp.Rational(4, 20) < sp.Rational(3, 2))
eps_max = sp.asin(1 - sp.sqrt(2) / 2) / 5
print("      largest epsilon for which all ten signs hold:", sp.N(eps_max, 12))

# ---------------------------------------------------------------- I (floating point, no cancellation of leading terms)
import numpy as np


def perturbed(n, eps):
    """T_l(k) for the changed angles; the last sum is computed as sum of the differences to the regular n-gon (whose sum is 0)"""
    M = n // 2
    k = np.arange(1, n)
    th = (2 * np.arange(1, M + 1) - 1) * np.pi / n if n % 2 else 2 * np.arange(1, M) * np.pi / n
    new = th.copy()
    new[0] += eps * np.sin(th[1])
    new[1] -= eps * np.sin(th[0])
    T = np.cumsum(2 * np.cos(np.outer(k, new)), axis=1)
    if n % 2 == 0:
        T = np.hstack([np.ones((n - 1, 1)), 1 + T])
    # 2cos(k(th+t)) - 2cos(k th) = -4 sin(k(th + t/2)) sin(k t/2)
    t = np.array([eps * np.sin(th[1]), -eps * np.sin(th[0])])
    last = sum(-4 * np.sin(k * (th[i] + t[i] / 2)) * np.sin(k * t[i] / 2) for i in (0, 1))
    return T, last, th


good = True
small = 1e9
quad = 0.0
for n in list(range(5, 201)):
    if n == 6:
        continue
    eps = 1.0 / (10 * n)
    T, last, th = perturbed(n, eps)
    full = np.hstack([T, last[:, None]])
    m = np.minimum(full.max(axis=1), -full.min(axis=1))
    good &= bool((m > 1e-11).all())
    small = min(small, m.min())
    Qn = np.sin(th[1]) ** 2 * np.cos(th[0]) + np.sin(th[0]) ** 2 * np.cos(th[1])
    sg = 1 if n % 2 else -1
    # remainders are O(eps^3) for k = 1 and O((n-1)^3 eps^3) for k = n-1: compare with eps = 1e-4/n
    e0 = 1e-4 / n
    _, l0, _ = perturbed(n, e0)
    quad = max(quad, abs(l0[0] / (-e0 ** 2 * Qn) - 1), abs(l0[-1] / (sg * (n - 1) ** 2 * e0 ** 2 * Qn) - 1))
    good &= last[0] < 0 and sg * last[-1] > 0
check("I  with eps = 1/(10n) all sign conditions of the criterion hold after the change of theta_1, theta_2, 5 <= n <= 200, n != 6 (smallest margin %.2e)" % small, good)
check("I  T_last(1)/(-eps^2 Q) and T_last(n-1)/(+-(n-1)^2 eps^2 Q) tend to 1 (eps = 1e-4/n: largest deviation %.1e)" % quad, quad < 1e-3)

print("\nALL CHECKS PASSED" if ok else "\nSOME CHECK FAILED")
