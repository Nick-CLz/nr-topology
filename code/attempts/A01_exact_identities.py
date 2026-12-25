#!/usr/bin/env python3
"""A01_exact_identities.py -- EXACT (rational / symbolic) checks for Lemma C and Theorem A of the brief.

Everything in parts 1-8 is exact arithmetic (python Fractions / integers / sympy); part 9 is 50-digit mpmath.

 1. K(R,R,0) = 1 + 2 sum_{k=1}^m (1-k/n) = n.
 2. Polynomial ("Cartesian") directed identity for arbitrary a in Q(i)^n (zeros and repeated points allowed):
      sum_j Kp(a_j; a_i) = n |a_i|^(2m) + 2 sum_k c_k Re( conj(a_i)^k E_k ),
      Kp(v; u) := |u|^(2m) + 2 sum_k c_k |v|^(2(m-k)) Re( v^k conj(u)^k )   ( = |u|^(2m) K(|v|,|u|,arg v - arg u) ).
 3. Polynomial pair identity for arbitrary a in Q(i)^n:
      sum_{i<j} P(a_i,a_j) = 2 sum_k c_k Re( conj(p_k) E_k ),   p_k = sum_j a_j^k,  E_k = sum_j a_j^k |a_j|^(2(m-k)),
      P(u,v) := |u|^(2m) + |v|^(2m) + 2 sum_k c_k (|u|^(2(m-k)) + |v|^(2(m-k))) Re(u^k conj(v)^k).
 4. The same identity fully symbolically (sympy, real symbols) for n = 2, 3, 4.
 5. Lemma C as an identity of coefficient sequences: sum_{j>k} (j-k) D_j = d_k for random rational finite sequences.
 6. Convexity certificate in the variable u = cosh(tau) - 1: every D_j(tau), j = 1..n, is a polynomial in u with
    NONNEGATIVE rational coefficients; D_j has zero constant term for j <= m; D_m = (2/n) u; D_n = 1/n;
    the u^1-coefficient of D_1 is 2(3n-5)/n > 0.
 7. V_inf = F_n(theta) + sum_{j=1}^m D_j(tau) S_{j-1}(theta) as an identity of Laurent polynomials in x = e^tau, w = e^{i theta}.
 8. Second proof, exact form: on Z_{2m}, g(k) = cosh((m-|k|) tau) satisfies
      g(k-1) + g(k+1) - 2 cosh(tau) g(k) = -2 sinh(tau) sinh(m tau) [k = 0],
    i.e. Circ(g) * ((2 cosh tau) I - S - S^{-1}) = 2 sinh(tau) sinh(m tau) I   (Laurent polynomials in x).
 9. (mpmath, 50 digits) polar form vs polynomial form of the pair term; Fejer-kernel / S_j closed forms.
"""
import random, time
from fractions import Fraction as Fr
import sympy as sp
import mpmath as mp

t0 = time.time()
random.seed(20261225)


# ----------------------------------------------------------------------------------------------------------------
class GQ:
    """Gaussian rational x + i y with exact Fractions."""
    __slots__ = ('re', 'im')

    def __init__(self, re, im=0):
        self.re = Fr(re); self.im = Fr(im)

    @staticmethod
    def c(o):
        return o if isinstance(o, GQ) else GQ(o)

    def __add__(self, o):
        o = GQ.c(o); return GQ(self.re + o.re, self.im + o.im)
    __radd__ = __add__

    def __sub__(self, o):
        o = GQ.c(o); return GQ(self.re - o.re, self.im - o.im)

    def __mul__(self, o):
        o = GQ.c(o); return GQ(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    __rmul__ = __mul__

    def conj(self):
        return GQ(self.re, -self.im)

    def abs2(self):
        return self.re * self.re + self.im * self.im

    def __pow__(self, k):
        r = GQ(1)
        for _ in range(k):
            r = r * self
        return r

    def __eq__(self, o):
        o = GQ.c(o); return self.re == o.re and self.im == o.im

    def iszero(self):
        return self.re == 0 and self.im == 0


def fpow(q, e):
    """q**e for Fraction q >= 0 and integer e >= 0 with the convention 0**0 = 1."""
    return Fr(1) if e == 0 else q ** e


def E_k(a, k):
    m = len(a) - 1
    s = GQ(0)
    for aj in a:
        s = s + (aj ** k) * fpow(aj.abs2(), m - k)
    return s


def Kp(v, u, n):
    m = n - 1
    tot = fpow(u.abs2(), m)
    for k in range(1, m + 1):
        ck = Fr(n - k, n)
        tot += 2 * ck * fpow(v.abs2(), m - k) * ((v ** k) * (u.conj() ** k)).re
    return tot


def Ppair(u, v, n):
    m = n - 1
    tot = fpow(u.abs2(), m) + fpow(v.abs2(), m)
    for k in range(1, m + 1):
        ck = Fr(n - k, n)
        tot += 2 * ck * (fpow(u.abs2(), m - k) + fpow(v.abs2(), m - k)) * ((u ** k) * (v.conj() ** k)).re
    return tot


def rand_gq(den=7, span=9):
    return GQ(Fr(random.randint(-span, span), random.randint(1, den)), Fr(random.randint(-span, span), random.randint(1, den)))


# ---- 1 ---------------------------------------------------------------------------------------------------------
ok = all(1 + 2 * sum(Fr(n - k, n) for k in range(1, n)) == n for n in range(2, 401))
print(f"[1] K(R,R,0) = 1 + 2 sum_(k=1..m) (1-k/n) == n  exactly for n = 2..400: {ok}")
ok2 = all(2 * sum(Fr(n - k, n) for k in range(1, n)) == n - 1 for n in range(2, 401))
print(f"    (equivalently 2 sum c_k == n-1 = m: {ok2})")

# ---- 2, 3 ------------------------------------------------------------------------------------------------------
ntests = 0; bad_dir = 0; bad_pair = 0; bad_diag = 0
kinds = {'generic': 0, 'with zeros': 0, 'with repeated points': 0, 'zeros and repeats': 0}
for n in range(2, 10):
    m = n - 1
    for trial in range(12):
        a = [rand_gq() for _ in range(n)]
        kind = 'generic'
        if trial % 4 == 1:           # force some zero points
            for idx in random.sample(range(n), random.randint(1, n - 1)):
                a[idx] = GQ(0)
            kind = 'with zeros'
        elif trial % 4 == 2:         # force coincident points
            i, j = random.sample(range(n), 2); a[j] = a[i]
            kind = 'with repeated points'
        elif trial % 4 == 3 and n >= 3:
            i, j, l = random.sample(range(n), 3); a[j] = a[i]; a[l] = GQ(0)
            kind = 'zeros and repeats'
        kinds[kind] += 1
        E = {k: E_k(a, k) for k in range(1, m + 1)}
        p = {k: sum((aj ** k for aj in a), GQ(0)) for k in range(1, m + 1)}
        # directed identity at every i (polynomial form; no division, so zero points are allowed as centre too)
        for i in range(n):
            lhs = sum(Kp(a[j], a[i], n) for j in range(n))
            rhs = n * fpow(a[i].abs2(), m) + 2 * sum(Fr(n - k, n) * ((a[i].conj() ** k) * E[k]).re for k in range(1, m + 1))
            bad_dir += (lhs != rhs)
            bad_diag += (Kp(a[i], a[i], n) != n * fpow(a[i].abs2(), m))
        lhs = sum(Ppair(a[i], a[j], n) for i in range(n) for j in range(i + 1, n))
        rhs = 2 * sum(Fr(n - k, n) * (p[k].conj() * E[k]).re for k in range(1, m + 1))
        bad_pair += (lhs != rhs)
        # consistency: P(u,v) = Kp(v;u) + Kp(u;v)
        for i in range(n):
            for j in range(i + 1, n):
                bad_pair += (Ppair(a[i], a[j], n) != Kp(a[j], a[i], n) + Kp(a[i], a[j], n))
        ntests += 1
print(f"[2] directed identity (polynomial form), exact over Q(i): {ntests} configurations, n = 2..9, "
      f"violations = {bad_dir}; diagonal Kp(u;u) = n|u|^(2m) violations = {bad_diag}")
print(f"[3] pair identity sum_(i<j) P(a_i,a_j) = 2 sum_k c_k Re(conj(p_k) E_k), exact over Q(i): violations = {bad_pair}")
print(f"    configuration kinds tested: {kinds}")

# P(u,0) = |u|^(2m) exactly
badz = 0
for n in range(2, 10):
    for _ in range(5):
        u = rand_gq()
        badz += (Ppair(u, GQ(0), n) != fpow(u.abs2(), n - 1)) + (Ppair(GQ(0), u, n) != fpow(u.abs2(), n - 1))
    badz += (Ppair(GQ(0), GQ(0), n) != 0)
print(f"    P(u,0) = P(0,u) = |u|^(2m), P(0,0) = 0: violations = {badz}")

# regular polygons (exact for n = 4: vertices in Q(i)) and a non-solution
for a, name in (([GQ(3, 2), GQ(-2, 3), GQ(-3, -2), GQ(2, -3)], 'square (3+2i) i^j'),
                ([GQ(1), GQ(-1), GQ(0, 1), GQ(0, -2)], 'non-square 1,-1,i,-2i')):
    n = 4
    Es = [E_k(a, k) for k in range(1, 4)]
    S = sum(Ppair(a[i], a[j], n) for i in range(n) for j in range(i + 1, n))
    print(f"    n=4 {name}: E_k = {[(str(e.re), str(e.im)) for e in Es]}, sum of pair terms = {S}, "
          f"individual P_ij = {[str(Ppair(a[i], a[j], n)) for i in range(n) for j in range(i + 1, n)]}")

# ---- 4 ---------------------------------------------------------------------------------------------------------
for n in (2, 3, 4):
    m = n - 1
    xs = sp.symbols(f'x1:{n + 1}', real=True); ys = sp.symbols(f'y1:{n + 1}', real=True)
    a = [xs[j] + sp.I * ys[j] for j in range(n)]
    s = [xs[j] ** 2 + ys[j] ** 2 for j in range(n)]
    c = [sp.Rational(n - k, n) for k in range(n + 1)]
    E = [None] + [sum(a[j] ** k * s[j] ** (m - k) for j in range(n)) for k in range(1, m + 1)]
    p = [None] + [sum(a[j] ** k for j in range(n)) for k in range(1, m + 1)]
    lhs = 0
    for i in range(n):
        for j in range(i + 1, n):
            lhs += s[i] ** m + s[j] ** m + 2 * sum(c[k] * (s[i] ** (m - k) + s[j] ** (m - k)) * sp.re(sp.expand(a[i] ** k * sp.conjugate(a[j]) ** k)) for k in range(1, m + 1))
    rhs = 2 * sum(c[k] * sp.re(sp.expand(sp.conjugate(p[k]) * E[k])) for k in range(1, m + 1))
    print(f"[4] symbolic pair identity n = {n}: expand(LHS - RHS) == 0: {sp.expand(lhs - rhs) == 0}")

# ---- 5 ---------------------------------------------------------------------------------------------------------
bad = 0; cnt = 0
for N in list(range(1, 25)) + [40, 61]:
    for _ in range(6):
        d = [Fr(random.randint(-50, 50), random.randint(1, 9)) for _ in range(N)] + [Fr(0)] * 3   # d_k = 0 for k >= N
        D = {j: d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, N + 2)}                           # D_j, j = 1..N+1
        assert D[N + 1] == 0 and D[N] == d[N - 1]
        for k in range(0, N + 1):
            bad += (sum((j - k) * D[j] for j in range(k + 1, N + 1)) != d[k])
        cnt += 1
print(f"[5] Lemma C coefficient identity sum_(j>k) (j-k) D_j = d_k (k = 0..N), D_N = d_(N-1), D_(N+1) = 0: "
      f"{cnt} random rational sequences, violations = {bad}")

# ---- 6 ---------------------------------------------------------------------------------------------------------
def cheb_shift(L):
    """T_l(1+u) as integer coefficient lists in u, l = 0..L."""
    T = [[1], [1, 1]]
    for l in range(1, L):
        a = T[l]; b = T[l - 1]
        new = [0] * (len(a) + 1)
        for i, v in enumerate(a):
            new[i] += 2 * v; new[i + 1] += 2 * v
        for i, v in enumerate(b):
            new[i] -= v
        T.append(new)
    return T


def padd(p, q, cq=1):
    r = [Fr(0)] * max(len(p), len(q))
    for i, v in enumerate(p): r[i] += v
    for i, v in enumerate(q): r[i] += cq * v
    return r


NMAX = 80
T = cheb_shift(NMAX)
allok = True; worst_min = None; lin_ok = True; strict_ok = True
for n in range(2, NMAX + 1):
    m = n - 1
    d = [[Fr(n - k, n) * v for v in T[m - k]] for k in range(0, m + 1)] + [[Fr(0)], [Fr(0)]]     # d_0..d_m, d_n = d_{n+1} = 0
    D = {}
    for j in range(1, n + 1):
        D[j] = padd(padd(d[j - 1], d[j], -2), d[j + 1])
    for j in range(1, n + 1):
        if any(v < 0 for v in D[j]): allok = False
        if j <= m and D[j][0] != 0: allok = False
    if [v for v in D[m] if v != 0] != [Fr(2, n)] or D[m][1] != Fr(2, n): allok = False          # D_m = (2/n) u
    if [v for v in D[n] if v != 0] != [Fr(1, n)] or D[n][0] != Fr(1, n): allok = False          # D_n = 1/n
    if D[1][1] != Fr(2 * (3 * n - 5), n): lin_ok = False
    if not D[1][1] > 0: strict_ok = False
    if n in (2, 3, 4, 5):
        print(f"    n={n}: " + "; ".join(f"D_{j}(u) = {[str(v) for v in D[j] if True][:n + 1]}" for j in range(1, n + 1)))
print(f"[6] u = cosh(tau)-1 certificate, n = 2..{NMAX}: all D_j in Q>=0[u], zero constant term for j <= m, "
      f"D_m = (2/n)u, D_n = 1/n: {allok};  [u^1] D_1 == 2(3n-5)/n: {lin_ok};  [u^1] D_1 > 0: {strict_ok}")

# ---- 7 ---------------------------------------------------------------------------------------------------------
def laurent_cosh(l):
    """cosh(l tau) as dict exponent -> coeff in x = e^tau."""
    if l == 0:
        return {0: Fr(1)}
    return {l: Fr(1, 2), -l: Fr(1, 2)}


def ladd(p, q, cq=1):
    r = dict(p)
    for e, v in q.items():
        r[e] = r.get(e, Fr(0)) + cq * v
    return {e: v for e, v in r.items() if v != 0}


def lscale(p, c):
    return {e: c * v for e, v in p.items() if c * v != 0}


bad = 0
for n in range(2, 41):
    m = n - 1
    d = [lscale(laurent_cosh(m - k), Fr(n - k, n)) for k in range(0, m + 1)] + [{}, {}]
    D = {j: ladd(ladd(d[j - 1], d[j], -2), d[j + 1]) for j in range(1, n + 1)}
    for k in range(0, n):   # coefficient of w^k (and w^-k) on both sides
        rhs = {}
        for j in range(k + 1, n + 1):
            rhs = ladd(rhs, D[j], j - k)
        bad += (rhs != d[k])
        # split off the j = n term: (n-k) D_n = (n-k)/n = Fejer coefficient c_k
        fe = {0: Fr(n - k, n)}
        rest = {}
        for j in range(k + 1, m + 1):
            rest = ladd(rest, D[j], j - k)
        bad += (ladd(rest, fe) != d[k])
print(f"[7] V_inf == sum_(j=1..n) D_j S_(j-1) == F_n + sum_(j=1..m) D_j S_(j-1) as Laurent polynomials in (e^tau, e^(i theta)), "
      f"n = 2..40: violations = {bad}")

# ---- 8 ---------------------------------------------------------------------------------------------------------
bad = 0
for m in range(1, 81):
    def g(k):
        k %= 2 * m
        if k > m: k -= 2 * m
        return laurent_cosh(m - abs(k))
    twocosh = {1: Fr(1), -1: Fr(1)}
    def lmul(p, q):
        r = {}
        for e1, v1 in p.items():
            for e2, v2 in q.items():
                r[e1 + e2] = r.get(e1 + e2, Fr(0)) + v1 * v2
        return {e: v for e, v in r.items() if v != 0}
    rhs0 = lscale(lmul({1: Fr(1), -1: Fr(-1)}, {m: Fr(1), -m: Fr(-1)}), Fr(-1, 2))     # -2 sinh(tau) sinh(m tau)
    for k in range(0, 2 * m):
        lhs = ladd(ladd(g(k - 1), g(k + 1)), lmul(twocosh, g(k)), -1)
        bad += (lhs != (rhs0 if k == 0 else {}))
    # principal-submatrix claim: for j,l in {0..m}, circulant entry g(j-l mod 2m) equals cosh((m-|j-l|) tau)
    for j in range(0, m + 1):
        for l in range(0, m + 1):
            bad += (g(j - l) != laurent_cosh(m - abs(j - l)))
print(f"[8] circulant resolvent identity on Z_2m and principal-submatrix entries, m = 1..80: violations = {bad}")

# ---- 9 ---------------------------------------------------------------------------------------------------------
mp.mp.dps = 50
worst = mp.mpf(0); worstS = mp.mpf(0); worstF = mp.mpf(0)
rnd = random.Random(7)
for n in (2, 3, 4, 5, 8, 13, 30):
    m = n - 1
    for _ in range(20):
        u = mp.mpc(rnd.uniform(-2, 2), rnd.uniform(-2, 2)); v = mp.mpc(rnd.uniform(-2, 2), rnd.uniform(-2, 2))
        Ppoly = abs(u) ** (2 * m) + abs(v) ** (2 * m) + 2 * sum((1 - mp.mpf(k) / n) * (abs(u) ** (2 * (m - k)) + abs(v) ** (2 * (m - k))) * mp.re(u ** k * mp.conj(v) ** k) for k in range(1, m + 1))
        tau = mp.log(abs(u) / abs(v)); th = mp.arg(u) - mp.arg(v)
        Vinf = mp.cosh(m * tau) + 2 * sum((1 - mp.mpf(k) / n) * mp.cosh((m - k) * tau) * mp.cos(k * th) for k in range(1, m + 1))
        worst = max(worst, abs(Ppoly - 2 * (abs(u) * abs(v)) ** m * Vinf) / (abs(u) ** (2 * m) + abs(v) ** (2 * m)))
        thr = mp.mpf(rnd.uniform(0.01, 6.2))
        for j in (1, 2, n, n + 3):
            S = (mp.sin(j * thr / 2) / mp.sin(thr / 2)) ** 2
            S2 = j + 2 * sum((j - k) * mp.cos(k * thr) for k in range(1, j))
            worstS = max(worstS, abs(S - S2))
        Fn = 1 + 2 * sum((1 - mp.mpf(k) / n) * mp.cos(k * thr) for k in range(1, n))
        worstF = max(worstF, abs(Fn - (mp.sin(n * thr / 2) / mp.sin(thr / 2)) ** 2 / n))
print(f"[9] (mpmath 50 digits) max rel. |P_poly(u,v) - 2|uv|^m V_inf(log|u/v|, arg u - arg v)| = {mp.nstr(worst, 3)};  "
      f"max |S_(j-1) closed form - cosine sum| = {mp.nstr(worstS, 3)};  max |F_n closed - sum| = {mp.nstr(worstF, 3)}")
print(f"done in {time.time() - t0:.1f} s")
