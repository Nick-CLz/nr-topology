#!/usr/bin/env python3
"""Referee F2-squares, part 1: the elementary proof (Proposition "elementary", Section 5.4).

Parts A-G, J and K are EXACT (sympy polynomial identities, Python Fractions / integers, Sturm sequences).
Part I is NUMERICAL (mpmath, 40 digits).

   A  ratio of consecutive coefficients          F  identity (IF) and the summation by parts
   B  closed formulas for g_k and g_k-g_{k+1}     G  integrating factor, exponents
   C  the same against the definition            J  Sturm tests of (IF)>=0 and of the bound (integer exponents)
   D  signs of r and q                           K  the integer cases lambda=j+1, N=m-j, m<=60
   E  the chain g_0>=...>=g_N>0                  I  the bound, the bound for Q_j, the quantitative inequality

Run:  python3 F2-squares_elementary.py            (all parts, about 40 s of CPU)
      python3 F2-squares_elementary.py A B C      (selected parts)
No files are read or written.
"""
import sys
import time
from fractions import Fraction as Fr

import sympy as sp

FAILS = []


def check(cond, msg):
    if not cond:
        FAILS.append(msg)
        print("   *** FAIL:", msg)
    return cond


# ----------------------------------------------------------------------------
# exact helpers
# ----------------------------------------------------------------------------
def poch(a, s):
    r = Fr(1)
    for u in range(s):
        r *= (a + u)
    return r


def fact(s):
    r = 1
    for u in range(2, s + 1):
        r *= u
    return r


def A_coeffs(N, lam):
    """A_k = (lam+1)_{N-k}/(N-k)! * (lam)_{N+k}/(N+k)!, k=0..N, and A_{N+1}=0 (from the definition)."""
    A = [poch(lam + 1, N - k) / fact(N - k) * poch(lam, N + k) / fact(N + k) for k in range(N + 1)]
    A.append(Fr(0))
    return A


def g_from_definition(N, lam):
    A = A_coeffs(N, lam)
    rho = Fr(lam - 1) / (N * (N + lam))
    return [A[k] - A[k + 1] - rho * (k * A[k] + (k + 1) * A[k + 1]) for k in range(N + 1)], A, rho


def r_poly(N, k):
    j = N - k
    return j**3 + k * j**2 - (2 * k + 1) * j + k * (k + 1) * (2 * k + 1)


def q_poly(N, k):
    return N * N - (3 * k + 1) * N + k * (2 * k + 1) * (k + 2)


LAMS = [Fr(101, 100), Fr(11, 10), Fr(3, 2), Fr(2), Fr(5, 2), Fr(3), Fr(7, 2), Fr(4), Fr(5), Fr(13, 2),
        Fr(10), Fr(41, 3), Fr(100), Fr(1000001, 1000000), Fr(10**6)]


# ----------------------------------------------------------------------------
def part_A():
    print("A. ratio A_{k+1}/A_k = (N-k)(N+k+lam)/((N-k+lam)(N+k+1))   [EXACT]")
    lam = sp.symbols('lam')
    # symbolic in lam, all 0<=k<=N<=14
    cnt = 0
    for N in range(1, 15):
        A = [sp.rf(lam + 1, N - k) / sp.factorial(N - k) * sp.rf(lam, N + k) / sp.factorial(N + k)
             for k in range(N + 1)] + [sp.Integer(0)]
        for k in range(N + 1):
            lhs = sp.cancel(A[k + 1] / A[k] - sp.Integer(N - k) * (N + k + lam) / ((N - k + lam) * (N + k + 1)))
            check(lhs == 0, "ratio N=%d k=%d" % (N, k))
            cnt += 1
    print("   symbolic in lam for 1<=N<=14, 0<=k<=N (k=N gives A_{N+1}=0): %d cases" % cnt)
    # fully symbolic through Gamma functions
    N, k = sp.symbols('N k', positive=True)
    Ak = sp.gamma(lam + 1 + N - k) / sp.gamma(lam + 1) / sp.gamma(N - k + 1) * sp.gamma(lam + N + k) / sp.gamma(lam) / sp.gamma(N + k + 1)
    Ak1 = Ak.subs(k, k + 1)
    d = sp.simplify(sp.gammasimp(Ak1 / Ak) - (N - k) * (N + k + lam) / ((N - k + lam) * (N + k + 1)))
    check(d == 0, "ratio (Gamma form)")
    print("   Gamma-function form, symbolic N,k,lam: difference =", d)


def part_B():
    print("B. closed formula for g_k and for g_k - g_{k+1}   [EXACT, polynomial identities in N,k,lam]")
    N, k, lam = sp.symbols('N k lam')
    rho = (lam - 1) / (N * (N + lam))
    ratio = lambda kk: (N - kk) * (N + kk + lam) / ((N - kk + lam) * (N + kk + 1))
    # g_k / A_k from the definition:
    gk_over_Ak = 1 - ratio(k) - rho * (k + (k + 1) * ratio(k))
    claimed = (N + k + 1 + rho * k * (2 * k**2 + 2 * k - N)) / ((N - k + lam) * (N + k + 1))
    d1 = sp.cancel(sp.together(gk_over_Ak - claimed))
    check(d1 == 0, "g_k closed formula")
    print("   g_k/A_k - [N+k+1+rho k(2k^2+2k-N)]/((N-k+lam)(N+k+1)) =", d1)
    # the same as a polynomial identity after multiplication by N(N+lam):
    # (rho is a rational function, so cancel before expanding)
    lhs = sp.expand(sp.cancel(N * (N + lam) * ((1 - rho * k) * (N - k + lam) * (N + k + 1) - (N - k) * (N + k + lam) * (1 + rho * (k + 1)))))
    rhs = sp.expand(N * (N + lam) * (N + k + 1) + (lam - 1) * k * (2 * k**2 + 2 * k - N))
    check(sp.expand(lhs - rhs) == 0, "g_k polynomial identity")
    print("   polynomial form (times N(N+lam)): difference =", sp.expand(lhs - rhs))
    # g_k - g_{k+1}:
    gk1_over_Ak = ratio(k) * claimed.subs(k, k + 1)
    j = N - k
    r = j**3 + k * j**2 - (2 * k + 1) * j + k * (k + 1) * (2 * k + 1)
    q = N**2 - (3 * k + 1) * N + k * (2 * k + 1) * (k + 2)
    claimed2 = 2 * (k + 1) * rho * (r + (lam - 1) * q) / ((N - k + lam) * (N + k + 1) * (N - k - 1 + lam) * (N + k + 2))
    d2 = sp.cancel(sp.together(claimed - gk1_over_Ak - claimed2))
    check(d2 == 0, "g_k-g_{k+1} closed formula")
    print("   (g_k-g_{k+1})/A_k - 2(k+1) rho [r+(lam-1)q]/(...) =", d2)
    # polynomial form: E_k D_{k+1} - F_k E_{k+1} = 2(k+1) rho [r+(lam-1) q], times N(N+lam)
    E = lambda kk: N + kk + 1 + rho * kk * (2 * kk**2 + 2 * kk - N)
    X = sp.expand(sp.cancel(N * (N + lam) * (E(k) * (N - k - 1 + lam) * (N + k + 2) - (N - k) * (N + k + lam) * E(k + 1))))
    Y = sp.expand(2 * (k + 1) * (lam - 1) * (r + (lam - 1) * q))
    check(sp.expand(X - Y) == 0, "g_k-g_{k+1} polynomial identity")
    print("   polynomial form (times N(N+lam)): difference =", sp.expand(X - Y))
    # alternative form of q in j=N-k found by the referee: q = j^2-(k+1)j+k(k+1)(2k+1)
    jj = sp.symbols('j')
    q_alt = jj**2 - (k + 1) * jj + k * (k + 1) * (2 * k + 1)
    check(sp.expand(q.subs(N, jj + k) - q_alt) == 0, "q in terms of j")
    print("   q = j^2-(k+1)j+k(k+1)(2k+1) with j=N-k:", sp.expand(q.subs(N, jj + k) - q_alt) == 0)
    # discriminant of q in N
    disc = sp.expand((3 * k + 1)**2 - 4 * k * (2 * k + 1) * (k + 2))
    check(sp.expand(disc - (1 - 2 * k - 11 * k**2 - 8 * k**3)) == 0, "discriminant")
    print("   discriminant of q in N:", disc, "=", sp.factor(disc))


def part_C():
    print("C. closed formulas against the DEFINITION of g_k (Fractions), incl. k=N, k=N-1, N=1   [EXACT]")
    cnt = 0
    for lam in LAMS:
        for N in range(1, 41):
            g, A, rho = g_from_definition(N, lam)
            for k in range(N + 1):
                cl = A[k] * (N + k + 1 + rho * k * (2 * k * k + 2 * k - N)) / ((N - k + lam) * (N + k + 1))
                check(cl == g[k], "g_k N=%d k=%d lam=%s" % (N, k, lam))
                cnt += 1
            check(g[N] == A[N] * (N + 1) / (N + lam), "g_N N=%d lam=%s" % (N, lam))
            for k in range(N):
                cl = (2 * (k + 1) * rho * A[k] * (r_poly(N, k) + (lam - 1) * q_poly(N, k))
                      / ((N - k + lam) * (N + k + 1) * (N - k - 1 + lam) * (N + k + 2)))
                check(cl == g[k] - g[k + 1], "g_k-g_{k+1} N=%d k=%d lam=%s" % (N, k, lam))
                cnt += 1
    print("   %d comparisons for 1<=N<=40 and %d rational lam in [1+1e-6, 1e6]" % (cnt, len(LAMS)))
    g, A, rho = g_from_definition(1, Fr(5, 2))
    print("   N=1, lam=5/2: A =", A[:2], " rho =", rho, " g =", g, " (g_0 = g_1, as r=q=0)")


def part_D():
    print("D. signs of r and q for all 0<=k<=N-1   [EXACT integers]")
    print("   smallest cases (N,k,j): r, q")
    for N in range(1, 5):
        print("   ", "; ".join("(%d,%d,%d): r=%d q=%d" % (N, k, N - k, r_poly(N, k), q_poly(N, k)) for k in range(N)))
    # pure Python integers
    NMAX1 = 1200
    zr, zq, mr, mq = [], [], None, None
    cnt = 0
    for N in range(1, NMAX1 + 1):
        for k in range(N):
            r = r_poly(N, k)
            q = q_poly(N, k)
            cnt += 1
            if r <= 0:
                zr.append((N, k, r))
            if q <= 0:
                zq.append((N, k, q))
    check(all(v == 0 for (_, _, v) in zr) and all(v == 0 for (_, _, v) in zq), "negative r or q")
    print("   Python integers, 1<=N<=%d (%d pairs): r<=0 at %s ; q<=0 at %s" % (NMAX1, cnt, zr, zq))
    # numpy int64 for a much larger range (values stay below 2^63: r < 4 N^3, q < 3 N^3)
    import numpy as np
    NMAX2 = 12000
    assert 4 * NMAX2**3 < 2**62
    bad = 0
    minr = minq = None
    total = 0
    for N in range(1, NMAX2 + 1):
        k = np.arange(N, dtype=np.int64)
        j = N - k
        r = j**3 + k * j**2 - (2 * k + 1) * j + k * (k + 1) * (2 * k + 1)
        q = N * N - (3 * k + 1) * N + k * (2 * k + 1) * (k + 2)
        total += N
        if N >= 2:
            if r.min() <= 0 or q.min() <= 0:
                bad += 1
        else:
            if r.min() < 0 or q.min() < 0:
                bad += 1
    check(bad == 0, "numpy sign check")
    print("   numpy int64, 1<=N<=%d (%d pairs): r>0 and q>0 for all N>=2, r=q=0 for N=1: %s" % (NMAX2, total, bad == 0))
    # the two cases of the paper's argument for r, k>=1:  j<=k(k+1)  and  j>k(k+1)
    ok = True
    for k in range(1, 60):
        for j in range(1, 4000):
            if j <= k * (k + 1):
                ok &= (2 * k + 1) * j <= k * (k + 1) * (2 * k + 1)
            else:
                ok &= (j >= 3) and (j * j + k * j > 2 * k + 1)
    check(ok, "case split for r")
    print("   the case split used for r (k>=1): both sub-claims hold for 1<=k<60, 1<=j<4000:", ok)


def part_E():
    print("E. the chain g_0>=g_1>=...>=g_N>0 from the definition   [EXACT]")
    cnt = 0
    eq_cases = []
    NMAX_E = 60
    for lam in LAMS:
        for N in range(1, NMAX_E + 1):
            g, A, rho = g_from_definition(N, lam)
            check(g[N] > 0, "g_N>0 N=%d lam=%s" % (N, lam))
            for k in range(N):
                check(g[k] >= g[k + 1], "chain N=%d k=%d lam=%s" % (N, k, lam))
                if g[k] == g[k + 1]:
                    eq_cases.append((N, k))
            cnt += 1
    print("   1<=N<=%d, %d rational lam: %d chains verified; equality g_k=g_{k+1} only at (N,k) in %s"
          % (NMAX_E, len(LAMS), cnt, sorted(set(eq_cases))))
    # lam=1 (rho=0): g_k = 1 for all k
    g, A, rho = g_from_definition(7, Fr(1))
    print("   lam=1, N=7 (not covered by the proposition): rho =", rho, " g =", [str(x) for x in g])


# Laurent polynomials in w = exp(i theta/2): dict exponent -> Fraction (possibly times i, tracked separately)
def lmul(a, b):
    c = {}
    for e1, v1 in a.items():
        for e2, v2 in b.items():
            c[e1 + e2] = c.get(e1 + e2, 0) + v1 * v2
    return {e: v for e, v in c.items() if v != 0}


def ladd(a, b, sb=1):
    c = dict(a)
    for e, v in b.items():
        c[e] = c.get(e, 0) + sb * v
    return {e: v for e, v in c.items() if v != 0}


def part_F():
    print("F. identity (IF) and the summation by parts, as Laurent polynomials in w=e^{i theta/2}   [EXACT]")
    # cos(k th) = (w^{2k}+w^{-2k})/2 ; sin(x) -> we store  2i*sin, i.e. 2i sin((k+1/2) th) = w^{2k+1}-w^{-2k-1}
    cnt = 0
    for lam in [Fr(11, 10), Fr(2), Fr(7, 2), Fr(5), Fr(41, 3)]:
        for N in range(1, 26):
            g, A, rho = g_from_definition(N, lam)
            T = {0: A[0]}
            for k in range(1, N + 1):
                T[2 * k] = A[k]
                T[-2 * k] = A[k]
            # T'(theta): d/dtheta w^e = (i e/2) w^e  ->  store  T'/i
            Tp_over_i = {e: Fr(e, 2) * v for e, v in T.items() if e != 0}
            cos_half = {1: Fr(1, 2), -1: Fr(1, 2)}
            two_i_sin_half = {1: Fr(1), -1: Fr(-1)}
            # 2i * [rho cos(th/2) T' + sin(th/2) T] = 2i*rho*cos*T' + (2i sin) T = -2 rho cos (T'/i) + (2i sin) T
            lhs = ladd(lmul({e: -2 * rho * v for e, v in cos_half.items()}, Tp_over_i), lmul(two_i_sin_half, T))
            rhs = {}
            for k in range(N + 1):
                rhs = ladd(rhs, {2 * k + 1: g[k], -(2 * k + 1): -g[k]})
            check(lhs == rhs, "(IF) N=%d lam=%s" % (N, lam))
            # summation by parts: (2 sin(th/2)) * sum g_k sin((k+1/2)th) = g_0 - sum_{k=1}^N (g_{k-1}-g_k) cos k th - g_N cos (N+1) th
            # (2i sin(th/2)) * (2i * sum g_k sin(..)) = -2 * [2 sin * sum g sin]
            left = lmul(two_i_sin_half, rhs)
            right = {0: g[0]}
            for k in range(1, N + 1):
                right = ladd(right, {2 * k: (g[k - 1] - g[k]) / 2, -2 * k: (g[k - 1] - g[k]) / 2}, -1)
            right = ladd(right, {2 * (N + 1): g[N] / 2, -2 * (N + 1): g[N] / 2}, -1)
            check(left == {e: -2 * v for e, v in right.items()}, "summation by parts N=%d lam=%s" % (N, lam))
            # value of the lower bound g_0 - sum (g_{k-1}-g_k) - g_N
            check(g[0] - sum(g[k - 1] - g[k] for k in range(1, N + 1)) - g[N] == 0, "telescoping")
            cnt += 1
    print("   (IF) and the summation by parts (with the last term -g_N cos(N+1)theta) hold for %d pairs (N<=25, 5 lam)" % cnt)


def part_G():
    print("G. the integrating factor   [EXACT, symbolic]")
    th, rho = sp.symbols('theta rho', positive=True)
    T = sp.Function('T')
    lhs = sp.diff(sp.cos(th / 2)**(-2 / rho) * T(th), th)
    rhs = sp.cos(th / 2)**(-2 / rho - 1) / rho * (rho * sp.cos(th / 2) * sp.diff(T(th), th) + sp.sin(th / 2) * T(th))
    d = sp.simplify(lhs - rhs)
    check(d == 0, "integrating factor")
    print("   d/dtheta[cos(theta/2)^(-2/rho) T] - cos(theta/2)^(-2/rho-1)/rho*[rho cos(theta/2) T' + sin(theta/2) T] =", d)
    N, lam, j, m = sp.symbols('N lam j m', positive=True)
    e1 = sp.simplify((2 / ((lam - 1) / (N * (N + lam)))) - 2 * N * (N + lam) / (lam - 1))
    e2 = sp.simplify((2 * N * (N + lam) / (lam - 1)).subs({lam: j + 1, N: m - j}) - 2 * (m + 1) * (m - j) / j)
    check(e1 == 0 and e2 == 0, "exponents")
    print("   2/rho - 2N(N+lam)/(lam-1) =", e1, ";  with lam=j+1, N=m-j:  exponent - 2n(m-j)/j =", e2)


def sturm_count(coeffs, a, b):
    """number of distinct real roots of the polynomial (list of Fractions, low degree first) in (a,b];
    plain Sturm chain with exact Fractions."""
    def trim(p):
        while p and p[-1] == 0:
            p = p[:-1]
        return p

    def rem(p, q):
        p = p[:]
        while len(p) >= len(q) and p:
            c = p[-1] / q[-1]
            sh = len(p) - len(q)
            for i_, v in enumerate(q):
                p[i_ + sh] -= c * v
            p = trim(p)
        return p

    def ev(p, x):
        r = Fr(0)
        for c in reversed(p):
            r = r * x + c
        return r

    p0 = trim(coeffs[:])
    p1 = trim([i_ * c for i_, c in enumerate(p0)][1:])
    chain = [p0, p1]
    while chain[-1]:
        r = rem(chain[-2], chain[-1])
        if not r:
            break
        chain.append([-c for c in r])
    def var(x):
        s = [ev(p, x) for p in chain if p]
        s = [v for v in s if v != 0]
        return sum(1 for u, v in zip(s, s[1:]) if (u > 0) != (v > 0))
    return var(a) - var(b)


def part_J():
    print("J. exact tests of the two inequalities by Sturm sequences   [EXACT]")
    # (1) P(x) = sum_k g_k * sin((k+1/2)th)/sin(th/2), a polynomial in x=cos(th): W_k(x)=1+2 sum_{l<=k} T_l(x).
    #     Claim of the proof: P>=0 on [-1,1]  (this is (IF) divided by sin(theta/2)).
    def cheb_T(nmax):
        Ts = [[Fr(1)], [Fr(0), Fr(1)]]
        for n in range(2, nmax + 1):
            a = [Fr(0)] + [2 * c for c in Ts[-1]]
            b = Ts[-2] + [Fr(0)] * (len(a) - len(Ts[-2]))
            Ts.append([u - v for u, v in zip(a, b)])
        return Ts
    Ts = cheb_T(40)
    cnt = 0
    for lam in [Fr(11, 10), Fr(2), Fr(3), Fr(9, 2)]:
        for N in range(1, 19):
            g, A, rho = g_from_definition(N, lam)
            P = [Fr(0)] * (N + 1)
            for k in range(N + 1):
                P[0] += g[k]
                for l in range(1, k + 1):
                    for d_, c in enumerate(Ts[l]):
                        P[d_] += 2 * g[k] * c
            # P>=0 on [-1,1]  <=>  P + eps has no root in [-1,1] for every small eps>0.  We test: P(0 test points)>0
            # and  P has no sign change: count roots of P in (-1,1) with multiplicity parity via squarefree part.
            # Simpler exact certificate: P(x) - c has no real root in (-2,1] for c = -min-bound?  We use:
            # the number of distinct roots of P in (-1,1) and the sign of P at rational points between.
            nroots = sturm_count(P, Fr(-1), Fr(1))
            # evaluate at -1, 1 and at 2001 rational points
            vals_ok = all(sum(c * Fr(i_, 1000)**d_ for d_, c in enumerate(P)) >= 0 for i_ in range(-1000, 1001, 20))
            check(vals_ok, "P>=0 at sample points N=%d lam=%s" % (N, lam))
            # P(1) = sum g_k (2k+1) > 0 ; P(-1) = sum (-1)^k g_k >= 0
            check(sum((-1)**k * g[k] for k in range(N + 1)) >= 0, "alternating sum")
            # roots in (-1,1]: by the proof P>0 on (-1,1) would follow if no roots there
            check(nroots == 0 or sum(c * (-1)**d_ for d_, c in enumerate(P)) == 0, "roots of P in (-1,1] N=%d lam=%s: %d" % (N, lam, nroots))
            if nroots != 0:
                # the only admissible root is none in (-1,1]; report
                print("      note: N=%d lam=%s: %d root(s) of P in (-1,1]" % (N, lam, nroots))
            cnt += 1
    print("   P(x)=sum g_k W_k(x) has no zero in (-1,1] and is >=0 at 101 rational points: %d pairs (N<=18, 4 lam)" % cnt)
    # (2) the bound itself when 1/rho = N(N+lam)/(lam-1) is an integer E:  T(w) - T(0) w^E >= 0 on [0,1], w=cos^2(theta/2).
    #     T as a polynomial in t=1-w via Chebyshev: cos(k theta)=T_k(1-2t).
    def T_in_w(N, lam):
        A = A_coeffs(N, lam)
        # polynomial in x=cos(theta): A_0 + 2 sum A_k T_k(x), then x = 2w-1
        px = [Fr(0)] * (N + 1)
        px[0] += A[0]
        for k in range(1, N + 1):
            for d_, c in enumerate(Ts[k]):
                px[d_] += 2 * A[k] * c
        # substitute x = 2w-1
        res = [Fr(0)]
        for c in reversed(px):
            # res = res*(2w-1) + c
            new = [Fr(0)] * (len(res) + 1)
            for d_, v in enumerate(res):
                new[d_] -= v
                new[d_ + 1] += 2 * v
            new[0] += c
            res = new
        while len(res) > 1 and res[-1] == 0:
            res = res[:-1]
        return res
    cnt = 0
    for lam in [Fr(2), Fr(3), Fr(3, 2), Fr(4)]:
        for N in range(1, 9):
            E = Fr(N) * (N + lam) / (lam - 1)
            if E.denominator != 1 or E > 90:
                continue
            E = int(E)
            Tw = T_in_w(N, lam)
            T0 = sum(Tw)  # w=1
            D = Tw + [Fr(0)] * (E + 1 - len(Tw))
            D[E] -= T0
            # D(1)=0 always (equality at theta=0). Divide by (1-w) and test that the quotient has no root in (0,1).
            # synthetic division by (w-1):
            q = [Fr(0)] * (len(D) - 1)
            carry = Fr(0)
            for d_ in range(len(D) - 1, 0, -1):
                carry = D[d_] + carry
                q[d_ - 1] = carry
            check(D[0] + carry == 0, "D(1)=0")
            # D = (w-1) q ;  D>=0 on [0,1]  <=>  q<=0 on [0,1]
            nr = sturm_count(q, Fr(0), Fr(1))
            mid = sum(c * Fr(1, 2)**d_ for d_, c in enumerate(q))
            q1 = sum(q)
            check(mid < 0, "sign of quotient at 1/2")
            # roots in (0,1]: allow a root at w=1 only if q(1)=0 (then double zero at theta=0)
            check(nr == 0 or (nr == 1 and q1 == 0), "bound N=%d lam=%s: roots %d" % (N, lam, nr))
            cnt += 1
            print("   lam=%s N=%d exponent 1/rho=%d: [T(w)-T(0)w^E]/(w-1) <0 at 1/2, roots in (0,1]: %d, value at w=1: %s"
                  % (lam, N, E, nr, q1))
    print("   bound verified exactly (as a polynomial inequality in w=cos^2(theta/2)) in %d cases" % cnt)


def part_I():
    print("I. the lower bound, the bound for Q_j, and the quantitative form of the cosine theorem   [NUMERICAL, 40 digits]")
    import mpmath as mp
    mp.mp.dps = 40

    def T_val(A, N, th):
        return A[0] + 2 * mp.fsum(A[k] * mp.cos(k * th) for k in range(1, N + 1))

    worst = mp.mpf(10)
    cnt = 0
    grid = [mp.pi * mp.mpf(i_) / 400 for i_ in range(0, 401)] + [mp.pi * (1 - mp.mpf(10)**(-e)) for e in range(3, 12)]
    lam_list = [Fr(1001, 1000), Fr(11, 10), Fr(3, 2), Fr(2), Fr(27, 10), Fr(3), Fr(5), Fr(12), Fr(100)]
    for lam in lam_list:
        for N in [1, 2, 3, 4, 5, 7, 10, 15, 24]:
            A = [mp.mpf(a.numerator) / a.denominator for a in A_coeffs(N, lam)]
            rho = mp.mpf((lam - 1).numerator) / (lam - 1).denominator / (N * (N + mp.mpf(lam.numerator) / lam.denominator))
            T0 = T_val(A, N, mp.mpf(0))
            for ig, th in enumerate(grid):
                lhs = T_val(A, N, th)
                # at theta=pi exactly the bound is 0 (cos(pi/2)=0, exponent 2/rho>0); avoid the rounding of cos(pi/2)
                rhs = mp.mpf(0) if ig == 400 else T0 * mp.cos(th / 2)**(2 / rho)
                # relative slack; must be >= 0 up to rounding
                sl = (lhs - rhs) / T0
                if sl < worst:
                    worst = sl
                check(sl > -mp.mpf(10)**(-30), "bound fails N=%d lam=%s th=%s" % (N, lam, mp.nstr(th, 8)))
                cnt += 1
    print("   T(theta) >= T(0) cos(theta/2)^(2N(N+lam)/(lam-1)): %d points, min of (T - bound)/T(0) = %s" % (cnt, mp.nstr(worst, 5)))
    # near theta=0: second-order comparison  T(theta) = T(0) - c2 theta^2 ...,  bound = T(0)(1 - theta^2/(4 rho) ...)
    print("   curvature at 0:  -T''(0)/T(0)  vs  1/(2 rho)  (the bound needs  -T''(0)/T(0) <= 1/(2 rho)):")
    for lam, N in [(Fr(2), 3), (Fr(5), 10), (Fr(11, 10), 6), (Fr(100), 4)]:
        A = A_coeffs(N, lam)
        T0 = A[0] + 2 * sum(A[1:N + 1])
        T2 = 2 * sum(k * k * A[k] for k in range(1, N + 1))
        rho = Fr(lam - 1) / (N * (N + lam))
        check(T2 / T0 <= 1 / (2 * rho), "curvature")
        print("      lam=%s N=%d:  %s  <=  %s" % (lam, N, float(T2 / T0), float(1 / (2 * rho))))
    # the bound for Q_j
    def binom(a, b):
        if b < 0 or b > a:
            return 0
        return fact(a) // (fact(b) * fact(a - b))
    worstQ = mp.mpf(10)
    cnt = 0
    for n in range(2, 26):
        m = n - 1
        for j in range(1, m + 1):
            co = [(n - k) * binom(m - k, j) * binom(m + k, j) for k in range(0, m - j + 1)]
            Q0 = co[0] + 2 * sum(co[1:])
            ex = mp.mpf(2 * n * (m - j)) / j
            # consistency with T: Q_j = (j+1) T_{m-j}^{j+1}
            if j < m:
                A = A_coeffs(m - j, Fr(j + 1))
                check(all((j + 1) * A[k] == co[k] for k in range(m - j + 1)), "Q_j=(j+1)T n=%d j=%d" % (n, j))
            for i_ in range(0, 201):
                th = mp.pi * i_ / 200
                Q = co[0] + 2 * mp.fsum(co[k] * mp.cos(k * th) for k in range(1, m - j + 1))
                c = mp.cos(th / 2)
                if i_ == 200:
                    c = mp.mpf(0)
                b = Q0 * (c**ex if not (ex == 0) else mp.mpf(1))  # convention 0^0 = 1 for j=m, theta=pi
                sl = (Q - b) / Q0
                worstQ = min(worstQ, sl)
                check(sl > -mp.mpf(10)**(-30), "Q bound n=%d j=%d" % (n, j))
                cnt += 1
    print("   Q_j(theta) >= Q_j(0) cos(theta/2)^(2n(m-j)/j), 2<=n<=25, 1<=j<=m: %d points, min slack/Q_j(0) = %s"
          % (cnt, mp.nstr(worstQ, 5)))
    # quantitative cosine theorem, with exact a_j (divided differences) for rational-valued phi
    def divided_differences(nodes, vals):
        dd = list(vals)
        out = [dd[0]]
        for lev in range(1, len(nodes)):
            dd = [(dd[i_ + 1] - dd[i_]) / (nodes[i_ + lev] - nodes[i_]) for i_ in range(len(dd) - 1)]
            out.append(dd[0])
        return out
    worstC = mp.mpf(10)
    cnt = 0
    for n in [2, 3, 4, 6, 9, 13]:
        m = n - 1
        nodes = [Fr((m - i_)**2) for i_ in range(m + 1)]
        phis = {
            "1/(1+nu)": lambda v: Fr(1) / (1 + v),
            "(m^2-nu)^3": lambda v: (m * m - v)**3,
            "(m^2-nu)^m": lambda v: (m * m - v)**m,
            "1/(1+nu)^2 + 3": lambda v: Fr(1) / (1 + v)**2 + 3,
            "(m^2+1-nu)^(2m)": lambda v: (m * m + 1 - v)**(2 * m),
        }
        for name, phi in phis.items():
            dd = divided_differences(nodes, [phi(v) for v in nodes])
            a = [(-1)**j * dd[j] for j in range(m + 1)]
            check(all(x >= 0 for x in a), "a_j>=0 for %s n=%d" % (name, n))
            Qco = [[(n - k) * binom(m - k, j) * binom(m + k, j) for k in range(0, m + 1)] for j in range(m + 1)]
            # exact check of the decomposition (eq:decomp), coefficient by coefficient
            for k in range(0, m + 1):
                lhs = Fr(n - k, n) * phi(Fr(k * k))
                rhs = sum(fact(j)**2 * a[j] * Qco[j][k] for j in range(m + 1)) / n
                check(lhs == rhs, "decomp %s n=%d k=%d" % (name, n, k))
            Q0 = [Qco[j][0] + 2 * sum(Qco[j][1:]) for j in range(m + 1)]
            for i_ in range(0, 101):
                th = mp.pi * i_ / 100
                lhs = mp.fsum((1 if k == 0 else 2) * mp.mpf(n - k) / n * mp.mpf(phi(Fr(k * k)).numerator) / phi(Fr(k * k)).denominator
                              * mp.cos(k * th) for k in range(0, m + 1))
                c = mp.cos(th / 2) if i_ < 100 else mp.mpf(0)
                rhs = mp.mpf(0)
                for j in range(1, m + 1):
                    ex = mp.mpf(2 * n * (m - j)) / j
                    aj = mp.mpf(a[j].numerator) / a[j].denominator
                    rhs += fact(j)**2 * aj * Q0[j] * (mp.mpf(1) if j == m else c**ex) / n
                scale = mp.fsum(mp.mpf(n - k) / n * abs(mp.mpf(phi(Fr(k * k)).numerator) / phi(Fr(k * k)).denominator) for k in range(m + 1))
                sl = (lhs - rhs) / scale
                worstC = min(worstC, sl)
                check(sl > -mp.mpf(10)**(-28), "quantitative %s n=%d theta=%s" % (name, n, mp.nstr(th, 6)))
                cnt += 1
    print("   quantitative inequality after the proof (5 functions phi, n in {2,3,4,6,9,13}; (eq:decomp) checked exactly):")
    print("      %d points, min relative slack = %s   (j=m term taken as the constant m!^2 a_m, i.e. 0^0=1 at theta=pi)" % (cnt, mp.nstr(worstC, 5)))


def part_K():
    print("K. the integer cases needed for Q_j (lambda=j+1, N=m-j)   [EXACT]")
    # (1) the chain g_0>=...>=g_N>0 for every 1<=j<=m-1, m<=60 (by the proof this gives Q_j>0 on (-pi,pi))
    cnt = 0
    for m in range(2, 61):
        for j in range(1, m):
            N, lam = m - j, Fr(j + 1)
            g, A, rho = g_from_definition(N, lam)
            check(g[N] > 0 and all(g[k] >= g[k + 1] for k in range(N)), "chain m=%d j=%d" % (m, j))
            check(2 / rho == Fr(2 * (m + 1) * (m - j), j), "exponent m=%d j=%d" % (m, j))
            cnt += 1
    print("   chain g_0>=...>=g_N>0 and 2/rho = 2n(m-j)/j for all 1<=j<m<=60: %d pairs" % cnt)
    # (2) independent of the proof: Q_j as a polynomial in x=cos(theta) has no zero in (-1,1] (Sturm), 1<=j<=m<=22;
    #     j=0: Q_0 = n F_n >= 0 has zeros (not tested here).
    def binom(a, b):
        if b < 0 or b > a:
            return 0
        return fact(a) // (fact(b) * fact(a - b))
    Ts = [[Fr(1)], [Fr(0), Fr(1)]]
    for n_ in range(2, 30):
        a = [Fr(0)] + [2 * c for c in Ts[-1]]
        b = Ts[-2] + [Fr(0)] * (len(a) - len(Ts[-2]))
        Ts.append([u - v for u, v in zip(a, b)])
    cnt = 0
    zero_at_pi = []
    for m in range(1, 23):
        n = m + 1
        for j in range(1, m + 1):
            co = [(n - k) * binom(m - k, j) * binom(m + k, j) for k in range(0, m - j + 1)]
            P = [Fr(0)] * (m - j + 1)
            P[0] += co[0]
            for k in range(1, m - j + 1):
                for d_, c in enumerate(Ts[k]):
                    P[d_] += 2 * co[k] * c
            v1 = sum(P)
            vm1 = sum(c * (-1)**d_ for d_, c in enumerate(P))
            check(v1 > 0 and vm1 >= 0, "Q_j at 0 and pi, m=%d j=%d" % (m, j))
            if vm1 == 0:
                zero_at_pi.append((m, j))
            nr = sturm_count(P, Fr(-1), Fr(1)) if len(P) > 1 else 0
            check(nr == 0, "Q_j has a zero in (-pi,pi): m=%d j=%d" % (m, j))
            cnt += 1
    print("   Sturm: Q_j has no zero for cos(theta) in (-1,1], 1<=j<=m<=22: %d pairs" % cnt)
    print("   Q_j(pi)=0 exactly for (m,j) in", zero_at_pi[:8], "... i.e. only for j=m-1:", all(j == m - 1 for (m, j) in zero_at_pi))


PARTS = [("A", part_A), ("B", part_B), ("C", part_C), ("D", part_D), ("E", part_E), ("F", part_F),
         ("G", part_G), ("J", part_J), ("K", part_K), ("I", part_I)]

if __name__ == "__main__":
    sel = [s.upper() for s in sys.argv[1:]]
    t0 = time.time()
    for name, fn in PARTS:
        if sel and name not in sel:
            continue
        t1 = time.time()
        fn()
        print("   [part %s: %.1f s]" % (name, time.time() - t1))
    print("total time %.1f s" % (time.time() - t0))
    if FAILS:
        print("FAILURES (%d):" % len(FAILS))
        for f in FAILS[:40]:
            print("  ", f)
        sys.exit(1)
    print("ALL CHECKS PASSED")
