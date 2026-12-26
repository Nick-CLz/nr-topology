#!/usr/bin/env python3
"""Referee F2-squares, part 2: Sections 5.0-5.2 (identification Q_j=(j+1)T, the functions G and R,
the recursion proof of the formula for R, Clausen's formula, the inversion lemma).

Everything here is EXACT: Python Fractions for rational lambda, sympy for symbolic lambda / gamma / alpha_s.
The trigonometric sums are converted to polynomials in t=sin^2(theta/2) by the Chebyshev recurrence
(cos k theta = T_k(1-2t)), i.e. independently of the hypergeometric formulas that are being tested.

Run:  python3 F2-squares_hypergeom.py          (all parts, about 40 s)
      python3 F2-squares_hypergeom.py A C      (selected parts)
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
# generic exact helpers (work for Fractions and for sympy expressions)
# ----------------------------------------------------------------------------
def poch(a, s):
    # start from an exact 1 of the right type (never a Python int: int/int would give a float)
    r = sp.Integer(1) if isinstance(a, sp.Basic) else Fr(1)
    for u in range(s):
        r = r * (a + u)
    return r


def fact(s):
    r = 1
    for u in range(2, s + 1):
        r *= u
    return r


def padd(p, q, sq=1):
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else 0) + sq * (q[i] if i < len(q) else 0) for i in range(n)]


def pmul(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a == 0:
            continue
        for j, b in enumerate(q):
            r[i + j] += a * b
    return r


def pscale(p, c):
    return [c * a for a in p]


_CHEB = {}


def cheb_in_t(k):
    """cos(k theta) as a polynomial in t=sin^2(theta/2):  T_k(x), x=1-2t, by the three-term recurrence."""
    if k in _CHEB:
        return _CHEB[k]
    if k == 0:
        r = [Fr(1)]
    elif k == 1:
        r = [Fr(1), Fr(-2)]
    else:
        a = pmul([Fr(2), Fr(-4)], cheb_in_t(k - 1))
        r = padd(a, cheb_in_t(k - 2), -1)
    _CHEB[k] = r
    return r


def cos_sum_in_t(c):
    """sum_{|k|<=N} c[|k|] e^{ik theta} = c0 + 2 sum c_k cos k theta as a polynomial in t."""
    res = [c[0]]
    for k in range(1, len(c)):
        res = padd(res, pscale(cheb_in_t(k), 2 * c[k]))
    return res


def hyp_poly(num, den, deg):
    """coefficients of sum_s prod (num)_s / prod (den)_s / s! * t^s, s=0..deg"""
    out = []
    for s in range(deg + 1):
        v = Fr(1) if not any(isinstance(x, sp.Basic) for x in num + den) else sp.Integer(1)
        for a in num:
            v = v * poch(a, s)
        for b in den:
            v = v / poch(b, s)
        out.append(v / fact(s))
    return out


def peq(p, q, symbolic=False):
    n = max(len(p), len(q))
    for i in range(n):
        d = (p[i] if i < len(p) else 0) - (q[i] if i < len(q) else 0)
        if symbolic:
            d = sp.cancel(sp.together(d))
        if d != 0:
            return False
    return True


LAMS = [Fr(1), Fr(11, 10), Fr(4, 3), Fr(3, 2), Fr(2), Fr(5, 2), Fr(3), Fr(7, 2), Fr(4), Fr(5), Fr(6), Fr(7),
        Fr(22, 3), Fr(10), Fr(101, 7), Fr(40)]


def g_seq(N, lam):
    return [poch(lam, N - k) * poch(lam, N + k) / (fact(N - k) * fact(N + k)) for k in range(N + 1)]


def T_coeffs(N, lam):
    return [poch(lam + 1, N - k) / fact(N - k) * poch(lam, N + k) / fact(N + k) for k in range(N + 1)]


# ----------------------------------------------------------------------------
def part_A():
    print("A. Q_j = (j+1) T_{m-j}^{j+1},  Q_0 = n F_n,  Q_m = n,  T_N^1 = U_N(cos(theta/2))^2   [EXACT]")

    def binom(a, b):
        if b < 0 or b > a:
            return 0
        return fact(a) // (fact(b) * fact(a - b))
    cnt = 0
    NMAX_A = 60
    for n in range(2, NMAX_A + 1):
        m = n - 1
        for j in range(0, m + 1):
            N = m - j
            lam = Fr(j + 1)
            Tc = T_coeffs(N, lam)
            for k in range(0, m + 1):
                qk = (n - k) * binom(m - k, j) * binom(m + k, j)
                tk = (j + 1) * Tc[k] if k <= N else 0
                check(qk == tk, "Q=T n=%d j=%d k=%d" % (n, j, k))
            # the two elementary identities quoted
            for k in range(0, N + 1):
                check((n - k) * binom(m - k, j) == (j + 1) * binom(m + 1 - k, j + 1), "binomial identity")
            cnt += 1
        check([(n - k) * binom(m - k, 0) * binom(m + k, 0) for k in range(n)] == [n - k for k in range(n)], "Q_0")
        check((n - 0) * binom(m, m) * binom(m, m) == n, "Q_m")
    print("   2<=n<=%d, all 0<=j<=m, all coefficients: %d pairs (n,j); Q_m=n (N=0, T=1), Q_0 has coefficients n-|k|" % (NMAX_A, cnt))
    # T_N^1 = (sum_{a=0}^N w^{N-2a})^2 with w = e^{i theta/2}: coefficient of w^{2k} is N+1-|k|
    ok = True
    for N in range(0, 40):
        sq = {}
        for a in range(N + 1):
            for b in range(N + 1):
                e = 2 * N - 2 * a - 2 * b
                sq[e] = sq.get(e, 0) + 1
        Tc = T_coeffs(N, Fr(1))
        ok &= all(sq[2 * k] == Tc[k] == N + 1 - k and sq[-2 * k] == Tc[k] for k in range(N + 1))
    check(ok, "T_N^1")
    print("   T_N^1 = (sin((N+1)theta/2)/sin(theta/2))^2, coefficients N+1-|k|, 0<=N<40:", ok)
    # binom(a+b,b) = (b+1)_a/a!
    ok = all(binom(a + b, b) == poch(Fr(b + 1), a) / fact(a) for a in range(0, 15) for b in range(0, 15))
    check(ok, "binom identity 2")
    print("   binom(a+b,b)=(b+1)_a/a!, 0<=a,b<15:", ok)
    # the remark at the end of Section 5:  j!^2 Q_j(theta) = (d/dz1 d/dz2)^j u^2 at z1=e^{i theta/2}, z2=e^{-i theta/2},
    # u = sum_{a=0}^m z1^a z2^(m-a).   Monomials z1^p z2^q are stored as {(p,q): coefficient}.
    ok = True
    for m in range(1, 31):
        n = m + 1
        u2 = {}
        for a in range(m + 1):
            for b in range(m + 1):
                key = (a + b, 2 * m - a - b)
                u2[key] = u2.get(key, 0) + 1
        cur = dict(u2)
        for j in range(0, m + 1):
            # evaluate at z1 = w, z2 = 1/w (w = e^{i theta/2}): exponent p-q = 2k
            ev = {}
            for (p_, q_), c in cur.items():
                ev[p_ - q_] = ev.get(p_ - q_, 0) + c
            want = {}
            for k in range(-(m - j), m - j + 1):
                want[2 * k] = fact(j)**2 * (n - abs(k)) * binom(m - abs(k), j) * binom(m + abs(k), j)
            ok &= {e: c for e, c in ev.items() if c != 0} == {e: c for e, c in want.items() if c != 0}
            nxt = {}
            for (p_, q_), c in cur.items():
                if p_ >= 1 and q_ >= 1:
                    nxt[(p_ - 1, q_ - 1)] = nxt.get((p_ - 1, q_ - 1), 0) + c * p_ * q_
            cur = nxt
        ok &= (cur == {})          # the (m+1)-st iterate vanishes
    check(ok, "remark on iterated Laplacians")
    print("   remark: j!^2 Q_j = (d/dz1 d/dz2)^j u^2 on z1=1/z2=e^{i theta/2}, 1<=m<=30, 0<=j<=m:", ok)


def part_B():
    print("B. lambda*T = (lambda+N) G - R,  formula (eq:G) for G,  formula (eq:R) for R,  formula (eq:Tt)   [EXACT]")
    cnt = 0
    for lam in LAMS:
        for N in range(1, 41):
            g = g_seq(N, lam)
            Tc = T_coeffs(N, lam)
            # (eq:TGR) coefficientwise
            check(all(lam * Tc[k] == (lam + N) * g[k] - k * g[k] for k in range(N + 1)), "TGR N=%d lam=%s" % (N, lam))
            G = cos_sum_in_t(g)
            R = cos_sum_in_t([k * g[k] for k in range(N + 1)])
            half = Fr(1, 2)
            G_claim = pscale(hyp_poly([Fr(-N), N + lam], [lam + half], N),
                             poch(lam, N) * poch(lam + half, N) / (fact(N) * poch(half, N)))
            R_claim = pscale(hyp_poly([Fr(-N), N + lam, Fr(1)], [half, lam + 1], N),
                             poch(lam, N) * poch(lam, N + 1) / (lam * fact(N) * fact(N - 1)))
            check(peq(G, G_claim), "(eq:G) N=%d lam=%s" % (N, lam))
            check(peq(R, R_claim), "(eq:R) N=%d lam=%s" % (N, lam))
            # (eq:Tt)
            Tt = cos_sum_in_t(Tc)
            qN1 = poch(lam + 1, N - 1) / fact(N - 1)
            F21 = hyp_poly([Fr(-N), N + lam], [lam + half], N)
            F32 = hyp_poly([Fr(-N), N + lam, Fr(1)], [half, lam + 1], N)
            Tt_claim = pscale(padd(pscale(F21, poch(lam + half, N) / poch(half, N)), pscale(F32, qN1), -1),
                              poch(lam, N) * (lam + N) / (lam * fact(N)))
            check(peq(Tt, Tt_claim), "(eq:Tt) N=%d lam=%s" % (N, lam))
            cnt += 1
    print("   1<=N<=40, %d rational lambda in [1,40] (incl. lambda=1): %d pairs, all coefficients of t^s" % (len(LAMS), cnt))
    # symbolic lambda for small N
    lam = sp.symbols('lam', positive=True)
    half = sp.Rational(1, 2)
    cnt = 0
    for N in range(1, 8):
        g = [sp.rf(lam, N - k) * sp.rf(lam, N + k) / (sp.factorial(N - k) * sp.factorial(N + k)) for k in range(N + 1)]
        G = cos_sum_in_t(g)
        R = cos_sum_in_t([k * g[k] for k in range(N + 1)])
        G_claim = pscale(hyp_poly([sp.Integer(-N), N + lam], [lam + half], N),
                         sp.rf(lam, N) * sp.rf(lam + half, N) / (sp.factorial(N) * sp.rf(half, N)))
        R_claim = pscale(hyp_poly([sp.Integer(-N), N + lam, sp.Integer(1)], [half, lam + 1], N),
                         sp.rf(lam, N) * sp.rf(lam, N + 1) / (lam * sp.factorial(N) * sp.factorial(N - 1)))
        check(peq(G, G_claim, True), "(eq:G) symbolic N=%d" % N)
        check(peq(R, R_claim, True), "(eq:R) symbolic N=%d" % N)
        cnt += 1
    print("   symbolic lambda, 1<=N<=7: (eq:G) and (eq:R) hold identically (%d values of N)" % cnt)
    # G = C_{2N}^{(lambda)}(cos(theta/2)) against sympy's Gegenbauer polynomials (independent of the generating function)
    x = sp.symbols('x')
    ok = True
    for N in range(1, 6):
        for lamv in [sp.Rational(3, 2), sp.Integer(2), sp.Rational(7, 3)]:
            C = sp.Poly(sp.gegenbauer(2 * N, lamv, x), x)  # even polynomial in x = cos(theta/2); x^2 = 1-t
            co = C.all_coeffs()[::-1]
            pt = [Fr(0)]
            for d in range(0, 2 * N + 1, 2):
                term = [Fr(1)]
                for _ in range(d // 2):
                    term = pmul(term, [Fr(1), Fr(-1)])
                pt = padd(pt, pscale(term, Fr(int(co[d].p), int(co[d].q))))
            ok &= peq(pt, cos_sum_in_t(g_seq(N, Fr(int(lamv.p), int(lamv.q)))))
    check(ok, "G = Gegenbauer")
    print("   G = C_{2N}^{(lambda)}(cos(theta/2)) (sympy gegenbauer), N<=5, lambda in {3/2,2,7/3}:", ok)
    # duplication formulas
    ok = all(poch(2 * l, 2 * N) == 4**N * poch(l, N) * poch(l + Fr(1, 2), N) for l in LAMS for N in range(0, 12))
    ok &= all(fact(2 * N) == 4**N * fact(N) * poch(Fr(1, 2), N) for N in range(0, 12))
    check(ok, "duplication")
    print("   (2 lambda)_{2N} = 4^N (lambda)_N (lambda+1/2)_N and (2N)! = 4^N N! (1/2)_N:", ok)


def part_C():
    print("C. every step of the recursion proof of (eq:R), including the boundary terms   [EXACT]")

    def P(s, k):
        if k < s:
            return Fr(0)
        return Fr(fact(k + s - 1), fact(k - s))
    cnt = 0
    NMAX_C = 24
    for lam in LAMS:
        for N in range(1, NMAX_C + 1):
            g = g_seq(N, lam) + [Fr(0)]           # g(N+1) = 0
            h = [(N + k) * (N - k + lam) * g[k] for k in range(N + 2)]
            # h(k+1) = (N-k)(N+k+lam) g(k), 0<=k<=N   (k=N: both sides 0)
            check(all(h[k + 1] == (N - k) * (N + k + lam) * g[k] for k in range(N + 1)), "h(k+1) N=%d lam=%s" % (N, lam))
            check(h[N + 1] == 0, "h(N+1)=0")
            # h(k)-h(k+1) = 2 lam k g(k)
            check(all(h[k] - h[k + 1] == 2 * lam * k * g[k] for k in range(N + 1)), "h(k)-h(k+1)")
            A = [sum(k * k * P(s, k) * g[k] for k in range(1, N + 1)) for s in range(N + 2)]
            B = [sum(P(s, k) * g[k] for k in range(1, N + 1)) for s in range(N + 2)]
            for s in range(1, N + 1):
                # the telescoping identity term by term, s<=k<=N
                tot = Fr(0)
                for k in range(s, N + 1):
                    lhs = h[k] * (k - s) * P(s, k) - h[k + 1] * (k + 1 - s) * P(s, k + 1)
                    mid = g[k] * P(s, k) * ((N + k) * (N - k + lam) * (k - s) - (N - k) * (N + k + lam) * (k + s))
                    rhs = g[k] * P(s, k) * (2 * (lam + s) * k * k - 2 * s * N * (N + lam))
                    check(lhs == mid == rhs, "telescoping term N=%d s=%d k=%d" % (N, s, k))
                    tot += lhs
                check(tot == 0, "telescoped sum N=%d s=%d" % (N, s))
                check((lam + s) * A[s] == s * N * (N + lam) * B[s], "(lam+s)A_s = sN(N+lam)B_s  N=%d s=%d" % (N, s))
            for s in range(0, N + 1):
                check(B[s + 1] == A[s] - s * s * B[s], "B_{s+1}=A_s-s^2B_s")
                check(B[s + 1] == A[s] * (N - s) * (N + lam + s) / (N * (N + lam)), "B_{s+1} formula s=%d" % s)
            for s in range(0, N):
                check(A[s + 1] == (s + 1) * (N - s) * (N + lam + s) / (lam + 1 + s) * A[s], "A recursion")
            for s in range(0, N + 1):
                check(A[s] == A[0] * (-1)**s * fact(s) * poch(Fr(-N), s) * poch(N + lam, s) / poch(lam + 1, s), "A_s closed")
            check(A[N + 1] == 0 and B[N + 1] == 0, "A_{N+1}=B_{N+1}=0")
            check(2 * A[0] == h[1] / lam == (N + 1) * (N - 1 + lam) * g[1] / lam
                  == poch(lam, N) * poch(lam, N + 1) / (lam * fact(N) * fact(N - 1)), "2A_0")
            # P identities
            for s in range(0, N + 1):
                for k in range(1, N + 2):
                    check(P(s + 1, k) == (k * k - s * s) * P(s, k), "P_{s+1}=(k^2-s^2)P_s")
                    if s >= 1 and k >= s:
                        check((k + 1 - s) * P(s, k + 1) == (k + s) * P(s, k), "P shift")
                    if k >= 1:
                        check(poch(Fr(-k), s) * poch(Fr(k), s) == (-1)**s * k * P(s, k), "(-k)_s(k)_s")
            cnt += 1
    print("   1<=N<=%d, %d rational lambda: all identities of the proof hold (%d pairs); N=1 and s=N included" % (NMAX_C, len(LAMS), cnt))
    # cos k theta = 2F1(-k,k;1/2;t)
    ok = all(peq(cheb_in_t(k), hyp_poly([Fr(-k), Fr(k)], [Fr(1, 2)], k)) for k in range(1, 40))
    check(ok, "cos k theta")
    print("   cos(k theta) = 2F1(-k,k;1/2;t), 1<=k<40:", ok)
    # bracket identity symbolic
    N, k, s, lam = sp.symbols('N k s lam')
    br = sp.expand((N + k) * (N - k + lam) * (k - s) - (N - k) * (N + k + lam) * (k + s) - (2 * (lam + s) * k**2 - 2 * s * N * (N + lam)))
    check(br == 0, "bracket")
    print("   bracket identity (symbolic N,k,s,lambda): difference =", br)
    fac = sp.expand(N * (N + lam) - s * (lam + s) - (N - s) * (N + lam + s))
    check(fac == 0, "factorization")
    print("   N(N+lam)-s(lam+s) = (N-s)(N+lam+s): difference =", fac)


def part_D():
    print("D. Clausen's formula in the form (eq:clausen), both parities of i   [EXACT]")
    # hatC_i = 2F1(-i, i+2mu; mu+1/2; z), z = sin^2(theta/4), t = 4z(1-z).
    # compare  hatC_i(z)^2  with  3F2(-i, i+2mu, mu; 2mu, mu+1/2; 4z(1-z))  as polynomials in z.
    def sub_t(p):
        # p(t) with t = 4z - 4z^2
        res = [0]
        base = [0, 4, -4]
        for c in reversed(p):
            res = pmul(res, base)
            res = padd(res, [c])
        return res
    mu = sp.symbols('mu', positive=True)
    half = sp.Rational(1, 2)
    cnt = 0
    for i in range(0, 9):
        C = hyp_poly([sp.Integer(-i), i + 2 * mu], [mu + half], i)
        lhs = pmul(C, C)
        rhs = sub_t(hyp_poly([sp.Integer(-i), i + 2 * mu, mu], [2 * mu, mu + half], i))
        check(peq(lhs, rhs, True), "Clausen symbolic i=%d" % i)
        cnt += 1
    print("   symbolic mu, 0<=i<=8 (odd and even): identity of polynomials in z holds (%d cases)" % cnt)
    cnt = 0
    for lam in LAMS:
        mu_ = (lam + 1) / 2
        for i in range(0, 31):
            C = hyp_poly([Fr(-i), i + 2 * mu_], [mu_ + Fr(1, 2)], i)
            lhs = pmul(C, C)
            rhs = sub_t(hyp_poly([Fr(-i), i + 2 * mu_, mu_], [2 * mu_, mu_ + Fr(1, 2)], i))
            check(peq(lhs, rhs), "Clausen i=%d lam=%s" % (i, lam))
            cnt += 1
    print("   mu=(lambda+1)/2 for %d rational lambda, 0<=i<=30: %d cases" % (len(LAMS), cnt))
    # for odd i the intermediate function 2F1(-i/2, i/2+mu; mu+1/2; t) is NOT a polynomial in t (remark, not an error):
    # its Taylor coefficients do not terminate; the square is the polynomial 3F2.  Check the series identity
    # 2F1(-i/2,i/2+mu;mu+1/2;t)^2 = 3F2(...;t) up to order 12 for i=3, mu=3/2.
    i, mu_ = 3, Fr(3, 2)
    ser = hyp_poly([Fr(-i, 2), Fr(i, 2) + mu_], [mu_ + Fr(1, 2)], 12)
    sq = pmul(ser, ser)[:13]
    rhs = hyp_poly([Fr(-i), i + 2 * mu_, mu_], [2 * mu_, mu_ + Fr(1, 2)], 12)
    check(peq(sq, rhs), "Clausen as power series, odd i")
    print("   odd i=3, mu=3/2: 2F1(-3/2,3;2;t) is an infinite series (coefficient of t^12 = %s), its square agrees with the" % ser[12])
    print("      terminating 3F2 up to t^12:", peq(sq, rhs))
    # hatC_i against the Gegenbauer recurrence in x=cos(theta/2): z=(1-x)/2
    x = sp.symbols('x')
    ok = True
    for i in range(0, 8):
        for muv in [sp.Rational(3, 2), sp.Integer(1), sp.Rational(9, 4)]:
            lhs = sp.gegenbauer(i, muv, x) / sp.gegenbauer(i, muv, 1)
            rhs = sum(c * ((1 - x) / 2)**s for s, c in enumerate(hyp_poly([sp.Integer(-i), i + 2 * muv], [muv + half], i)))
            ok &= sp.expand(lhs - rhs) == 0
    check(ok, "hatC = 2F1")
    print("   C_i^{(mu)}(x)/C_i^{(mu)}(1) = 2F1(-i,i+2mu;mu+1/2;(1-x)/2) (sympy gegenbauer), i<8, mu in {1,3/2,9/4}:", ok)


def part_E():
    print("E. the inversion lemma (lem:inversion) and (eq:expansion)   [EXACT]")
    gam = sp.symbols('gamma', positive=True)
    a = sp.symbols('a', positive=True)
    # (1) the product of Pochhammer symbols
    i_, s_ = sp.symbols('i s', integer=True, nonnegative=True)
    ok = True
    for i in range(0, 7):
        for s in range(i, 9):
            lhs = sp.rf(gam + i, i) * sp.rf(gam + 2 * i + 1, s - i)
            rhs = sp.gamma(gam + i + s + 1) / ((gam + 2 * i) * sp.gamma(gam + i))
            ok &= sp.simplify(sp.gammasimp(lhs / rhs)) == 1
    check(ok, "Pochhammer product")
    print("   (gamma+i)_i (gamma+2i+1)_{s-i} = Gamma(gamma+i+s+1)/((gamma+2i)Gamma(gamma+i)), 0<=i<=6, i<=s<=8:", ok)
    # (2) the sum  sum_{l=0}^d (-1)^l binom(d,l) (a+2l)/(a+l)_{d+1} = delta_{d,0}, and the telescoping with W_l
    ok = True
    for d in range(0, 15):
        S = sum((-1)**l * sp.binomial(d, l) * (a + 2 * l) / sp.rf(a + l, d + 1) for l in range(d + 1))
        ok &= sp.cancel(sp.together(S)) == (1 if d == 0 else 0)
    check(ok, "sum = delta")
    print("   sum_{l=0}^d (-1)^l C(d,l)(a+2l)/(a+l)_{d+1} = delta_{d0}, symbolic a, 0<=d<=14:", ok)
    ok = True
    for d in range(1, 13):
        def W(l):
            if l - 1 < 0 or l - 1 > d - 1:
                return sp.Integer(0)
            return (-1)**(l + 1) * sp.binomial(d - 1, l - 1) / sp.rf(a + l, d)
        for l in range(0, d + 1):       # includes l=0 and l=d
            lhs = W(l + 1) - W(l)
            mid = (-1)**l * (sp.binomial(d - 1, l) * (a + l) + (sp.binomial(d - 1, l - 1) if l >= 1 else 0) * (a + l + d)) / sp.rf(a + l, d + 1)
            rhs = (-1)**l * sp.binomial(d, l) * (a + 2 * l) / sp.rf(a + l, d + 1)
            ok &= sp.cancel(sp.together(lhs - mid)) == 0 and sp.cancel(sp.together(mid - rhs)) == 0
        ok &= W(0) == 0 and W(d + 1) == 0
    check(ok, "W telescoping")
    print("   W_{l+1}-W_l = (-1)^l C(d,l)(a+2l)/(a+l)_{d+1} for 0<=l<=d (l=0, l=d, d=1 included), W_0=W_{d+1}=0, 1<=d<=12:", ok)
    # (3) the lemma itself with symbolic gamma and symbolic alpha_s:  alpha_s t^s = sum_i ... p_i(t)
    SMAX = 8
    al = sp.symbols('alpha0:%d' % (SMAX + 1))
    ok = True
    for s in range(0, SMAX + 1):
        coeff = [sp.Integer(0)] * (s + 1)
        for i in range(0, s + 1):
            w = (-1)**i * sp.binomial(s, i) / (sp.rf(gam + i, i) * sp.rf(gam + 2 * i + 1, s - i))
            for r in range(0, i + 1):
                coeff[r] += w * sp.rf(-i, r) * sp.rf(i + gam, r) / sp.factorial(r)   # coefficient of alpha_r t^r in p_i
        for r in range(0, s + 1):
            ok &= sp.cancel(sp.together(coeff[r])) == (1 if r == s else 0)
    check(ok, "inversion lemma")
    print("   alpha_s t^s = sum_{i<=s} (-1)^i C(s,i)/((gamma+i)_i (gamma+2i+1)_{s-i}) p_i(t), symbolic gamma, 0<=s<=%d:" % SMAX, ok)
    # (4) (eq:expansion) for random rational data
    import random
    rnd = random.Random(20261226)
    ok = True
    for trial in range(60):
        N = rnd.randint(0, 9)
        g_ = Fr(rnd.randint(1, 40), rnd.randint(1, 9))
        alpha = [Fr(rnd.choice([-1, 1]) * rnd.randint(1, 30), rnd.randint(1, 30)) for _ in range(N + 1)]
        beta = [Fr(rnd.randint(-30, 30), rnd.randint(1, 30)) for _ in range(N + 1)]
        f = [beta[s] * alpha[s] / fact(s) for s in range(N + 1)]
        tot = [Fr(0)] * (N + 1)
        for i in range(N + 1):
            c = Fr((-1)**i) / (fact(i) * poch(g_ + i, i)) * sum(beta[i + r] / (fact(r) * poch(g_ + 2 * i + 1, r)) for r in range(N - i + 1))
            p = [poch(Fr(-i), s) * poch(i + g_, s) / fact(s) * alpha[s] for s in range(i + 1)]
            tot = padd(tot, pscale(p, c))
        ok &= peq(tot, f)
    check(ok, "(eq:expansion)")
    print("   (eq:expansion) for 60 random rational (gamma, alpha, beta), N<=9:", ok)


def part_F():
    print("F. the numbers beta^(1), beta^(2), Phi_1, Phi_2 and formula (eq:kappa1)   [EXACT]")
    half = Fr(1, 2)
    cnt = 0
    for lam in LAMS[1:]:
        mu = (lam + 1) / 2
        check(mu + half == lam / 2 + 1, "mu+1/2")
        for N in range(1, 21):
            alpha = [poch(mu, s) / (poch(2 * mu, s) * poch(mu + half, s)) for s in range(N + 1)]
            b1 = [poch(Fr(-N), s) * poch(N + lam, s) * poch(lam + 1, s) * poch(lam / 2 + 1, s)
                  / (poch(lam + half, s) * poch((lam + 1) / 2, s)) for s in range(N + 1)]
            b2 = [poch(Fr(-N), s) * poch(N + lam, s) * fact(s) * poch(lam / 2 + 1, s)
                  / (poch(half, s) * poch((lam + 1) / 2, s)) for s in range(N + 1)]
            F21 = hyp_poly([Fr(-N), N + lam], [lam + half], N)
            F32 = hyp_poly([Fr(-N), N + lam, Fr(1)], [half, lam + 1], N)
            check(all(F21[s] == b1[s] * alpha[s] / fact(s) for s in range(N + 1)), "beta1 N=%d lam=%s" % (N, lam))
            check(all(F32[s] == b2[s] * alpha[s] / fact(s) for s in range(N + 1)), "beta2 N=%d lam=%s" % (N, lam))
            for i in range(N + 1):
                M = N - i
                in1 = sum(b1[i + r] / (fact(r) * poch(lam + 2 * i + 2, r)) for r in range(M + 1))
                in2 = sum(b2[i + r] / (fact(r) * poch(lam + 2 * i + 2, r)) for r in range(M + 1))
                Phi1 = sum(hyp_poly([Fr(-M), N + lam + i, lam + 1 + i, lam / 2 + 1 + i],
                                    [lam + half + i, (lam + 1) / 2 + i, lam + 2 * i + 2], M))
                Phi2 = sum(hyp_poly([Fr(-M), N + lam + i, Fr(1 + i), lam / 2 + 1 + i],
                                    [half + i, (lam + 1) / 2 + i, lam + 2 * i + 2], M))
                check(in1 == b1[i] * Phi1, "inner sum 1 N=%d i=%d lam=%s" % (N, i, lam))
                check(in2 == b2[i] * Phi2, "inner sum 2 N=%d i=%d lam=%s" % (N, i, lam))
            cnt += 1
    print("   beta^(1), beta^(2) reproduce the two series; inner sums = beta_i * Phi_{1,2}: %d pairs (N<=20, %d lambda>1)"
          % (cnt, len(LAMS) - 1))


PARTS = [("A", part_A), ("B", part_B), ("C", part_C), ("D", part_D), ("E", part_E), ("F", part_F)]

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
