#!/usr/bin/env python3
"""Referee F2-squares, part 3: Section 5.3 (Whipple's transformation, the two applications, the signs)
and the final formula of Theorem "squares":  T_N^lambda = sum_i kappa_i hatC_i^2.

Parts A-F are EXACT (Python Fractions; sympy for the symbolic parameter identifications and symbolic lambda).
Part G is NUMERICAL (mpmath, 40 digits; irrational lambda, mpmath's Gegenbauer polynomials).
The squares hatC_i^2 are computed from the three-term recurrence of the Gegenbauer polynomials and T from its
definition (Chebyshev recurrence), i.e. independently of Clausen's formula and of the formulas for G and R.

Run:  python3 F2-squares_whipple.py          (all parts, about 50 s of CPU)
      python3 F2-squares_whipple.py A D      (selected parts)
No files are read or written.
"""
import random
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


def poch(a, s):
    r = sp.Integer(1) if isinstance(a, sp.Basic) else Fr(1)
    for u in range(s):
        r = r * (a + u)
    return r


def fact(s):
    r = 1
    for u in range(2, s + 1):
        r *= u
    return r


def F43_terms(num3, den3, M, smax=None):
    """terms of 4F3(-M, num3; den3; 1), s=0..M (or smax)."""
    out = []
    for s in range((M if smax is None else smax) + 1):
        v = poch(Fr(-M), s)
        for a in num3:
            v = v * poch(a, s)
        for b in den3:
            v = v / poch(b, s)
        out.append(v / fact(s))
    return out


def F43(num3, den3, M):
    return sum(F43_terms(num3, den3, M))


def forbidden(x, M):
    """x in {0,-1,...,-(M-1)} ?"""
    x = Fr(x)
    return x.denominator == 1 and -(M - 1) <= x <= 0 and M >= 1


def whipple_sides(M, a, b, c, d, e, f):
    lhs = F43([a, b, c], [d, e, f], M)
    pre = poch(e - a, M) * poch(f - a, M) / (poch(e, M) * poch(f, M))
    rhs = pre * F43([a, d - b, d - c], [d, a - e - M + 1, a - f - M + 1], M)
    return lhs, rhs


# ----------------------------------------------------------------------------
def part_A():
    print("A. Whipple's transformation in the form quoted as (eq:whipple), random rational parameters   [EXACT]")
    rnd = random.Random(26122026)

    def rr():
        return Fr(rnd.randint(-40, 40), rnd.randint(1, 7))
    ok = bad_unbal = bad_shift = tested = skipped = 0
    perM = {}
    while tested < 3000:
        M = rnd.randint(0, 10)
        a, b, c, e, f = rr(), rr(), rr(), rr(), rr()
        d = a + b + c + 1 - M - e - f            # the balance condition a+b+c+1 = d+e+f+M
        dens = [d, e, f, a - e - M + 1, a - f - M + 1]
        if any(forbidden(x, M) for x in dens):
            skipped += 1
            continue
        # also avoid accidental zero denominators beyond the stated set?  NOT needed: the stated side condition
        # is exactly what makes all terms s<=M defined.  (ZeroDivisionError would show up as a failure.)
        try:
            lhs, rhs = whipple_sides(M, a, b, c, d, e, f)
        except ZeroDivisionError:
            check(False, "division by zero although the stated side condition holds: M=%d %s" % (M, (a, b, c, d, e, f)))
            continue
        tested += 1
        perM[M] = perM.get(M, 0) + 1
        if check(lhs == rhs, "Whipple fails: M=%d a,b,c,d,e,f=%s" % (M, (a, b, c, d, e, f))):
            ok += 1
        # negative control 1: violate the balance condition
        if M >= 1:
            d2 = d + Fr(1, 3)
            if not any(forbidden(x, M) for x in [d2, e, f, a - e - M + 1, a - f - M + 1]):
                l2, r2 = whipple_sides(M, a, b, c, d2, e, f)
                bad_unbal += (l2 != r2)
            # negative control 2: a wrong lower parameter (a-e-M instead of a-e-M+1)
            try:
                pre = poch(e - a, M) * poch(f - a, M) / (poch(e, M) * poch(f, M))
                r3 = pre * F43([a, d - b, d - c], [d, a - e - M, a - f - M + 1], M)
                bad_shift += (lhs != r3)
            except ZeroDivisionError:
                pass
    print("   %d random parameter sets with 0<=M<=10 (per M: %s)" % (tested, [perM.get(M, 0) for M in range(11)]))
    print("   identity holds in %d of %d; %d sets skipped because a denominator parameter was in {0,..,-(M-1)}" % (ok, tested, skipped))
    print("   controls: with d replaced by d+1/3 the two sides differ in %d cases; with a wrong lower parameter in %d cases" % (bad_unbal, bad_shift))
    check(bad_unbal > 1000 and bad_shift > 1000, "negative controls are not sensitive")
    # denominators that are negative integers <= -M are allowed by the stated side condition: test this explicitly
    ok2 = t2 = 0
    while t2 < 600:
        M = rnd.randint(1, 8)
        a, b, c, f = rr(), rr(), rr(), rr()
        u = rnd.randint(0, 3)
        e = a + 1 + u                             # then a-e-M+1 = -M-u  (a negative integer, <= -M)
        d = a + b + c + 1 - M - e - f
        if any(forbidden(x, M) for x in [d, e, f, a - e - M + 1, a - f - M + 1]):
            continue
        t2 += 1
        lhs, rhs = whipple_sides(M, a, b, c, d, e, f)
        ok2 += check(lhs == rhs, "Whipple with lower parameter -M-u")
    print("   lower parameter a-e-M+1 = -M-u (u=0..3), which the side condition allows: identity holds in %d of %d" % (ok2, t2))
    # M=0: both sides are 1
    lhs, rhs = whipple_sides(0, Fr(3, 2), Fr(5), Fr(-7, 3), Fr(1), Fr(2), Fr(3))
    check(lhs == rhs == 1, "M=0")
    print("   M=0: both sides equal 1:", lhs == rhs == 1)
    # symbolic check for small M (the identity as a rational-function identity in 5 free parameters)
    a, b, c, e, f = sp.symbols('a b c e f')
    for M in range(0, 4):
        d = a + b + c + 1 - M - e - f

        def S(num3, den3):
            tot = 0
            for s in range(M + 1):
                v = sp.rf(-M, s)
                for x in num3:
                    v *= sp.rf(x, s)
                for x in den3:
                    v /= sp.rf(x, s)
                tot += v / sp.factorial(s)
            return tot
        lhs = S([a, b, c], [d, e, f])
        rhs = sp.rf(e - a, M) * sp.rf(f - a, M) / (sp.rf(e, M) * sp.rf(f, M)) * S([a, d - b, d - c], [d, a - e - M + 1, a - f - M + 1])
        dd = sp.cancel(sp.together(lhs - rhs))
        check(dd == 0, "Whipple symbolic M=%d" % M)
    print("   symbolic a,b,c,e,f (d from the balance condition), M=0,1,2,3: identity of rational functions holds")


def part_B():
    print("B. the balance condition and the parameter identifications of both applications   [EXACT, symbolic]")
    N, i, lam = sp.symbols('N i lam')
    M = N - i
    half = sp.Rational(1, 2)
    d, e, f = lam + 2 * i + 2, lam + half + i, (lam + 1) / 2 + i
    # Phi_1 = 4F3(-M, N+lam+i, lam+1+i, lam/2+1+i ; lam+1/2+i, (lam+1)/2+i, lam+2i+2 ; 1)
    num = [N + lam + i, lam + 1 + i, lam / 2 + 1 + i]
    bal_l = sp.expand(sum(num) + 1)
    bal_r = sp.expand(d + e + f + M)
    check(sp.expand(bal_l - bal_r) == 0, "balance")
    print("   a+b+c+1 =", bal_l, ";  d+e+f+M =", bal_r, ";  paper's value 5lam/2+3+4i+M =", sp.expand(sp.Rational(5, 2) * lam + 3 + 4 * i + M))
    check(sp.expand(bal_l - (sp.Rational(5, 2) * lam + 3 + 4 * i + M)) == 0, "balance value")
    # first application
    a, b, c = N + lam + i, lam + 1 + i, lam / 2 + 1 + i
    ids = {
        "d-b = 1+i": d - b - (1 + i),
        "d-c = lam/2+1+i": d - c - (lam / 2 + 1 + i),
        "a-e-M+1 = 1/2+i": a - e - M + 1 - (half + i),
        "a-f-M+1 = (lam+1)/2+i": a - f - M + 1 - ((lam + 1) / 2 + i),
        "e-a = 1/2-N": e - a - (half - N),
        "f-a = (1-lam)/2-N": f - a - ((1 - lam) / 2 - N),
    }
    for k, v in ids.items():
        check(sp.expand(v) == 0, "first application: " + k)
    print("   first application:", ", ".join(k for k in ids), ": all verified")
    # second application
    a, b, c = lam / 2 + 1 + i, lam + 1 + i, N + lam + i
    ids = {
        "d-b = 1+i": d - b - (1 + i),
        "d-c = 2-M": d - c - (2 - M),
        "e-a = (lam-1)/2": e - a - (lam - 1) / 2,
        "f-a = -1/2": f - a + half,
        "a-e-M+1 = (3-lam)/2-M": a - e - M + 1 - ((3 - lam) / 2 - M),
        "a-f-M+1 = 3/2-M": a - f - M + 1 - (sp.Rational(3, 2) - M),
    }
    for k, v in ids.items():
        check(sp.expand(v) == 0, "second application: " + k)
    print("   second application:", ", ".join(k for k in ids), ": all verified")
    # (u-N)_M = (-1)^M (1-u+i)_M  with M=N-i
    u = sp.symbols('u')
    ok = True
    for Nv in range(0, 9):
        for iv in range(0, Nv + 1):
            Mv = Nv - iv
            ok &= sp.expand(sp.rf(u - Nv, Mv) - (-1)**Mv * sp.rf(1 - u + iv, Mv)) == 0
    check(ok, "reflection")
    print("   (u-N)_M = (-1)^M (1-u+i)_M for 0<=i<=N<=8, symbolic u:", ok)


LAMS = [Fr(1001, 1000), Fr(11, 10), Fr(4, 3), Fr(3, 2), Fr(2), Fr(5, 2), Fr(3), Fr(7, 2), Fr(4), Fr(9, 2), Fr(5),
        Fr(6), Fr(7), Fr(22, 3), Fr(9), Fr(10), Fr(11), Fr(101, 7), Fr(40), Fr(1000)]


def Phi1_direct(N, i, lam):
    M = N - i
    return F43([N + lam + i, lam + 1 + i, lam / 2 + 1 + i], [lam + Fr(1, 2) + i, (lam + 1) / 2 + i, lam + 2 * i + 2], M)


def Phi2_direct(N, i, lam):
    M = N - i
    return F43([N + lam + i, Fr(1 + i), lam / 2 + 1 + i], [Fr(1, 2) + i, (lam + 1) / 2 + i, lam + 2 * i + 2], M)


def Psi_terms(N, i, lam):
    M = N - i
    out = []
    for s in range(0, M - 1):
        v = (poch(Fr(-M), s) * poch(Fr(2 - M), s) * poch(Fr(1 + i), s) * poch(lam / 2 + 1 + i, s)
             / (poch(lam + 2 * i + 2, s) * poch(Fr(3, 2) - M, s) * poch((3 - lam) / 2 - M, s) * fact(s)))
        out.append(v)
    return out


def part_C():
    print("C. (eq:first), (eq:second), the side conditions and the signs   [EXACT]")
    half = Fr(1, 2)
    cnt = cnt2 = 0
    sidefail = []
    NMAX_C = 20
    for lam in LAMS:
        for N in range(1, NMAX_C + 1):
            for i in range(0, N + 1):
                M = N - i
                d, e, f = lam + 2 * i + 2, lam + half + i, (lam + 1) / 2 + i
                P1 = Phi1_direct(N, i, lam)
                P2 = Phi2_direct(N, i, lam)
                # side conditions, first application
                a = N + lam + i
                dens = [d, e, f, a - e - M + 1, a - f - M + 1]
                if any(forbidden(x, M) for x in dens):
                    sidefail.append(("first", N, i, lam))
                check(P1 == poch(half + i, M) / poch(lam + half + i, M) * P2, "(eq:first) N=%d i=%d lam=%s" % (N, i, lam))
                cnt += 1
                if M == 0:
                    check(P1 == 1 and P2 == 1, "M=0")
                if M >= 2:
                    a = lam / 2 + 1 + i
                    dens = [d, e, f, a - e - M + 1, a - f - M + 1]
                    if any(forbidden(x, M) for x in dens):
                        sidefail.append(("second", N, i, lam))
                    terms = Psi_terms(N, i, lam)
                    check(all(t > 0 for t in terms), "terms of Psi positive N=%d i=%d lam=%s" % (N, i, lam))
                    Psi = sum(terms)
                    pre = poch((lam - 1) / 2, M) * poch(-half, M) / (poch(lam + half + i, M) * poch((lam + 1) / 2 + i, M))
                    check(P1 == pre * Psi, "(eq:second) N=%d i=%d lam=%s" % (N, i, lam))
                    check(poch((lam - 1) / 2, M) > 0 and poch(-half, M) < 0, "signs of the prefactor")
                    check(P1 < 0, "Phi_1<0 N=%d i=%d lam=%s" % (N, i, lam))
                    # the four symbols are products of s negative numbers
                    for s in range(0, M - 1):
                        for base in [Fr(-M), Fr(2 - M), Fr(3, 2) - M, (3 - lam) / 2 - M]:
                            check(all(base + u < 0 for u in range(s)), "negative factors")
                    cnt2 += 1
                    # the full 4F3 on the right of Whipple (all s<=M) equals the truncated sum Psi
                    full = F43([a, Fr(1 + i), Fr(2 - M)], [d, (3 - lam) / 2 - M, Fr(3, 2) - M], M)
                    check(full == Psi, "truncation at s=M-2")
    print("   %d lambda in (1,1000] (integers 2..11, odd integers 3,5,7,9,11, half-integers, 1.001), 1<=N<=%d, 0<=i<=N:" % (len(LAMS), NMAX_C))
    print("   (eq:first): %d cases (M=0,1,2,... all included);  (eq:second), terms of Psi>0, Phi_1<0: %d cases (M>=2)" % (cnt, cnt2))
    print("   side condition of (eq:whipple) violated in:", sidefail if sidefail else "no case")
    check(not sidefail, "side conditions")
    # where is (3-lam)/2 - M for odd lambda?  a negative integer <= -M: allowed.
    for lam in [Fr(3), Fr(5), Fr(7)]:
        M = 4
        x = (3 - lam) / 2 - M
        print("   lambda=%s, M=%d: lower parameter (3-lambda)/2-M = %s (integer <= -M, not in {0,..,-(M-1)}): allowed" % (lam, M, x))
    # second application for M=0 and M=1 (not used in the paper): Whipple still holds, with the untruncated series
    ok = True
    for lam in LAMS:
        for N in range(1, 10):
            for i in [N, N - 1]:
                if i < 0:
                    continue
                M = N - i
                a = lam / 2 + 1 + i
                d, e, f = lam + 2 * i + 2, lam + half + i, (lam + 1) / 2 + i
                if any(forbidden(x, M) for x in [d, e, f, a - e - M + 1, a - f - M + 1]):
                    ok = False
                    continue
                lhs, rhs = whipple_sides(M, a, lam + 1 + i, N + lam + i, d, e, f)
                ok &= (lhs == rhs == Phi1_direct(N, i, lam))
    check(ok, "second application M=0,1")
    print("   second application of Whipple for M=0 and M=1 (not needed in the paper) is also valid:", ok)
    # lambda=1: the side condition of the second application fails ((3-lam)/2-M = 1-M), as the paper says (lambda>1 needed)
    print("   lambda=1, M=3: (3-lambda)/2-M = %s is in {0,-1,-2}: side condition violated, (eq:second) not applicable;" % ((3 - Fr(1)) / 2 - 3))
    print("      but Phi_1 = %s for N=5,i=2 (consistent with kappa_i=0 for lambda=1)" % Phi1_direct(5, 2, Fr(1)))


# ---------- independent computation of T and of the squares as polynomials in t=sin^2(theta/2) ----------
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


def T_in_t(N, lam, one=Fr(1)):
    A = [poch(lam + 1, N - k) / fact(N - k) * poch(lam, N + k) / fact(N + k) for k in range(N + 1)]
    ch = [[one], [one, -2 * one]]
    for k in range(2, N + 1):
        ch.append(padd(pmul([2 * one, -4 * one], ch[-1]), ch[-2], -1))
    res = [A[0]]
    for k in range(1, N + 1):
        res = padd(res, [2 * A[k] * c for c in ch[k]])
    return res


def squares_in_t(N, mu, one=Fr(1)):
    """hatC_i(theta)^2, i=0..N, as polynomials in t; C_i^{(mu)}(x), x=cos(theta/2), by the recurrence
    (i+1) C_{i+1} = 2(i+mu) x C_i - (i+2mu-1) C_{i-1};  x^2 = 1-t."""
    C = [[one], [0 * one, 2 * mu * one]]
    for i in range(1, N):
        nxt = padd([2 * (i + mu) * c / (i + 1) for c in [0 * one] + C[i]], [(i + 2 * mu - 1) * c / (i + 1) for c in C[i - 1]], -1)
        C.append(nxt)
    out = []
    for i in range(N + 1):
        c1 = sum(C[i])                      # C_i(1)
        sq = pmul(C[i], C[i])               # even polynomial in x
        pt = [0 * one]
        pw = [one]
        for dd in range(0, len(sq), 2):
            pt = padd(pt, [sq[dd] * c for c in pw])
            pw = pmul(pw, [one, -one])
        out.append([c / (c1 * c1) for c in pt])
    return out


def kappa_formula(N, lam, use_second=True):
    """kappa_i from (eq:kappa2), with Phi_1 from (eq:second) for M>=2 (use_second) or as the direct 4F3 sum."""
    half = Fr(1, 2)
    q = lambda i_: poch(lam + 1, i_) / fact(i_)
    out = []
    for i in range(N + 1):
        M = N - i
        K = (poch(lam, N) * (lam + N) / (lam * fact(N))
             * (-1)**i * poch(Fr(-N), i) * poch(N + lam, i) * poch(lam / 2 + 1, i) / (poch(lam + 1 + i, i) * poch((lam + 1) / 2, i))
             * poch(lam + half + i, M) / poch(half, N))
        if M >= 2 and use_second:
            Ph = (poch((lam - 1) / 2, M) * poch(-half, M) / (poch(lam + half + i, M) * poch((lam + 1) / 2 + i, M))
                  * sum(Psi_terms(N, i, lam)))
        else:
            Ph = Phi1_direct(N, i, lam)
        out.append((K, K * (q(i) - q(N - 1)) * Ph))
    return out


def kappa_formula1(N, lam):
    """kappa_i from (eq:kappa1) (before Whipple)."""
    half = Fr(1, 2)
    out = []
    qN1 = poch(lam + 1, N - 1) / fact(N - 1)
    for i in range(N + 1):
        b1 = (poch(Fr(-N), i) * poch(N + lam, i) * poch(lam + 1, i) * poch(lam / 2 + 1, i)
              / (poch(lam + half, i) * poch((lam + 1) / 2, i)))
        b2 = (poch(Fr(-N), i) * poch(N + lam, i) * fact(i) * poch(lam / 2 + 1, i)
              / (poch(half, i) * poch((lam + 1) / 2, i)))
        k = (poch(lam, N) * (lam + N) / (lam * fact(N)) * (-1)**i / (fact(i) * poch(lam + 1 + i, i))
             * (poch(lam + half, N) / poch(half, N) * b1 * Phi1_direct(N, i, lam) - qN1 * b2 * Phi2_direct(N, i, lam)))
        out.append(k)
    return out


def kappa_by_elimination(Tt, sq):
    """solve T = sum kappa_i sq_i (triangular in the degree) - independent of all formulas of the paper."""
    N = len(Tt) - 1
    rem = list(Tt)
    kap = [None] * (N + 1)
    for i in range(N, -1, -1):
        kap[i] = rem[i] / sq[i][i]
        rem = padd(rem, [kap[i] * c for c in sq[i]], -1)
    assert all(c == 0 for c in rem)
    return kap


def part_D(nmax=26):
    print("D. the final formula: T = sum_i kappa_i hatC_i^2 with kappa_i from (eq:kappa2)+(eq:second)   [EXACT]")
    cnt = 0
    minratio = None
    for lam in LAMS:
        mu = (lam + 1) / 2
        for N in range(1, nmax + 1):
            Tt = T_in_t(N, lam)
            sq = squares_in_t(N, mu)
            kap_el = kappa_by_elimination(Tt, sq)
            kf = kappa_formula(N, lam, True)
            kap = [k for (_, k) in kf]
            check(kap == kap_el, "kappa (eq:kappa2)+(eq:second) vs elimination N=%d lam=%s" % (N, lam))
            if N <= 14:
                check([k for (_, k) in kappa_formula(N, lam, False)] == kap_el, "kappa (eq:kappa2), direct Phi_1 N=%d lam=%s" % (N, lam))
                check(kappa_formula1(N, lam) == kap_el, "kappa (eq:kappa1) N=%d lam=%s" % (N, lam))
            check(all(K > 0 for (K, _) in kf), "K_i>0")
            check(kap[N] > 0, "kappa_N>0")
            check(kap[N - 1] == 0, "kappa_{N-1}=0")
            check(all(k > 0 for k in kap[:max(N - 1, 0)]), "kappa_i>0 for i<=N-2, N=%d lam=%s" % (N, lam))
            # reassemble
            tot = [Fr(0)] * (N + 1)
            for i in range(N + 1):
                tot = padd(tot, [kap[i] * c for c in sq[i]])
            check(tot == Tt, "T = sum kappa_i hatC_i^2 N=%d lam=%s" % (N, lam))
            # value at theta=0 (t=0): T(0) = sum kappa_i
            check(sum(kap) == Tt[0], "T(0)=sum kappa")
            cnt += 1
    print("   1<=N<=%d, %d rational lambda in (1,1000]: %d pairs.  kappa from the paper's formula = kappa from elimination;" % (nmax, len(LAMS), cnt))
    print("   kappa_N>0, kappa_{N-1}=0, kappa_i>0 (i<=N-2), K_i>0 in all cases; (eq:kappa1) and (eq:kappa2) with direct Phi_1 agree (N<=14)")
    # an explicit small example
    N, lam = 3, Fr(2)
    print("   example N=3, lambda=2: kappa =", [str(k) for (_, k) in kappa_formula(N, lam)], " T(0) =", T_in_t(N, lam)[0])


def part_E():
    print("E. the boundary cases lambda=1, N=0, N=1, and what happens for lambda<1   [EXACT]")
    # lambda = 1: T = (N+1)^2 hatC_N^2
    ok = True
    for N in range(1, 25):
        Tt = T_in_t(N, Fr(1))
        sq = squares_in_t(N, Fr(1))
        kap = kappa_by_elimination(Tt, sq)
        ok &= kap == [Fr(0)] * N + [Fr((N + 1)**2)]
        # the formula (eq:kappa2)+(eq:second) evaluated at lambda=1 (Psi is still defined) gives the same
        ok &= [k for (_, k) in kappa_formula(N, Fr(1), True)] == kap
    check(ok, "lambda=1")
    print("   lambda=1, 1<=N<=24: kappa_N=(N+1)^2, all other kappa_i=0; the formula (eq:kappa2)+(eq:second) remains correct at lambda=1:", ok)
    # N = 0
    print("   N=0: T_0^lambda = %s (the constant 1 = hatC_0^2); theorem and proposition are stated for N>=1" % T_in_t(0, Fr(7, 2)))
    # N = 1
    ok = True
    for lam in LAMS:
        kap = kappa_by_elimination(T_in_t(1, lam), squares_in_t(1, (lam + 1) / 2))
        ok &= kap == [Fr(0), 2 * lam * (lam + 1)]
    check(ok, "N=1")
    print("   N=1: T = 2 lambda(lambda+1) cos^2(theta/2), kappa = (0, 2 lambda(lambda+1)):", ok)
    # lambda < 1: negative coefficients (the hypothesis lambda>=1 cannot be dropped in the theorem as stated)
    ex = []
    for lam in [Fr(1, 2), Fr(9, 10), Fr(99, 100)]:
        for N in [2, 3, 6]:
            kap = kappa_by_elimination(T_in_t(N, lam), squares_in_t(N, (lam + 1) / 2))
            neg = [i for i, k in enumerate(kap) if k < 0]
            ex.append((str(lam), N, neg))
    print("   0<lambda<1: indices i with kappa_i<0 for (lambda,N):", ex)


def part_F():
    print("F. symbolic lambda: kappa_i as rational functions of lambda, N<=5   [EXACT, symbolic]")
    lam = sp.symbols('lam', positive=True)
    half = sp.Rational(1, 2)
    one = sp.Integer(1)
    for N in range(1, 6):
        mu = (lam + 1) / 2
        Tt = [sp.cancel(sp.together(c)) for c in T_in_t(N, lam, one)]
        sq = [[sp.cancel(sp.together(c)) for c in p] for p in squares_in_t(N, mu, one)]
        # elimination
        rem = list(Tt)
        kap = [None] * (N + 1)
        for i in range(N, -1, -1):
            kap[i] = sp.cancel(sp.together(rem[i] / sq[i][i]))
            rem = [sp.cancel(sp.together(r - kap[i] * c)) for r, c in zip(rem, sq[i] + [0] * (N + 1 - len(sq[i])))]
        check(all(r == 0 for r in rem), "elimination symbolic")
        q = lambda i_: sp.rf(lam + 1, i_) / sp.factorial(i_)
        for i in range(N + 1):
            M = N - i
            K = (sp.rf(lam, N) * (lam + N) / (lam * sp.factorial(N))
                 * (-1)**i * sp.rf(-N, i) * sp.rf(N + lam, i) * sp.rf(lam / 2 + 1, i) / (sp.rf(lam + 1 + i, i) * sp.rf((lam + 1) / 2, i))
                 * sp.rf(lam + half + i, M) / sp.rf(half, N))
            if M >= 2:
                Psi = sum(sp.rf(-M, s) * sp.rf(2 - M, s) * sp.rf(1 + i, s) * sp.rf(lam / 2 + 1 + i, s)
                          / (sp.rf(lam + 2 * i + 2, s) * sp.rf(sp.Rational(3, 2) - M, s) * sp.rf((3 - lam) / 2 - M, s) * sp.factorial(s))
                          for s in range(0, M - 1))
                Ph = sp.rf((lam - 1) / 2, M) * sp.rf(-half, M) / (sp.rf(lam + half + i, M) * sp.rf((lam + 1) / 2 + i, M)) * Psi
            else:
                Ph = sum(sp.rf(-M, s) * sp.rf(N + lam + i, s) * sp.rf(lam + 1 + i, s) * sp.rf(lam / 2 + 1 + i, s)
                         / (sp.rf(lam + half + i, s) * sp.rf((lam + 1) / 2 + i, s) * sp.rf(lam + 2 * i + 2, s) * sp.factorial(s))
                         for s in range(0, M + 1))
            kf = K * (q(i) - q(N - 1)) * Ph
            check(sp.cancel(sp.together(kf - kap[i])) == 0, "symbolic kappa N=%d i=%d" % (N, i))
        if N <= 3:
            print("   N=%d: kappa =" % N, [sp.factor(k) for k in kap])
    print("   the formula agrees with the unique expansion coefficients identically in lambda for 1<=N<=5")


def part_G():
    print("G. the theorem for irrational lambda, with the paper's formulas taken literally   [NUMERICAL, 40 digits]")
    import mpmath as mp
    mp.mp.dps = 40
    rnd = random.Random(5)
    worst = mp.mpf(0)
    minpos = None
    cnt = 0
    for lam in [mp.pi, mp.sqrt(2), mp.e + 3, mp.mpf(1) + mp.mpf(10)**(-6), mp.mpf(17) / 3 + mp.sqrt(5)]:
        mu = (lam + 1) / 2
        q = lambda i_: mp.rf(lam + 1, i_) / mp.factorial(i_)
        for N in range(1, 15):
            kap = []
            for i in range(N + 1):
                M = N - i
                K = (mp.rf(lam, N) * (lam + N) / (lam * mp.factorial(N))
                     * (-1)**i * mp.rf(-N, i) * mp.rf(N + lam, i) * mp.rf(lam / 2 + 1, i) / (mp.rf(lam + 1 + i, i) * mp.rf((lam + 1) / 2, i))
                     * mp.rf(lam + mp.mpf(1) / 2 + i, M) / mp.rf(mp.mpf(1) / 2, N))
                if M >= 2:
                    terms = [mp.rf(-M, s) * mp.rf(2 - M, s) * mp.rf(1 + i, s) * mp.rf(lam / 2 + 1 + i, s)
                             / (mp.rf(lam + 2 * i + 2, s) * mp.rf(mp.mpf(3) / 2 - M, s) * mp.rf((3 - lam) / 2 - M, s) * mp.factorial(s))
                             for s in range(0, M - 1)]
                    check(all(t > 0 for t in terms), "terms of Psi > 0 (numerical)")
                    Ph = (mp.rf((lam - 1) / 2, M) * mp.rf(-mp.mpf(1) / 2, M)
                          / (mp.rf(lam + mp.mpf(1) / 2 + i, M) * mp.rf((lam + 1) / 2 + i, M)) * mp.fsum(terms))
                elif M == 1:
                    Ph = mp.mpf(0)          # multiplied by q_{N-1}-q_{N-1}=0 anyway
                else:
                    Ph = mp.mpf(1)
                kap.append(K * (q(i) - q(N - 1)) * Ph)
            check(kap[N] > 0 and kap[N - 1] == 0 and all(k > 0 for k in kap[:max(N - 1, 0)]), "signs (numerical) N=%d" % N)
            if N >= 2:
                mk = min(kap[:N - 1]) / kap[N]
                minpos = mk if minpos is None else min(minpos, mk)
            A = [mp.rf(lam + 1, N - k) / mp.factorial(N - k) * mp.rf(lam, N + k) / mp.factorial(N + k) for k in range(N + 1)]
            for _ in range(12):
                th = mp.mpf(rnd.uniform(0, 6.283185307))          # all theta, not only |theta|<=pi
                T = A[0] + 2 * mp.fsum(A[k] * mp.cos(k * th) for k in range(1, N + 1))
                S = mp.fsum(kap[i] * (mp.gegenbauer(i, mu, mp.cos(th / 2)) / mp.gegenbauer(i, mu, 1))**2 for i in range(N + 1))
                T0 = A[0] + 2 * mp.fsum(A[1:])
                worst = max(worst, abs(T - S) / T0)
                cnt += 1
    check(worst < mp.mpf(10)**(-30), "numerical identity")
    print("   lambda in {pi, sqrt 2, e+3, 1+1e-6, 17/3+sqrt 5}, 1<=N<=14, 12 random theta in [0,2pi) each: %d points" % cnt)
    print("   max |T - sum kappa_i hatC_i^2| / T(0) = %s;  all kappa_i>0 (i<=N-2), kappa_{N-1}=0, kappa_N>0" % mp.nstr(worst, 3))


PARTS = [("A", part_A), ("B", part_B), ("C", part_C), ("D", part_D), ("E", part_E), ("F", part_F), ("G", part_G)]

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
