#!/usr/bin/env python3
"""A3-blind-squares, script 1: exact test of (*) by Sturm sequences.  EXACT.

  Q_{m,j}(theta) = sum_{|k|<=m-j} (m+1-|k|) binom(m-|k|,j) binom(m+|k|,j) e^{ik theta}

is written as an integer polynomial q(t) in t = cos^2(theta/2) in [0,1]
(e^{ik theta}+e^{-ik theta} = 2 T_k(2t-1)).  This file does NOT use the sum of
squares of the report: it is an independent test.

For every pair (m,j) in the range:
  * q(1) > 0 and q(0) >= 0 exactly;
  * q is split by multiplicity (Yun, own integer implementation); the product
    of the factors of ODD multiplicity must have no root in the open interval
    (0,1): counted with an own Sturm sequence;  hence q >= 0 on [0,1];
  * the number of distinct zeros of q in [0,1] is recorded.

Negative controls: 133 slightly spoiled polynomials must all be recognised as sign changing.

usage: python3 A3-blind-squares_1_sturm.py [mlo mhi]     (default 0 25)
       python3 A3-blind-squares_1_sturm.py large 0..4    (exact Sturm for selected large pairs, five parts)
       python3 A3-blind-squares_1_sturm.py cross         (compare the zero count with sympy for m<=16 and
                                                          check the derivative formula of the task for m<=6)
"""
import sys, time
from math import comb, gcd
from functools import reduce


def trim(p):
    while p and p[-1] == 0:
        p.pop()
    return p


def prim(p):
    """primitive part, sign kept"""
    g = reduce(gcd, p, 0)
    return [c // g for c in p] if g > 1 else p


def mul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for k, y in enumerate(b):
                r[i + k] += x * y
    return r


def add(a, b, cb=1):
    n = max(len(a), len(b))
    r = [0] * n
    for i, x in enumerate(a):
        r[i] += x
    for i, x in enumerate(b):
        r[i] += cb * x
    return trim(r)


def deriv(p):
    return trim([i * c for i, c in enumerate(p)][1:])


def pos_rem(a, b):
    """POSITIVE multiple of the remainder of a by b (integers)"""
    a = list(a)
    lb, db = b[-1], len(b) - 1
    s = 1 if lb > 0 else -1
    while a and len(a) - 1 >= db:
        la, da = a[-1], len(a) - 1
        # a*|lb| - s*la*x^(da-db)*b   kills the top term
        a = [abs(lb) * c for c in a]
        for i, c in enumerate(b):
            a[i + da - db] -= s * la * c
        a = prim(trim(a)) if trim(a) else []
    return a


def pgcd(a, b):
    a, b = prim(list(a)), prim(list(b))
    while b:
        a, b = b, pos_rem(a, b)
    return a if a[-1] > 0 else [-c for c in a]


def exact_div(a, b):
    """a/b in Q[t], returned as primitive integer polynomial with sign of the quotient's leading coeff"""
    from fractions import Fraction as F
    a = [F(c) for c in a]
    q = [F(0)] * (len(a) - len(b) + 1)
    while a:
        c = a[-1] / b[-1]
        k = len(a) - len(b)
        if k < 0:
            break
        q[k] = c
        for i, x in enumerate(b):
            a[i + k] -= c * x
        assert a[-1] == 0
        a.pop()
        while a and a[-1] == 0:
            a.pop()
    assert not a, "division not exact"
    l = 1
    for x in q:
        l = l * x.denominator // gcd(l, x.denominator)
    return prim([int(x * l) for x in q])


def yun(p):
    """square-free decomposition: list of (factor, multiplicity)"""
    out = []
    g = pgcd(p, deriv(p)) if len(p) > 1 else [1]
    w = exact_div(p, g)
    k = 1
    while len(w) > 1:
        y = pgcd(w, g)
        z = exact_div(w, y)
        if len(z) > 1:
            out.append((z, k))
        w = y
        g = exact_div(g, y)
        k += 1
    return out


def ev(p, x):  # x in {0,1}
    return p[0] if x == 0 else sum(p)


def sturm_count(p):
    """number of distinct roots of the square-free p in (0,1]"""
    seq = [p, deriv(p)]
    while len(seq[-1]) > 1:
        r = pos_rem(seq[-2], seq[-1])
        if not r:
            break
        seq.append([-c for c in r])

    def var(x):
        v = [ev(q, x) for q in seq]
        v = [c for c in v if c]
        return sum(1 for a, b in zip(v, v[1:]) if (a > 0) != (b > 0))

    return var(0) - var(1)


def roots01(p):
    """distinct roots of square-free p: (count in open (0,1), root at 0?, root at 1?)"""
    if len(p) <= 1:
        return 0, False, False
    r0, r1 = ev(p, 0) == 0, ev(p, 1) == 0
    if r0:
        p = trim(p[1:])
    if r1:
        p = exact_div(p, [-1, 1])
    n = sturm_count(p) if len(p) > 1 else 0
    return n, r0, r1


def qpoly(m, j, cheb):
    N = m - j
    q = [(m + 1) * comb(m, j) ** 2]
    for k in range(1, N + 1):
        c = 2 * (m + 1 - k) * comb(m - k, j) * comb(m + k, j)
        q = add(q, cheb[k], c)
    return q


def selftest():
    # (t-1/3)^3 (t-1/2)^2 (t+2):  one odd root in (0,1), double root not counted as odd
    p = [1]
    for f in ([-1, 3], [-1, 3], [-1, 3], [-1, 2], [-1, 2], [2, 1]):
        p = mul(p, f)
    dec = yun(p)
    assert sorted((len(f) - 1, k) for f, k in dec) == [(1, 1), (1, 2), (1, 3)]
    assert sum(roots01(f)[0] for f, k in dec if k % 2) == 1
    # chebyshev T_12(2t-1): 12 simple roots in (0,1)
    c = [[1], [-1, 2]]
    for k in range(2, 13):
        c.append(add(mul([-2, 4], c[-1]), c[-2], -1))
    assert roots01(c[12]) == (12, False, False)


def sign_change(q):
    """True iff the integer polynomial q changes sign in the open interval (0,1)"""
    return any(roots01(f)[0] > 0 for f, k in yun(q) if k % 2)


def negative_controls(cheb, mhi):
    """the test must have power: slightly spoiled polynomials must be caught"""
    caught = total = 0
    for m in range(3, min(mhi, 16) + 1):
        for j in range(0, m - 1):
            q = qpoly(m, j, cheb)
            # (a) lower q by (its value at t=1/3) + tiny amount: has a sign change in (0,1)
            N = len(q) - 1
            val = sum(c * 3 ** (N - i) for i, c in enumerate(q))       # 3^N q(1/3)
            big = 10 ** 30
            r = [c * 3 ** N * big for c in q]
            r[0] -= val * big + 1
            total += 1
            caught += sign_change(prim(trim(r)))
            # (b) replace the weight (m+1-|k|) by (m+2-|k|) for j=0: must become negative
            if j == 0:
                r = add(q, qpoly_const_weight(m, 0, cheb))
                total += 1
                caught += sign_change(prim(r))
    assert caught == total, (caught, total)
    return total


def qpoly_const_weight(m, j, cheb):
    N = m - j
    q = [comb(m, j) ** 2]
    for k in range(1, N + 1):
        q = add(q, cheb[k], 2 * comb(m - k, j) * comb(m + k, j))
    return q


def cross():
    from sympy import symbols, Poly, expand, diff, factorial, binomial
    t, z1, z2 = symbols("t z1 z2")
    cheb = [[1], [-1, 2]]
    for k in range(2, 17):
        cheb.append(add(mul([-2, 4], cheb[-1]), cheb[-2], -1))
    cnt = 0
    for m in range(1, 17):
        for j in range(0, m + 1):
            q = qpoly(m, j, cheb)
            a = sum(f.count_roots(0, 1) for f, _ in Poly(q[::-1], t).sqf_list()[1])
            b = sum(sum(roots01(f)) for f, _ in (yun(prim(q)) if len(q) > 1 else []))
            assert a == b, (m, j, a, b)
            cnt += 1
    print("number of distinct zeros of q in [0,1] agrees with sympy for", cnt, "pairs (m<=16)")
    for m in range(0, 7):
        f = expand(sum(z1 ** a * z2 ** (m - a) for a in range(m + 1)) ** 2)
        for j in range(0, m + 1):
            rhs = factorial(j) ** 2 * sum((m + 1 - abs(k)) * binomial(m - abs(k), j) * binomial(m + abs(k), j)
                                          * z1 ** (m - j + k) * z2 ** (m - j - k) for k in range(-(m - j), m - j + 1))
            assert expand(f - rhs) == 0
            f = expand(diff(f, z1, z2))
    print("(d1 d2)^j [((z1^n-z2^n)/(z1-z2))^2] = j!^2 sum(...) confirmed symbolically for all j<=m<=6")


LARGE = [[(100, 1), (100, 2), (100, 3), (100, 5), (100, 10), (100, 20), (100, 50), (100, 80), (100, 95), (100, 98)],
         [(150, 1), (150, 12), (400, 330), (1000, 940), (1000, 990), (5000, 4990)],
         [(151, 2), (150, 40), (150, 75), (300, 220), (10 ** 4, 10 ** 4 - 30)],
         [(180, 13), (10 ** 5, 10 ** 5 - 12), (10 ** 5, 10 ** 5 - 3), (2000, 1955)],
         [(165, 41)]]


def large(part):
    t0 = time.time()
    for m, j in LARGE[part]:
        N = m - j
        cheb = [[1], [-1, 2]]
        for k in range(2, N + 1):
            cheb.append(add(mul([-2, 4], cheb[-1]), cheb[-2], -1))
        q = prim(qpoly(m, j, cheb))
        assert ev(q, 1) > 0 and ev(q, 0) > 0 and len(pgcd(q, deriv(q))) == 1
        assert sturm_count(q) == 0, ("ZERO IN (0,1]", m, j)
        print(f"(m,j)=({m},{j}): no zero of q on [0,1], q>0 (exact Sturm, degree {N}); t={time.time()-t0:.1f}s", flush=True)


def main():
    if len(sys.argv) == 2 and sys.argv[1] == "cross":
        return cross()
    if len(sys.argv) == 3 and sys.argv[1] == "large":
        return large(int(sys.argv[2]))
    mlo, mhi = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (0, 25)
    selftest()
    t0 = time.time()
    cheb = [[1], [-1, 2]]
    for k in range(2, mhi + 1):
        cheb.append(add(mul([-2, 4], cheb[-1]), cheb[-2], -1))
    if mhi >= 3:
        print("negative controls caught:", negative_controls(cheb, mhi))
    pairs = strict = 0
    zero_list = {}
    for m in range(mlo, mhi + 1):
        for j in range(0, m + 1):
            q = prim(qpoly(m, j, cheb))
            assert ev(q, 1) > 0 and ev(q, 0) >= 0, (m, j)
            zeros = 0
            for f, mult in (yun(q) if len(q) > 1 else []):
                n, r0, r1 = roots01(f)
                if mult % 2:
                    assert n == 0, ("SIGN CHANGE => COUNTEREXAMPLE", m, j)
                zeros += n + r0 + r1
            pairs += 1
            if zeros == 0:
                strict += 1
            else:
                zero_list[(m, j)] = zeros
    print(f"m in [{mlo},{mhi}], all 0<=j<=m: {pairs} pairs, Q>=0 in every case (exact Sturm).")
    print(f"  strictly positive on the whole circle: {strict} pairs")
    z0 = {k: v for k, v in zero_list.items() if k[1] == 0}
    z1 = {k: v for k, v in zero_list.items() if k[1] > 0}
    print(f"  with zeros: j=0: {len(z0)} pairs; j>=1: {len(z1)} pairs, all with m-j=1: {all(m - j == 1 for m, j in z1)}")
    print(f"  time {time.time()-t0:.1f} s")


if __name__ == "__main__":
    main()
