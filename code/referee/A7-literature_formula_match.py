r"""A7-literature: do the numbered formulas in the DLMF (as read on 26 Dec 2026)
coincide with the identities used in Section 5 of the paper?  All tests are
EXACT (fractions.Fraction); they check that the *reference* is the right one,
they are not proofs of the identities.

 (1) DLMF (16.4.14)  <->  paper eq. (whipple), cited there as AAR Theorem 3.3.3
 (2) DLMF (16.12.2)  <->  Clausen's formula as used for eq. (clausen)
 (3) DLMF (15.8.18)  <->  paper eq. (quadratic)
 (4) DLMF (16.10.1) (Fields-Wimp) with free sequences <-> paper eq. (expansion)
 (5) Askey-Gasper: DLMF (18.38.3) + Gasper's expansion: the squares are the
     \hat C_i^2 of the paper with alpha = lambda, i = n-2j
"""
from fractions import Fraction as F
from math import factorial, comb
import random

random.seed(7)


def poch(a, n):
    r = F(1)
    for i in range(n):
        r *= a + i
    return r


def rnd(lo=1, hi=9):
    return F(random.randint(lo, hi), random.randint(2, 7)) + F(1, 11)


def pFq_coeffs(num, den, order):
    out = []
    for s in range(order + 1):
        c = F(1)
        for a in num:
            c *= poch(F(a), s)
        for b in den:
            c /= poch(F(b), s)
        out.append(c / factorial(s))
    return out


def mul(p, q, order):
    r = [F(0)] * (order + 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            if i + j <= order:
                r[i + j] += a * b
    return r


# (1) Whipple, balanced terminating 4F3(1)
bad = 0
tests = 0
for n in range(0, 7):
    for _ in range(20):
        a, b, c, d, e = rnd(), rnd(), rnd(), rnd(), rnd()
        f = a + b + c - n + 1 - d - e          # DLMF condition a+b+c-n+1 = d+e+f
        den1 = [d, e, f]
        den2 = [d, a - e - n + 1, a - f - n + 1]
        if any(x.denominator == 1 and x <= 0 for x in den1 + den2):
            continue
        lhs = sum(pFq_coeffs([-n, a, b, c], den1, n))
        rhs = poch(e - a, n) * poch(f - a, n) / (poch(e, n) * poch(f, n)) * sum(pFq_coeffs([-n, a, d - b, d - c], den2, n))
        tests += 1
        bad += lhs != rhs
print("(1) DLMF 16.4.14 = paper (whipple): tests", tests, "failures", bad)

# (2) Clausen
bad = 0
ORDER = 12
for _ in range(20):
    a, b = rnd(), rnd()
    s = pFq_coeffs([a, b], [a + b + F(1, 2)], ORDER)
    lhs = mul(s, s, ORDER)
    rhs = pFq_coeffs([2 * a, 2 * b, a + b], [a + b + F(1, 2), 2 * a + 2 * b], ORDER)
    bad += lhs != rhs
print("(2) DLMF 16.12.2 = Clausen as used: 20 parameter pairs, orders 0..12, failures", bad)

# (3) quadratic transformation, power series in z
bad = 0
for _ in range(20):
    a, b = rnd(), rnd()
    c = a + b + F(1, 2)
    lhs = pFq_coeffs([2 * a, 2 * b], [c], ORDER)
    inner = [F(0), F(4), F(-4)]
    outer = pFq_coeffs([a, b], [c], ORDER)
    rhs = [F(0)] * (ORDER + 1)
    pw = [F(1)] + [F(0)] * ORDER
    for s in range(ORDER + 1):
        rhs = [x + outer[s] * y for x, y in zip(rhs, pw)]
        pw = mul(pw, inner, ORDER)
    bad += lhs != rhs
print("(3) DLMF 15.8.18 = paper (quadratic): 20 parameter pairs, orders 0..12, failures", bad)

# (4) Fields-Wimp: with A_s=(a)_s(alpha)_s(beta)_s z^s/(b)_s and C_s=(c)_s/((alpha)_s(beta)_s(d)_s)
#     DLMF (16.10.1) reads  sum A_s C_s x^s/s! =
#       sum_k (-1)^k/((g+k)_k k!) [sum_r A_{k+r}/((g+2k+1)_r r!)] sum_s (-k)_s (g+k)_s C_s x^s/s!
#     which is paper (expansion) with beta_s=A_s, alpha_s=C_s, gamma=g.
bad = 0
for N in range(0, 9):
    for _ in range(5):
        g = rnd()
        Aseq = [rnd() * random.choice([-1, 1]) for _ in range(N + 1)]
        Cseq = [rnd() * random.choice([-1, 1]) for _ in range(N + 1)]
        lhs = [Aseq[s] * Cseq[s] / factorial(s) for s in range(N + 1)]
        rhs = [F(0)] * (N + 1)
        for k in range(N + 1):
            w = F((-1) ** k) / (poch(g + k, k) * factorial(k)) * sum(Aseq[k + r] / (poch(g + 2 * k + 1, r) * factorial(r)) for r in range(N - k + 1))
            for s in range(k + 1):
                rhs[s] += w * poch(F(-k), s) * poch(g + k, s) * Cseq[s] / factorial(s)
        bad += lhs != rhs
print("(4) DLMF 16.10.1 = paper (expansion): 45 random sequences, failures", bad)


# (5) Askey-Gasper
def jacobi_sum(n, al):
    """sum_{m<=n} P_m^{(al,0)}(1-2t) as polynomial in t"""
    r = [F(0)] * (n + 1)
    for m in range(n + 1):
        c = poch(al + 1, m) / factorial(m)
        for s, x in enumerate(pFq_coeffs([-m, m + al + 1], [al + 1], m)):
            r[s] += c * x
    return r


bad_a = bad_b = bad_c = 0
for al in [F(1), F(2), F(5, 2), F(3), F(22, 7)]:
    for n in range(0, 9):
        S = jacobi_sum(n, al)
        closed = [poch(al + 2, n) / factorial(n) * x for x in pFq_coeffs([-n, n + al + 2, (al + 1) / 2], [al + 1, (al + 3) / 2], n)]
        bad_a += S != closed
        T = [F(0)] * (n + 1)
        for j in range(n // 2 + 1):
            c = (poch(F(1, 2), j) * poch(al / 2 + 1, n - j) * poch(al / 2 + F(3, 2), n - 2 * j) * poch(al + 1, n - 2 * j)
                 / (factorial(j) * poch(al / 2 + F(3, 2), n - j) * poch(al / 2 + F(1, 2), n - 2 * j) * factorial(n - 2 * j)))
            i = n - 2 * j
            sq = pFq_coeffs([-i, i + al + 1, (al + 1) / 2], [(al + 2) / 2, al + 1], i)
            mu = (al + 1) / 2                                # paper: mu=(lambda+1)/2
            paper = pFq_coeffs([-i, i + 2 * mu, mu], [2 * mu, mu + F(1, 2)], i)
            bad_c += sq != paper
            for s, x in enumerate(sq):
                T[s] += c * x
        bad_b += S != T
print("(5a) DLMF 18.38.3 closed form: failures", bad_a)
print("(5b) expansion of the Askey-Gasper sum in squares: failures", bad_b)
print("(5c) those squares = \\hat C_{n-2j}^2 of the paper with lambda = alpha: failures", bad_c)
