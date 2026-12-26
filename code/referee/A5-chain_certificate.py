"""A5-chain, part 4: EXACT certificate of the core inequality for small n, independent of Steps 1 and 3 of notes/PROOF-all-n.md.

Core inequality (this is what the chain takes from the pair theorem), for y_1 > y_2 >= 0 and all theta:
     cosh L_0 + 2 sum_{k=1}^m c_k cosh(L_k) cos k theta >= F_n(theta),     L_k = log h_k(y_1)/h_k(y_2).
Equivalently   sum_{|k|<=m} c_|k| phi(k^2) e^{ik theta} >= 0,   phi(k^2) = cosh L_k - 1 = (h_k(y_1)-h_k(y_2))^2 / (2 h_k(y_1) h_k(y_2)).

Newton interpolation of phi at nu_i = (m-i)^2 (an algebraic identity) gives
     sum_{|k|<=m} c_|k| phi(k^2) e^{ik theta} = (1/n) sum_{j=1}^m a_j j!^2 Q_j(theta),
     a_j = sum_{i<=j} (-1)^{j-i} phi((m-i)^2) / prod_{l != i, l<=j} |nu_i - nu_l| ,
     Q_j(theta) = sum_{|k|<=m-j} (n-|k|) C(m-|k|,j) C(m+|k|,j) e^{ik theta}.

Certificate for a given n, in exact integer arithmetic:
 (A) with cosh y_2 = 1+a, cosh y_1 = 1+a+d (a >= 0, d > 0: exactly the range y_1 > y_2 >= 0, y_2 = 0 included), every h_k is a
     polynomial in (a,d); after multiplication by the positive quantity 2 prod h_k(y_1)h_k(y_2) each a_j is a polynomial in (a,d).
     ALL its coefficients are >= 0.  Hence a_j >= 0 on the whole range.
 (B) Q_j, as a polynomial in x = cos theta with integer coefficients, has no root in (-1,1] and is positive at x = 1 (Sturm count).
Usage: python3 A5-chain_certificate.py 3 4 5 ...
"""
from fractions import Fraction as Q
from math import factorial as F, comb, lcm
import random
import sys
import time
import sympy as sp


def pmul(p, q):
    out = {}
    if len(p) > len(q):
        p, q = q, p
    for (a, b), c in p.items():
        for (e, f), g in q.items():
            k = (a + e, b + f)
            out[k] = out.get(k, 0) + c * g
    return out


def pev(p, a, d):
    return sum(c * a ** i * d ** j for (i, j), c in p.items())


def certificate(n):
    m = n - 1
    one = {(0, 0): 1}
    P1, P2 = [one], [one]
    for _ in range(m):
        P1.append(pmul(P1[-1], {(0, 0): 1, (1, 0): 1, (0, 1): 1}))
        P2.append(pmul(P2[-1], {(0, 0): 1, (1, 0): 1}))

    def h(k, T):
        out = {}
        for b in range((m - k) // 2 + 1):
            co = F(m) // (F(b) * F(b + k) * F(m - 2 * b - k)) * 2 ** (m - 2 * b - k)
            for key, c in T[m - 2 * b - k].items():
                out[key] = out.get(key, 0) + co * c
        return out

    H1 = [h(k, P1) for k in range(m + 1)]
    H2 = [h(k, P2) for k in range(m + 1)]
    diff2 = []
    for k in range(m + 1):
        dd = dict(H1[k])
        for key, c in H2[k].items():
            dd[key] = dd.get(key, 0) - c
        dd = {key: c for key, c in dd.items() if c}
        diff2.append(pmul(dd, dd) if dd else {})
    assert diff2[m] == {}                               # phi(m^2) = 0
    prods = [pmul(H1[k], H2[k]) for k in range(m + 1)]
    data = []
    ncoef = 0
    for j in range(1, m + 1):
        ks = [m - i for i in range(j + 1)]
        dens = []
        for i in range(j + 1):
            pr = 1
            for l in range(j + 1):
                if l != i:
                    pr *= abs(ks[i] ** 2 - ks[l] ** 2)
            dens.append(pr)
        Lc = 1
        for x in dens:
            Lc = lcm(Lc, x)
        num = {}
        for i in range(1, j + 1):
            t = diff2[ks[i]]
            for l in range(1, j + 1):
                if l != i:
                    t = pmul(t, prods[ks[l]])
            co = (-1) ** (j - i) * (Lc // dens[i])
            for key, c in t.items():
                num[key] = num.get(key, 0) + co * c
        num = {key: c for key, c in num.items() if c}
        assert num and all(c > 0 for c in num.values()), ('negative coefficient', n, j)
        assert all(key[1] >= 2 for key in num)          # factor d^2
        ncoef += len(num)
        data.append((j, ks, Lc, num))
    # (B)
    x = sp.symbols('x')
    Qpol = []
    for j in range(1, m + 1):
        q = {k: (n - k) * comb(m - k, j) * comb(m + k, j) for k in range(m - j + 1)}
        pol = sp.Poly(q[0] + 2 * sum(q[k] * sp.chebyshevt(k, x) for k in range(1, m - j + 1)), x)
        Qpol.append(pol)
        if pol.degree() == 0:
            assert pol.LC() > 0
            continue
        at_m1 = pol.eval(-1)
        assert at_m1 >= 0 and pol.eval(1) > 0
        assert pol.count_roots(-1, 1) == (1 if at_m1 == 0 else 0), ('root', n, j)
    # exact check of the decomposition identity at random rational points (guards against mistakes in the algebra above)
    rnd = random.Random(n)
    for _ in range(4):
        a, d = Q(rnd.randint(0, 30), rnd.randint(1, 9)), Q(rnd.randint(1, 30), rnd.randint(1, 9))
        cth = Q(rnd.randint(-12, 12), 12)
        T = [Q(1), cth]
        for k in range(2, m + 1):
            T.append(2 * cth * T[-1] - T[-2])
        hv1 = [pev(H1[k], a, d) for k in range(m + 1)]
        hv2 = [pev(H2[k], a, d) for k in range(m + 1)]
        phi = [(u - v) ** 2 / (2 * u * v) for u, v in zip(hv1, hv2)]
        left = phi[0] + 2 * sum(Q(n - k, n) * phi[k] * T[k] for k in range(1, m + 1))
        right = Q(0)
        for (j, ks, Lc, num), pol in zip(data, Qpol):
            den = Q(2 * Lc)
            for k in ks[1:]:
                den *= hv1[k] * hv2[k]
            aj = pev(num, a, d) / den
            assert aj > 0
            qv = pol.eval(sp.Rational(cth.numerator, cth.denominator))
            right += aj * F(j) ** 2 * Q(int(qv.p), int(qv.q))
        assert left == right / n and left >= 0
    return ncoef


for n in map(int, sys.argv[1:] or ['3', '4', '5', '6', '7', '8', '9', '10']):
    t = time.time()
    nc = certificate(n)
    print('n = %2d : core inequality CERTIFIED for all y_1 > y_2 >= 0, all theta (%d coefficients > 0, Q_1..Q_%d >= 0)  %.1f s'
          % (n, nc, n - 1, time.time() - t), flush=True)
