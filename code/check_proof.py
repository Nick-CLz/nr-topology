#!/usr/bin/env python3
"""Computer checks for paper/proof.tex ("A proof of the Nikolov-Rafailov conjecture").

The proof in the paper does not use a computer.  This script is a safeguard: it recomputes the displayed identities
and inequalities, exactly (rational arithmetic) where that is possible and with many digits otherwise.

    python3 check_proof.py squares     Section 4 and 5: Q_j, T, G, R, Clausen, inversion, Whipple, kappa_i  (EXACT)
    python3 check_proof.py monotone    Section 2 and 6: h_k, u, the ODE, signs of the nu-derivatives         (NUMERICAL)
    python3 check_proof.py kernel      Theorem 1.2 and 7.1: cosine sums and the pair kernel, real p >= n-1    (NUMERICAL)
    python3 check_proof.py topology    Section 8: the family Phi, nondegeneracy, orientation, limit systems   (NUMERICAL)
    python3 check_proof.py large [n ...]   Theorem 7.1 for large n (default 607 1500 4000)                    (NUMERICAL)
    python3 check_proof.py negative [n ...] Section 9: shifts H < 0                                             (NUMERICAL)
    python3 check_proof.py all

Every check prints the number of cases; a failed assertion stops the script with a nonzero exit code.
"""
import sys, time, random
from fractions import Fraction as F
from math import comb, factorial

def rf(a, s):
    r = F(1) if isinstance(a, (F, int)) else type(a)(1)
    for i in range(s):
        r = r * (a + i)
    return r

def report(name, count, extra=''):
    print(f'  ok  {name}: {count} cases{(" - " + extra) if extra else ""}', flush=True)

# ---------------------------------------------------------------- exact polynomials (lists of Fractions, low degree first)
def padd(p, q, c=F(1)):
    n = max(len(p), len(q)); r = [F(0)] * n
    for i, v in enumerate(p): r[i] += v
    for i, v in enumerate(q): r[i] += c * v
    return r
def pmul(p, q):
    r = [F(0)] * (len(p) + len(q) - 1)
    for i, v in enumerate(p):
        if v:
            for j, w in enumerate(q): r[i + j] += v * w
    return r
def trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0: p.pop()
    return p
def same(p, q): return trim(p) == trim(q)

def squares():
    rnd = random.Random(1)
    # cos(k theta) as a polynomial in t = sin^2(theta/2): Chebyshev recursion with cos(theta) = 1 - 2t
    KM = 44
    cosk = [[F(1)], [F(1), F(-2)]]
    for k in range(2, KM + 1):
        cosk.append(padd(pmul([F(2), F(-4)], cosk[-1]), cosk[-2], F(-1)))
    for k in range(1, KM + 1):
        assert same(cosk[k], [rf(F(-k), s) * rf(F(k), s) / (rf(F(1, 2), s) * factorial(s)) for s in range(k + 1)])
    report('cos(k theta) = 2F1(-k,k;1/2;t)', KM)

    # (eq:QT) and the product formula of Section 4
    cnt = 0
    for m in range(1, 17):
        n = m + 1
        for j in range(m + 1):
            lam, N = j + 1, m - j
            for k in range(m + 1):
                prod = 1
                for i in range(j): prod *= (m - i) ** 2 - k * k
                assert prod == factorial(j) ** 2 * comb(m - k, j) * comb(m + k, j)
                if k <= N:
                    q = (n - k) * comb(m - k, j) * comb(m + k, j)
                    t = rf(F(lam + 1), N - k) / factorial(N - k) * rf(F(lam), N + k) / factorial(N + k)
                    assert q == (j + 1) * t
                cnt += 1
    report('product formula and Q_j = (j+1) T_{m-j}^{j+1}', cnt)

    lams = [F(1), F(3, 2), F(2), F(11, 7), F(3), F(4), F(23, 5), F(5), F(7), F(10), F(101, 100), F(25)]
    cntG = cntT = cntK = cntC = 0; minK = None
    for lam in lams:
        mu = (lam + 1) / 2
        for N in range(1, 12):
            g = lambda k: rf(lam, N - k) * rf(lam, N + k) / (factorial(N - k) * factorial(N + k))
            G = [g(0)]; R = [F(0)]; T = [rf(lam + 1, N) / factorial(N) * rf(lam, N) / factorial(N)]
            for k in range(1, N + 1):
                G = padd(G, cosk[k], 2 * g(k)); R = padd(R, cosk[k], 2 * k * g(k))
                T = padd(T, cosk[k], 2 * rf(lam + 1, N - k) / factorial(N - k) * rf(lam, N + k) / factorial(N + k))
            assert same([lam * c for c in T], padd([(lam + N) * c for c in G], R, F(-1)))                     # (eq:TGR)
            F21 = [rf(F(-N), s) * rf(N + lam, s) / (rf(lam + F(1, 2), s) * factorial(s)) for s in range(N + 1)]
            F32 = [rf(F(-N), s) * rf(N + lam, s) / (rf(F(1, 2), s) * rf(lam + 1, s)) for s in range(N + 1)]
            cG = rf(lam, N) * rf(lam + F(1, 2), N) / (factorial(N) * rf(F(1, 2), N))
            cR = rf(lam, N) * rf(lam, N + 1) / (lam * factorial(N) * factorial(N - 1))
            assert same(G, [cG * c for c in F21]) and same(R, [cR * c for c in F32])                            # (eq:G), (eq:R)
            # the recursion for A_s, B_s in the proof of Lemma 5.2
            P = lambda s, k: F(factorial(k + s - 1), factorial(k - s)) if k >= s else F(0)
            A = [sum(k * k * P(s, k) * g(k) for k in range(1, N + 1)) for s in range(N + 1)]
            B = [sum(P(s, k) * g(k) for k in range(1, N + 1)) for s in range(N + 2)]
            for s in range(1, N + 1): assert (lam + s) * A[s] == s * N * (N + lam) * B[s]
            for s in range(0, N + 1): assert B[s + 1] == A[s] - s * s * B[s]
            for s in range(N + 1): assert A[s] == A[0] * (-1) ** s * factorial(s) * rf(F(-N), s) * rf(N + lam, s) / rf(lam + 1, s)
            q = lambda i: rf(lam + 1, i) / factorial(i)
            pre = rf(lam, N) * (lam + N) / (lam * factorial(N))
            assert same(T, [pre * (rf(lam + F(1, 2), N) / rf(F(1, 2), N) * a - q(N - 1) * b) for a, b in zip(F21, F32)])   # (eq:Tt)
            cntG += 1
            # squares of the normalised Gegenbauer polynomials as polynomials in t (recursion in x, then x^2 = 1 - t)
            C = [[F(1)], [F(0), 2 * mu]]
            for i in range(1, N): C.append(padd([2 * (i + mu) / (i + 1) * c for c in [F(0)] + C[i]], C[i - 1], -(i + 2 * mu - 1) / (i + 1)))
            sq = []
            for i in range(N + 1):
                val1 = sum(C[i]); assert val1 == rf(2 * mu, i) / factorial(i) == q(i)
                p = pmul(C[i], C[i]); assert all(p[a] == 0 for a in range(1, len(p), 2))
                s = [F(0)]; w = [F(1)]
                for a in range(0, len(p), 2):
                    s = padd(s, w, p[a] / val1 ** 2); w = pmul(w, [F(1), F(-1)])
                assert same(s, [rf(F(-i), r) * rf(i + 2 * mu, r) * rf(mu, r) / (rf(2 * mu, r) * rf(mu + F(1, 2), r) * factorial(r)) for r in range(i + 1)])  # (eq:clausen)
                sq.append(s); cntC += 1
            S = [F(0)]
            for i in range(N + 1):
                M = N - i
                f43 = lambda up, lo: sum(rf(up[0], s) * rf(up[1], s) * rf(up[2], s) * rf(up[3], s) / (rf(lo[0], s) * rf(lo[1], s) * rf(lo[2], s) * factorial(s)) for s in range(M + 1))
                Phi1 = f43((F(-M), N + lam + i, lam + 1 + i, lam / 2 + 1 + i), (lam + F(1, 2) + i, (lam + 1) / 2 + i, lam + 2 * i + 2))
                Phi2 = f43((F(-M), N + lam + i, F(1 + i), lam / 2 + 1 + i), (F(1, 2) + i, (lam + 1) / 2 + i, lam + 2 * i + 2))
                b1 = rf(F(-N), i) * rf(N + lam, i) * rf(lam + 1, i) * rf(lam / 2 + 1, i) / (rf(lam + F(1, 2), i) * rf((lam + 1) / 2, i))
                b2 = rf(F(-N), i) * rf(N + lam, i) * factorial(i) * rf(lam / 2 + 1, i) / (rf(F(1, 2), i) * rf((lam + 1) / 2, i))
                k1 = pre * (-1) ** i / (factorial(i) * rf(lam + 1 + i, i)) * (rf(lam + F(1, 2), N) / rf(F(1, 2), N) * b1 * Phi1 - q(N - 1) * b2 * Phi2)   # (eq:kappa1)
                assert Phi1 == rf(F(1, 2) + i, M) / rf(lam + F(1, 2) + i, M) * Phi2                                        # (eq:first)
                K = pre * (-1) ** i * rf(F(-N), i) * rf(N + lam, i) * rf(lam / 2 + 1, i) / (rf(lam + 1 + i, i) * rf((lam + 1) / 2, i)) * rf(lam + F(1, 2) + i, M) / rf(F(1, 2), N)
                k2 = K * (q(i) - q(N - 1)) * Phi1                                                                            # (eq:kappa2)
                assert K > 0 and k1 == k2
                if M >= 2 and lam > 1:
                    terms = [rf(F(-M), s) * rf(F(2 - M), s) * rf(F(1 + i), s) * rf(lam / 2 + 1 + i, s) / (rf(lam + 2 * i + 2, s) * rf(F(3, 2) - M, s) * rf((3 - lam) / 2 - M, s) * factorial(s)) for s in range(M - 1)]
                    assert min(terms) > 0
                    assert Phi1 == rf((lam - 1) / 2, M) * rf(F(-1, 2), M) / (rf(lam + F(1, 2) + i, M) * rf((lam + 1) / 2 + i, M)) * sum(terms)   # (eq:second)
                    assert Phi1 < 0 and k2 > 0
                if i == N: assert k2 > 0
                if i == N - 1: assert k2 == 0
                if lam == 1 and i < N: assert k2 == 0
                S = padd(S, sq[i], k2); cntK += 1
            assert same(S, T); cntT += 1                                                                                    # Theorem 5.1
    report('T, G, R, the recursions for A_s and B_s, (eq:Tt)', cntG, 'lambda in ' + ', '.join(map(str, lams)))
    report('Clausen (both parities)', cntC)
    report('kappa_i: (kappa1) = (kappa2), both Whipple steps, signs', cntK)
    report('Theorem 5.1: T = sum kappa_i C_i^2', cntT)

    cnt = 0
    for _ in range(40):                                                                                                     # Lemma 5.3
        gam = F(rnd.randint(1, 60), rnd.randint(1, 9)); S = 9
        al = [F(rnd.choice([-1, 1]) * rnd.randint(1, 20), rnd.randint(1, 20)) for _ in range(S + 1)]
        p = [[rf(F(-i), s) * rf(i + gam, s) / factorial(s) * al[s] for s in range(i + 1)] for i in range(S + 1)]
        for s in range(S + 1):
            tot = [F(0)]
            for i in range(s + 1): tot = padd(tot, p[i], F((-1) ** i * comb(s, i)) / (rf(gam + i, i) * rf(gam + 2 * i + 1, s - i)))
            assert same(tot, [F(0)] * s + [al[s]]); cnt += 1
    report('Lemma 5.3 (inversion), random alpha and gamma', cnt)

    cnt = 0
    while cnt < 400:                                                                                                        # Whipple's transformation as quoted
        M = rnd.randint(0, 7); r = lambda: F(rnd.randint(-40, 60), rnd.choice([7, 11, 13]))
        a, b, c, d, e = r(), r(), r(), r(), r(); f = a + b + c + 1 - M - d - e
        lo = [d, e, f, a - e - M + 1, a - f - M + 1]
        if any(x.denominator == 1 for x in lo): continue
        L = sum(rf(F(-M), s) * rf(a, s) * rf(b, s) * rf(c, s) / (rf(d, s) * rf(e, s) * rf(f, s) * factorial(s)) for s in range(M + 1))
        Rr = sum(rf(F(-M), s) * rf(a, s) * rf(d - b, s) * rf(d - c, s) / (rf(d, s) * rf(lo[3], s) * rf(lo[4], s) * factorial(s)) for s in range(M + 1))
        assert L == rf(e - a, M) * rf(f - a, M) / (rf(e, M) * rf(f, M)) * Rr; cnt += 1
    report("Whipple's transformation as quoted, random parameters", cnt)

    # control: the theorem must fail for lambda < 1
    lam, N = F(9, 10), 6
    val = sum((1 if k == 0 else 2) * rf(lam + 1, N - k) / factorial(N - k) * rf(lam, N + k) / factorial(N + k) * sum(c * F(3, 4) ** s for s, c in enumerate(cosk[k])) for k in range(N + 1))
    neg = min(float(sum((1 if k == 0 else 2) * rf(lam + 1, N - k) / factorial(N - k) * rf(lam, N + k) / factorial(N + k) * sum(c * F(x, 200) ** s for s, c in enumerate(cosk[k])) for k in range(N + 1))) for x in range(201))
    assert neg < 0
    report('control: T_6^{9/10} takes negative values', 1, f'minimum on a grid {neg:.4f}')

# ---------------------------------------------------------------- numerical parts
def monotone():
    import mpmath as mp
    mp.mp.dps = 60
    J = 14                                                      # Taylor coefficients in nu up to order J-1
    def jmul(a, b): return [mp.fsum(a[i] * b[k - i] for i in range(k + 1)) for k in range(J)]
    def jdiv(a, b):
        c = []
        for k in range(J): c.append((a[k] - mp.fsum(c[i] * b[k - i] for i in range(k))) / b[0])
        return c
    def jexp(a):
        e = [mp.e ** a[0]]
        for k in range(1, J): e.append(mp.fsum(i * a[i] * e[k - i] for i in range(1, k + 1)) / k)
        return e
    def jlog(a):
        l = [mp.log(a[0])]
        for k in range(1, J): l.append((a[k] - mp.fsum(i * l[i] * a[k - i] for i in range(1, k)) / k) / a[0])
        return l
    def jsqrt(v):                                               # sqrt(v + eps)
        s = mp.sqrt(v); return [s * mp.binomial(mp.mpf(1) / 2, k) / v ** k for k in range(J)]
    def u_jet(y, p, kap, deriv=False):                          # u and u' as jets in nu
        q2 = mp.e ** (-2 * y); term = [mp.mpf(1)] + [mp.mpf(0)] * (J - 1); S = term[:]; D = [mp.mpf(0)] * J; b = 0
        while True:
            b += 1
            num = kap[:]; num[0] += b - 1 - p
            den = kap[:]; den[0] += b
            term = jdiv(jmul(term, num), den); fac = (b - 1 - p) / b * q2; term = [fac * x for x in term]
            S = [x + z for x, z in zip(S, term)]; D = [x - 2 * b * z for x, z in zip(D, term)]
            if max(abs(x) for x in term) == 0 or (b > p + 2 and max(abs(x) for x in term) < mp.mpf(10) ** (-mp.mp.dps - 5)): break
        ex = jexp([(p - kap[0]) * y] + [-x * y for x in kap[1:]])
        pk = [-x for x in kap]; pk[0] += p
        up = [x + z for x, z in zip(jmul(pk, S), D)]
        return jmul(ex, S), jmul(ex, up)
    # h_k: series against the integral, h_k(0), positivity
    cnt = 0
    for p in (mp.mpf(1), mp.mpf('1.3'), mp.mpf('2.5'), mp.mpf(4), mp.mpf('6.75')):
        for k in range(0, int(p) + 3):
            for y in (mp.mpf('0.15'), mp.mpf('0.8'), mp.mpf(2)):
                I = (-1) ** k * mp.quad(lambda s: (2 * mp.cosh(y) - 2 * mp.cos(s)) ** p * mp.cos(k * s), mp.linspace(0, mp.pi, 9)) / mp.pi
                h = (-1) ** k * mp.rf(-p, k) / mp.factorial(k) * mp.e ** ((p - k) * y) * mp.hyp2f1(-p, k - p, k + 1, mp.e ** (-2 * y))
                assert abs(I - h) < mp.mpf(10) ** (-22) * (1 + abs(h)), (p, k, y, I - h)
                if k <= p: assert h > 0
                cnt += 1
            h0 = mp.gamma(2 * p + 1) * mp.rgamma(p + k + 1) * mp.rgamma(p - k + 1)
            I0 = (-1) ** k * mp.quad(lambda s: (2 - 2 * mp.cos(s)) ** p * mp.cos(k * s), mp.linspace(0, mp.pi, 9)) / mp.pi
            assert abs(I0 - h0) < mp.mpf(10) ** (-12), (p, k, I0 - h0)
            if k <= p: assert h0 > 0
    report('(eq:hkseries), h_k(0), positivity for k <= p', cnt)
    # ODE and Schroedinger form for real kappa: exact cancellation of the coefficients, tested as a residual
    cnt = 0
    for p in (mp.mpf(1), mp.mpf('2.2'), mp.mpf(5), mp.mpf('7.9')):
        for kap in (mp.mpf(0), mp.mpf('0.4'), mp.mpf('1.7'), mp.mpf('4.9'), mp.mpf(9)):
            U = lambda y: mp.e ** ((p - kap) * y) * mp.hyp2f1(-p, kap - p, kap + 1, mp.e ** (-2 * y))
            for y in (mp.mpf('0.3'), mp.mpf('1.1'), mp.mpf(3)):
                h = mp.mpf(10) ** (-15)
                d1 = (U(y + h) - U(y - h)) / (2 * h); d2 = (U(y + h) - 2 * U(y) + U(y - h)) / h ** 2
                res = d2 - 2 * p * mp.coth(y) * d1 + (p * p - kap * kap) * U(y)
                assert abs(res) < mp.mpf(10) ** (-20) * (1 + abs(d2) + abs(U(y))), (p, kap, y, res)
                assert U(y) > 0; cnt += 1
    report('Lemma 6.1: ODE residual, u > 0 (real p and kappa)', cnt)
    # signs of the nu-derivatives of b = u'/u inside (0, p^2) and beyond, and of phi = cosh L - 1 on (0, p^2)
    cnt = cnt2 = 0; smallest = mp.inf
    for p in (mp.mpf(1), mp.mpf('1.6'), mp.mpf(3), mp.mpf('5.5'), mp.mpf(9), mp.mpf(16)):
        for frac in (mp.mpf('0.02'), mp.mpf('0.3'), mp.mpf('0.7'), mp.mpf('0.98'), mp.mpf('1.8')):
            nu = frac * p * p; kap = jsqrt(nu); us = []
            for y in (mp.mpf('0.25'), mp.mpf('0.7'), mp.mpf('1.6'), mp.mpf(3)):
                u, up = u_jet(y, p, kap); b = jdiv(up, u); us.append(u)
                for j in range(1, J):
                    v = (-1) ** j * b[j]; assert v > 0, (p, frac, y, j, v); cnt += 1
                if frac < 1: assert b[0] > 0
            if frac < 1:
                for i2 in range(len(us)):
                    for i1 in range(i2 + 1, len(us)):
                        L = [x - z for x, z in zip(jlog(us[i1]), jlog(us[i2]))]
                        e = jexp(L); f = jexp([-x for x in L]); phi = [(x + z) / 2 for x, z in zip(e, f)]; phi[0] -= 1
                        assert L[0] > 0
                        for j in range(J): assert (-1) ** j * phi[j] > 0; cnt2 += 1
    report('Prop. 6.2(i): (-1)^j d^j b/d nu^j > 0', cnt, f'orders 1..{J-1}, real p')
    report('phi = cosh L - 1 satisfies (eq:cm) strictly', cnt2)
    cnt = 0
    for p in (mp.mpf(1), mp.mpf('1.01'), mp.mpf('2.6'), mp.mpf(12)):
        for y in (mp.mpf('0.001'), mp.mpf('0.05'), mp.mpf('0.5'), mp.mpf(2), mp.mpf(8)):
            q2 = mp.e ** (-2 * y)
            u = mp.hyp2f1(-p, -p, 1, q2); du = p * u - 2 * q2 * p * p * mp.hyp2f1(1 - p, 1 - p, 2, q2)
            assert 0 < du / u < p; cnt += 1
    report('Prop. 6.2(iii): 0 < b(y;0) < p', cnt)

def kernel():
    import mpmath as mp
    mp.mp.dps = 40
    rnd = random.Random(7)
    def h(k, y, p):
        if y == 0: return mp.gamma(2 * p + 1) / (mp.gamma(p + k + 1) * mp.gamma(p - k + 1))
        return (-1) ** k * mp.rf(-p, k) / mp.factorial(k) * mp.e ** ((p - k) * y) * mp.hyp2f1(-p, k - p, k + 1, mp.e ** (-2 * y))
    cnt = 0; worst = mp.inf
    for n in (2, 3, 4, 6, 9, 14):
        m = n - 1
        for dp in ('0', '0.01', '0.5', '1', '3.7'):
            p = mp.mpf(m) + mp.mpf(dp)
            for (y1, y2) in ((mp.mpf('0.01'), mp.mpf(0)), (mp.mpf('0.4'), mp.mpf(0)), (mp.mpf('0.31'), mp.mpf('0.3')), (mp.mpf(1), mp.mpf('0.2')), (mp.mpf('2.5'), mp.mpf(2)), (mp.mpf(6), mp.mpf('0.7')),
                             (mp.mpf(rnd.uniform(.5, 3)), mp.mpf(rnd.uniform(0, .5)))):
                L = [mp.log(h(k, y1, p) / h(k, y2, p)) for k in range(m + 1)]
                assert all(x >= 0 for x in L[:m]) and 0 < L[0] < p * (y1 - y2)
                ch = [mp.cosh(x) for x in L]; top = mp.cosh(p * (y1 - y2)); scale = ch[0] - 1
                for l in range(0, 4 * n + 1):
                    th = mp.pi * l / (2 * n)
                    S = scale + 2 * mp.fsum((1 - mp.mpf(k) / n) * (ch[k] - 1) * mp.cos(k * th) for k in range(1, m + 1))
                    Fn = 1 + 2 * mp.fsum((1 - mp.mpf(k) / n) * mp.cos(k * th) for k in range(1, m + 1))
                    V = S + Fn + top - ch[0]
                    assert S > -mp.mpf(10) ** (-30) * scale, (n, p, y1, y2, l, S)
                    assert Fn > -mp.mpf(10) ** (-35) and V > 0
                    worst = min(worst, S / scale); cnt += 1
    report('Theorem 7.1: S >= 0 and V > 0, real p >= n-1', cnt, f'smallest S/(cosh L_0 - 1) = {mp.nstr(worst, 5)}')
    # Theorem 1.2 for other completely monotone data on [0, m^2]
    cnt = 0
    for n in range(2, 16):
        m = n - 1; M2 = mp.mpf(m * m)
        fam = [lambda v, a=a: (M2 - v) ** a for a in range(0, m + 1)] + [lambda v, a=a: 1 / (v + a) for a in (mp.mpf('0.01'), mp.mpf(3), M2)] \
            + [lambda v: m - mp.sqrt(v), lambda v: mp.log((M2 + 1) / (v + 1)) if v < M2 else mp.log((M2 + 1) / (v + 1)), lambda v: mp.e ** (-v / 5)]
        for f in fam:
            vals = [f(mp.mpf(k * k)) for k in range(m + 1)]
            for l in range(0, 6 * n + 1):
                th = mp.pi * l / (3 * n)
                S = vals[0] + 2 * mp.fsum((1 - mp.mpf(k) / n) * vals[k] * mp.cos(k * th) for k in range(1, m + 1))
                assert S > -mp.mpf(10) ** (-30) * (1 + abs(vals[0])), (n, l, S); cnt += 1
    report('Theorem 1.2 for (m^2-nu)^j, 1/(nu+a), m-sqrt(nu), log, exp', cnt)
    # controls
    n = 6; m = 5
    bad = min(sum((1 if k == 0 else 2) * (1 - mp.mpf(k) / n) * (k * k) ** 1 * mp.cos(k * mp.pi * l / 60) for k in range(m + 1)) for l in range(121))
    assert bad < 0
    p = mp.mpf('4.3'); y1, y2 = mp.mpf(2), mp.mpf('0.1'); neg = 0
    L = [mp.log(abs(h(k, y1, p) / h(k, y2, p))) for k in range(m + 1)]
    assert min(L) < 0
    report('controls: an increasing phi fails; for p < n-1 some L_k is negative', 2, f'{mp.nstr(bad, 4)}, {mp.nstr(min(L), 4)}')

def topology():
    import mpmath as mp, itertools
    mp.mp.dps = 40
    rnd = random.Random(3)
    def gam(m, k, b): return mp.mpf(factorial(m)) / (factorial(b) * factorial(b + k) * factorial(m - 2 * b - k))
    def E(x, H, m):
        out = []
        for k in range(1, m + 1):
            out.append(mp.fsum(z ** k * mp.fsum(gam(m, k, b) * abs(z) ** (2 * b) * (H + 1 + abs(z) ** 2) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1)) for z in x))
        return out
    def Phi(a, al, be, m):
        out = []
        for k in range(1, m + 1):
            out.append(mp.fsum(z ** k * mp.fsum(gam(m, k, b) * (al * be * (1 - be)) ** b * abs(z) ** (2 * b) * (be + (1 - be) * abs(z) ** 2) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1)) for z in a))
        return out
    cnt = 0
    for n in range(2, 9):
        m = n - 1
        for H in (mp.mpf('-0.9'), mp.mpf('-0.2'), mp.mpf(0), mp.mpf('0.37'), mp.mpf(12)):
            x = [mp.mpc(rnd.gauss(0, 1), rnd.gauss(0, 1)) for _ in range(n)]; nx = mp.sqrt(mp.fsum(abs(z) ** 2 for z in x))
            # E_k against the definition through Fourier coefficients (exact quadrature for trigonometric polynomials)
            K = 2 * m + 2; e = E(x, H, m)
            for k in range(1, m + 1):
                c = mp.fsum(mp.fsum((H + abs(mp.expjpi(mp.mpf(2 * l) / K) - z) ** 2) ** m for z in x) * mp.expjpi(mp.mpf(2 * l * k) / K) for l in range(K)) / K
                assert abs(c - (-1) ** k * e[k - 1]) < mp.mpf(10) ** (-28) * (1 + abs(e[k - 1])), (n, H, k)
            al = 1 / (1 + H); be = (1 + H) / (1 + H + nx ** 2); ph = Phi([z / nx for z in x], al, be, m)
            for k in range(1, m + 1):
                assert abs(e[k - 1] - nx ** k * (1 + H + nx ** 2) ** (m - k) * ph[k - 1]) < mp.mpf(10) ** (-28) * (1 + abs(e[k - 1])); cnt += 1
    report('(eq:Ek) against Fourier coefficients and (eq:EPhi)', cnt)
    # nondegeneracy and orientation at labelled polygons, on the closed square and beyond (alpha > 1)
    cnt = 0; mn = mp.inf
    for n in range(2, 8):
        m = n - 1; w = mp.expjpi(mp.mpf(2) / n)
        for (al, be) in ((0, 0), (0, '0.5'), (0, 1), ('0.5', '0.5'), (1, 0), (1, 1), (1, '0.5'), (1, '0.1'), (1, '0.9'), (3, '0.5'), ('0.3', '0.8')):
            al, be = mp.mpf(al), mp.mpf(be)
            perm = list(range(n)); rnd.shuffle(perm)
            a = [w ** j / mp.sqrt(n) for j in perm]
            assert max(abs(v) for v in Phi(a, al, be, m)) < mp.mpf(10) ** (-35)
            basis = []                                           # orthonormal complex basis of the complement of a
            for l in range(1, n): basis.append([a[j] * w ** (perm[j] * l) for j in range(n)])
            hh = mp.mpf(10) ** (-14); J = mp.matrix(2 * m, 2 * m)
            for c, v in enumerate(basis):
                for part in (0, 1):
                    d = [z * (mp.mpc(0, 1) if part else 1) for z in v]
                    fp = Phi([z + hh * q for z, q in zip(a, d)], al, be, m); fm = Phi([z - hh * q for z, q in zip(a, d)], al, be, m)
                    for k in range(m):
                        val = (fp[k] - fm[k]) / (2 * hh); J[2 * k, 2 * c + part] = val.real; J[2 * k + 1, 2 * c + part] = val.imag
            det = mp.det(J); assert det > 0, (n, al, be, det); mn = min(mn, det); cnt += 1
    report('nondegenerate zeros of index +1 at polygons', cnt, f'smallest determinant {mp.nstr(mn, 5)}')
    # limit systems: pair kernel with eta(r) = log(beta/r + (1-beta) r)
    cnt = 0; mnV = mp.inf
    for n in (2, 3, 5, 9, 20):
        m = n - 1
        for be in (mp.mpf(0), mp.mpf('0.2'), mp.mpf('0.5'), mp.mpf('0.95')):
            eta = lambda r: mp.log(be / r + (1 - be) * r)
            for (r, s) in ((mp.mpf('0.5'), mp.mpf('0.51')), (mp.mpf('0.2'), mp.mpf(3)), (mp.mpf(1), mp.mpf('1.4')), (mp.mpf('0.05'), mp.mpf('0.3'))):
                tau = abs(eta(r) - eta(s)); lg = abs(mp.log(r / s)); assert tau <= lg * (1 + mp.mpf(10) ** (-30))
                for l in range(0, 4 * n + 1):
                    th = mp.pi * l / (2 * n)
                    V = mp.cosh(m * lg) + 2 * mp.fsum((1 - mp.mpf(k) / n) * mp.cosh((m - k) * tau) * mp.cos(k * th) for k in range(1, m + 1))
                    assert V > 0, (n, be, r, s, l, V); mnV = min(mnV, V); cnt += 1
    report('Prop. 8.2: pair kernels of the limit systems are positive', cnt, f'smallest value {mp.nstr(mnV, 5)}')
    # number of labelled polygons modulo rotation
    for n in range(2, 8):
        classes = {min(tuple((p[(j)] + r) % n for j in range(n)) for r in range(n)) for p in itertools.permutations(range(n))}
        assert len(classes) == factorial(n - 1)
    report('labelled polygons modulo rotation: (n-1)! classes', 6)
    # n = 3: the statement is true exactly for H >= -1 (Remark in Section 9)
    H = mp.mpf('-1.5'); R = mp.sqrt(-1 - H); w = mp.expjpi(mp.mpf(2) / 3)
    x = [R, R * w, -R * w ** 2]
    assert max(abs(v) for v in E(x, H, 2)) < mp.mpf(10) ** (-35)
    report('n = 3, H = -3/2: a non-polygonal solution', 1)

def large():
    """Theorem 7.1 for large n (p = m = n-1).  h_k is computed by the downward recurrence
       (m-k+1) h_{k-1} = 2k cosh(y) h_k + (m+k+1) h_{k+1},  h_m = 1, h_{m+1} = 0, in which all terms are positive."""
    import mpmath as mp
    mp.mp.dps = 60
    def logs(y, m):
        X = 2 * mp.cosh(y); h = [mp.mpf(0)] * (m + 2); h[m] = mp.mpf(1)
        for k in range(m, 0, -1): h[k - 1] = (k * X * h[k] + (m + k + 1) * h[k + 1]) / (m - k + 1)
        return h
    for m in (1, 2, 7, 30):                                     # the recurrence against the definition
        for y in (mp.mpf(0), mp.mpf('0.37'), mp.mpf(2)):
            h = logs(y, m)
            for k in range(m + 1):
                d = mp.fsum(comb(m, b) * comb(m, b + k) * mp.e ** ((m - k - 2 * b) * y) for b in range(m - k + 1))
                assert abs(h[k] / d - 1) < mp.mpf(10) ** (-50)
    ns = [int(a) for a in sys.argv[2:]] or [607, 1500, 4000]
    for n in ns:
        m = n - 1; cnt = 0; worst = (mp.inf, None); t0 = time.time()
        N = mp.mpf(n)
        y2s = [mp.mpf(0), 1 / N, 1 / mp.sqrt(N), mp.log(N) / 2]; Ds = [mp.mpf(10) ** (-6) / N, 1 / N, 3 / mp.sqrt(N), mp.mpf(2)]
        ls = sorted({1, 2, 3, 7, int(n ** .5), n // 5, n // 3, n // 2 - 1, n // 2})
        ths = [2 * mp.pi * l / n for l in ls] + [mp.pi, 2 * mp.pi * (mp.mpf(1) / 2 + ls[4]) / n]
        cosines = []
        for th in ths:
            c = [mp.mpf(1), mp.cos(th)]; X = 2 * c[1]
            for k in range(2, m + 1): c.append(X * c[-1] - c[-2])
            cosines.append(c)
        for y2 in y2s:
            h2 = logs(y2, m)
            for D in Ds:
                h1 = logs(y2 + D, m)
                w = []                                          # c_k (cosh L_k - 1) = c_k (a - b)^2 / (2ab)
                for k in range(m + 1): w.append((1 - k / N) * (h1[k] - h2[k]) ** 2 / (2 * h1[k] * h2[k]))
                assert h1[0] / h2[0] < mp.e ** (m * D)
                for th, c in zip(ths, cosines):
                    S = w[0] + 2 * mp.fsum(a * b for a, b in zip(w[1:], c[1:]))
                    assert S > 0, (n, y2, D, th, S)
                    r = S / w[0]; cnt += 1
                    if r < worst[0]: worst = (r, f'y2={mp.nstr(y2, 3)}, D={mp.nstr(D, 3)}, theta={mp.nstr(th, 4)}')
        report(f'Theorem 7.1, n = {n}', cnt, f'smallest S/(cosh L_0 - 1) = {mp.nstr(worst[0], 4)} at {worst[1]}; {time.time() - t0:.0f} s')

def negative():
    """Proposition 9.x (negative shifts): counterexamples for H < -1; the pair kernel at H = -1,
       V = cosh(m tau) + 2 sum c_k cosh(log h_k(c')/h_k(c)) cos k theta, tau = log(c'/c), h_k(c) = [w^k](2c+w+1/w)^m, all c' > c > 0."""
    import mpmath as mp
    mp.mp.dps = 50
    def E(x, H, m):
        g = lambda k, b: mp.mpf(factorial(m)) / (factorial(b) * factorial(b + k) * factorial(m - 2 * b - k))
        return [mp.fsum(z ** k * mp.fsum(g(k, b) * abs(z) ** (2 * b) * (H + 1 + abs(z) ** 2) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1)) for z in x) for k in range(1, m + 1)]
    cnt = 0
    for n in range(3, 13):
        for H in (mp.mpf('-1.01'), mp.mpf(-2), mp.mpf(-10)):
            R = mp.sqrt(-1 - H); w = mp.expjpi(mp.mpf(2) / n)
            if n % 2: x = [-R] + [R * w ** j for j in range(1, n)]
            else:
                x = []
                for j in range(n // 2): z = R * mp.expjpi(mp.mpf(j * j + 1) / 7); x += [z, -z]
            assert max(abs(e) for e in E(x, H, n - 1)) < mp.mpf(10) ** (-35) * (1 + R) ** (2 * n)
            ang = sorted(float(mp.arg(z)) % (2 * 3.141592653589793) for z in x); gaps = [ang[(i + 1) % n] - ang[i] + (2 * 3.141592653589793 if i == n - 1 else 0) for i in range(n)]
            assert max(gaps) - min(gaps) > 1e-3; cnt += 1                                # not a regular n-gon
    report('Prop. (i): non-regular solutions for H < -1', cnt)
    def hs(c, m):
        X = 2 * c; h = [mp.mpf(0)] * (m + 2); h[m] = mp.mpf(1)
        for k in range(m, 0, -1): h[k - 1] = (k * X * h[k] + (m + k + 1) * h[k + 1]) / (m - k + 1)
        return h
    for n in ([int(a) for a in sys.argv[2:]] or [3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 16, 21, 32, 61, 150, 607]):
        m = n - 1; N = mp.mpf(n); worst = (mp.inf, None); cnt = 0; step = 1 if n <= 40 else n // 25
        ths = [2 * mp.pi * l / n for l in range(1, n // 2 + 1, step)] + [2 * mp.pi * (l + mp.mpf(1) / 2) / n for l in range(0, n // 2, step)] + [mp.pi]
        cosines = []
        for th in ths:
            c = [mp.mpf(1), mp.cos(th)]; X = 2 * c[1]
            for k in range(2, m + 1): c.append(X * c[-1] - c[-2])
            cosines.append(c)
        for c2 in (mp.mpf(10) ** (-6), .1 / N, 1 / N, 2 / N, 5 / N, 12 / N, 1 / mp.sqrt(N), mp.mpf('.2'), mp.mpf('.4'), mp.mpf('.6'), mp.mpf('.8'), mp.mpf(1)):
            if c2 > 1: continue                                  # c, c' >= 1 is covered by (eq:toshow)
            h2 = hs(c2, m)
            for tau in (mp.mpf(10) ** (-5) / N, .3 / N, 1 / N, 3 / N, 1 / mp.sqrt(N), mp.mpf('.5'), mp.mpf(2)):
                h1 = hs(c2 * mp.e ** tau, m); top = mp.cosh(m * tau) - 1
                w = [(1 - k / N) * (h1[k] - h2[k]) ** 2 / (2 * h1[k] * h2[k]) for k in range(m + 1)]
                for th, c in zip(ths, cosines):
                    V = top + (mp.sin(n * th / 2) / mp.sin(th / 2)) ** 2 / N + 2 * mp.fsum(a * b for a, b in zip(w[1:], c[1:]))
                    assert V > 0, (n, c2, tau, th); cnt += 1; worst = min(worst, (V / top, f'c={mp.nstr(c2, 3)}, tau={mp.nstr(tau, 3)}, theta={mp.nstr(th, 4)}'))
        assert worst[0] > mp.mpf(1) / 2
        report(f'pair kernel at H = -1 with c = min <= 1, n = {n}', cnt, f'smallest V/(cosh(m tau)-1) = {mp.nstr(worst[0], 4)} at {worst[1]}')

if __name__ == '__main__':
    parts = {'squares': squares, 'monotone': monotone, 'kernel': kernel, 'topology': topology, 'large': large, 'negative': negative}
    want = sys.argv[1:2] or ['all']
    if want == ['all']: want = list(parts)
    for w in want:
        t0 = time.time(); print(f'[{w}]', flush=True); parts[w](); print(f'[{w}] all checks passed, {time.time() - t0:.0f} s', flush=True)
