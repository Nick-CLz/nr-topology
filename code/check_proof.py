#!/usr/bin/env python3
"""Computer checks for paper/main.tex ("Another proof of the Nikolov-Rafailov conjecture and the topology of its solution set").

The proofs of Theorems 1.1, 1.2, 1.3, 1.6 do not use a computer, and neither do the proofs of Theorems 1.4 and 1.5 for
n <= 8 (Remark 8.8) and n >= 30.  For them this script is a safeguard: it recomputes the displayed identities and
inequalities, exactly (rational arithmetic or computer algebra) where that is possible and with many digits otherwise.
Only three parts belong to proofs: `shifts` to that of Theorem 9.1 for 6 <= n <= 29 (Section 9.2; shifts -1 <= H < 0),
`refined` to that of Proposition 8.5(i) for n = 9 and n = 10, and `degrees` to that of Proposition 8.5(ii).

    python3 check_proof.py squares     Sections 4 and 5: Q_j, T, G, R, Clausen, inversion, Whipple, kappa_i     (EXACT)
    python3 check_proof.py elementary  Section 5.4: the elementary proof of Proposition 4.1 and its lower bound   (EXACT / NUMERICAL)
    python3 check_proof.py newton [n ...]  Sections 4, 6, 7: signs of the coefficients a_j, rational e^y         (EXACT)
    python3 check_proof.py monotone    Sections 2 and 6: h_k, u, the ODE, signs of the nu-derivatives, Lemma f_0 (NUMERICAL)
    python3 check_proof.py kernel      Theorems 1.2, 7.1, 7.4: cosine sums, pair kernel, real p >= n-1, H > -1    (NUMERICAL)
    python3 check_proof.py second      Lemma 7.2 and the second proof of Theorem 7.1 (Remark 7.3)                (NUMERICAL)
    python3 check_proof.py topology    Section 8: the family Phi, nondegeneracy, orientation, limit systems      (NUMERICAL)
    python3 check_proof.py large [n ...]     Theorem 7.1 for large n (default 607 1500 4000)                     (NUMERICAL)
    python3 check_proof.py negative [n ...]  Section 9: shifts H < 0, explicit identity                          (NUMERICAL)
    python3 check_proof.py shifts [n ...]    Section 9.2: T(C) positive definite, 0 < C <= 2 (default n = 3..29)  (EXACT, part of the proof)
    python3 check_proof.py shiftexact  Sections 9.2-9.5: identities, expansions, rational constants              (EXACT / SYMBOLIC)
    python3 check_proof.py shiftode    Section 9.3: the even and odd solutions, Lemmas 9.4, 9.5, 9.6             (NUMERICAL)
    python3 check_proof.py shiftproducts  Section 9.5: Lemmas 9.10-9.13, Proposition 9.9                         (EXACT / NUMERICAL)
    python3 check_proof.py shiftkernel Sections 9.1, 9.4: Proposition 9.2(ii), Lemmas 9.7, 9.8, Theorem 9.1      (NUMERICAL)
    python3 check_proof.py shifttopology  Section 9.6: Theorem 1.5 and Lemma 9.15                                (NUMERICAL)
    python3 check_proof.py limits      Section 8.4: Theorem 1.6 and the remarks after it; n <= 5 in Section 9.2       (EXACT / NUMERICAL)
    python3 check_proof.py refined     Proposition 8.5(i), Lemmas 8.6 and 8.7: the refined pair test               (EXACT / SYMBOLIC / NUMERICAL)
    python3 check_proof.py degrees     Proposition 8.5(ii): the vectors in degree_examples.json                     (EXACT)
    python3 check_proof.py all

Every check prints the number of cases; a failed assertion stops the script with a nonzero exit code.
"""
import os, sys, time, random
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')          # small matrices only; keeps parallel runs of the parts from competing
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
def newton():
    """phi(k^2) = cosh L_k - 1 = (A_k - B_k)^2 / (2 A_k B_k) with A_k = h_k(y1), B_k = h_k(y2) rational if e^{y1}, e^{y2} are rational.
       For the nodes nu_i = (m-i)^2 the divided difference is explicit, and with integer weights
       sign a_j = sign sum_i (-1)^{i+j} C(j,i) (2m-2i) (2m)!/(2m-i)! (2m-i-j-1)! phi(nu_i)   (i = j = m: the last two factors and (2m-2i) give 2 (2m)!/m!)."""
    def hint(m, a, b):                                          # (ab)^{m-k} h_k(y), e^y = a/b, as integers
        out = []
        for k in range(m + 1): out.append(sum(comb(m, l) * comb(m, l + k) * a ** (2 * (m - k - l)) * b ** (2 * l) for l in range(m - k + 1)))
        return out
    pairs = [((1000001, 1000000), (1, 1)), ((21, 20), (1, 1)), ((3, 2), (1, 1)), ((2, 1), (1, 1)), ((5, 1), (1, 1)), ((1000, 1), (1, 1)),
             ((100, 99), (101, 100)), ((2, 1), (3, 2)), ((5, 2), (7, 3)), ((9, 1), (2, 1)), ((40, 1), (39, 1)), ((500, 1), (3, 1))]
    ns = [int(a) for a in sys.argv[2:]] or [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 16, 25, 40, 60, 100]
    total = 0
    for n in ns:
        m = n - 1; fac = [factorial(i) for i in range(2 * m + 1)]
        W = [[(-1) ** (i + j) * comb(j, i) * fac[2 * m] // fac[2 * m - i] * ((2 * m - 2 * i) * fac[2 * m - i - j - 1] if i < m else 1) for i in range(j + 1)] for j in range(m + 1)]
        if m <= 12:                                             # the weights against the definition of the divided difference
            for j in range(m + 1):
                for i in range(j + 1):
                    d = 1
                    for l in range(j + 1):
                        if l != i: d *= (m - i) ** 2 - (m - l) ** 2
                    assert F(W[j][i], fac[2 * m] * fac[j]) == F((-1) ** j, d), (m, j, i)
        for ((a, b), (c, d)) in pairs:
            A, B = hint(m, a, b), hint(m, c, d)
            # rescale: h_k(y1) = A_k/(ab)^{m-k}, h_k(y2) = B_k/(cd)^{m-k}; quotient R_k = A_k (cd)^{m-k} / (B_k (ab)^{m-k})
            A = [x * (c * d) ** (m - k) for k, x in enumerate(A)]; B = [x * (a * b) ** (m - k) for k, x in enumerate(B)]
            assert all(x > z for x, z in zip(A[:-1], B[:-1])) and A[m] == B[m]              # L_k > 0 for k < m, L_m = 0
            assert A[0] * (b * c) ** m < B[0] * (a * d) ** m                                # L_0 < m (y1 - y2)
            P = 1
            for x, z in zip(A, B): P *= x * z
            N = [(x - z) ** 2 * (P // (x * z)) for x, z in zip(A, B)]                       # phi(k^2) times 2P
            assert N[m] == 0
            for j in range(1, m + 1):
                v = sum(W[j][i] * N[m - i] for i in range(j + 1))
                assert v > 0, (n, a, b, c, d, j); total += 1
    report(f'a_j > 0 for 1 <= j <= m, L_k > 0, L_0 < m(y_1-y_2), n in {ns}', total, f'{len(pairs)} rational pairs')
    # controls: 1 - 1/cosh L instead of cosh L - 1, and cosh L - 1 with one value lowered by one part in 10^6: wrong signs must appear
    for name, val in (('1 - 1/cosh L', lambda x, z, k: F((x - z) ** 2, x * x + z * z)), ('one value changed by 1e-6', lambda x, z, k: F((x - z) ** 2, 2 * x * z) * (1 - F(k == 4, 10 ** 6)))):
        bad = 0; m = 12
        for ((a, b), (c, d)) in pairs:
            A = [x * (c * d) ** (m - k) for k, x in enumerate(hint(m, a, b))]; B = [x * (a * b) ** (m - k) for k, x in enumerate(hint(m, c, d))]
            v = [val(x, z, k) for k, (x, z) in enumerate(zip(A, B))]
            for j in range(1, m + 1):
                s0 = F(0)
                for i in range(j + 1):
                    d0 = 1
                    for l in range(j + 1):
                        if l != i: d0 *= (m - i) ** 2 - (m - l) ** 2
                    s0 += v[m - i] / d0
                bad += (-1) ** j * s0 < 0
        assert bad > 0; report(f'control ({name}): wrong signs are detected', 1, f'{bad} of {12 * len(pairs)} coefficients negative')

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
    # Lemma f_0: for r > s admissible, f_0(r) > f_0(s) and r^{-2p} f_0(r) < s^{-2p} f_0(s); real p >= 1, H > -1
    mp.mp.dps = 18; cnt = 0
    f0 = lambda r, H, p: mp.quad(lambda x: max(mp.mpf(0), H + (1 - r) ** 2 + 4 * r * mp.sin(x / 2) ** 2) ** p, [0, mp.pi / 2, mp.pi]) / mp.pi
    for p in (mp.mpf(1), mp.mpf('1.5'), mp.mpf('2.7'), mp.mpf(4), mp.mpf('6.3')):
        for H in (mp.mpf(x) for x in ('-0.99', '-0.5', '-0.1', '0', '0.7', '5')):
            hh = mp.sqrt(-H) if H < 0 else mp.mpf(0)
            A = sorted({mp.mpf(x) for x in ('.01', '.1', '.3', '.5', '.8', '1', '1.2', '1.6', '2', '3', '7') if H + (1 - mp.mpf(x)) ** 2 >= 0} | ({1 - hh, 1 + hh} if H < 0 else set()))
            val = [f0(r, H, p) for r in A]
            for i in range(len(A) - 1):
                assert val[i + 1] > val[i] and val[i + 1] / A[i + 1] ** (2 * p) < val[i] / A[i] ** (2 * p), (p, H, A[i]); cnt += 1
    report('Lemma f_0 (neighbouring admissible radii)', cnt)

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
    report('Theorem 7.1 (eq:core), real p >= n-1', cnt, f'smallest (left - F_n)/(cosh L_0 - 1) = {mp.nstr(worst, 5)}')
    # Theorem 7.3: V(r,s,theta) > 0 for admissible r != s, real p >= n-1, H > -1
    cnt = 0; worst = mp.inf
    for n in (2, 3, 5, 8, 13):
        m = n - 1
        for dp in ('0', '0.3', '2'):
            p = mp.mpf(m) + mp.mpf(dp)
            for H in (mp.mpf(x) for x in ('-0.95', '-0.4', '0', '0.6', '20')):
                hh = mp.sqrt(-H) if H < 0 else mp.mpf(0)
                A = [r for r in (mp.mpf('.02'), mp.mpf('.2'), mp.mpf('.6'), mp.mpf(1), mp.mpf('1.4'), mp.mpf('2.2'), mp.mpf(6)) if H + (1 - r) ** 2 >= 0] + ([1 - hh, 1 + hh] if H < 0 else [])
                hv = {}
                for r in A:
                    y = mp.acosh(max(mp.mpf(1), 1 + (H + (1 - r) ** 2) / (2 * r))); y = mp.mpf(0) if y < mp.mpf(10) ** (-15) else y
                    hv[r] = [h(k, y, p) for k in range(m + 1)]
                for i, r in enumerate(A):
                    for s in A[:i]:
                        L = [mp.log(x / z) for x, z in zip(hv[r], hv[s])]; lg = p * abs(mp.log(r / s)); top = mp.cosh(lg)
                        assert abs(L[0]) < lg                                                                    # Lemma f_0
                        for l in range(0, 2 * n + 1):
                            V = top + 2 * mp.fsum((1 - mp.mpf(k) / n) * mp.cosh(L[k]) * mp.cos(k * mp.pi * l / n) for k in range(1, m + 1))
                            assert V > 0, (n, p, H, r, s, l, V); worst = min(worst, V / (top - 1)); cnt += 1
    report('Theorem 7.4: V > 0 for admissible radii, H > -1', cnt, f'smallest V/(cosh(p log r/s) - 1) = {mp.nstr(worst, 5)}')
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

def second():
    """L(nu) = (p^2 - nu) G(nu), G(nu) = int_0^oo rho(s) ds/(s+nu), rho(s) = 4^p sqrt(s)/(pi (s+p^2)) int_{y2}^{y1} dy/|psi(y; i sqrt s)|^2;
       the Fourier coefficients of 1/(s+k^2); nonnegativity of S_{2i}."""
    import mpmath as mp
    mp.mp.dps = 20
    def psi(y, p, kap): return mp.e ** ((p - kap) * y) * mp.hyp2f1(-p, kap - p, kap + 1, mp.e ** (-2 * y)) / mp.sinh(y) ** p
    nodes = mp.calculus.quadrature.GaussLegendre(mp.mp).calc_nodes(3, 70)
    cnt = 0; worst = mp.mpf(0)
    for (p, y1, y2) in ((mp.mpf(1), mp.mpf('1.2'), mp.mpf('0.4')), (mp.mpf('2.5'), mp.mpf('0.9'), mp.mpf('0.5')), (mp.mpf(4), mp.mpf(2), mp.mpf('0.7'))):
        def inner(sig):                                         # int dy / |psi(y; i sigma)|^2
            c, d = (y1 + y2) / 2, (y1 - y2) / 2
            return d * mp.fsum(w / abs(psi(c + d * x, p, mp.mpc(0, sig))) ** 2 for x, w in nodes)
        grid = {}
        def dens(sig):                                          # rho(s) ds with s = sigma^2
            if sig not in grid: grid[sig] = 4 ** p * sig / (mp.pi * (sig * sig + p * p)) * inner(sig) * 2 * sig
            return grid[sig]
        for nu in (mp.mpf(0), mp.mpf(1), p * p / 2, p * p, 3 * p * p):
            G = mp.quad(lambda t: dens(t / (1 - t)) / ((t / (1 - t)) ** 2 + nu) / (1 - t) ** 2, [0, mp.mpf('.5'), mp.mpf('.9'), 1], maxdegree=5)
            kap = mp.sqrt(nu); q1, q2 = mp.e ** (-2 * y1), mp.e ** (-2 * y2)
            L = (p - kap) * (y1 - y2) + mp.log(mp.hyp2f1(-p, kap - p, kap + 1, q1) / mp.hyp2f1(-p, kap - p, kap + 1, q2))
            err = abs(L - (p * p - nu) * G); worst = max(worst, err); assert err < mp.mpf(10) ** (-7), (p, nu, L, (p * p - nu) * G); cnt += 1
    report('L(nu) = (p^2 - nu) G(nu)', cnt, f'largest error {mp.nstr(worst, 3)}')
    cnt = 0
    for s in (mp.mpf('0.1'), mp.mpf(2), mp.mpf(30)):
        for k in range(0, 5):
            rs = mp.sqrt(s)
            c = mp.quad(lambda t: mp.pi * mp.cosh(rs * (mp.pi - t)) / (rs * mp.sinh(mp.pi * rs)) * mp.cos(k * t), mp.linspace(0, 2 * mp.pi, 9)) / (2 * mp.pi)
            assert abs(c - 1 / (s + k * k)) < mp.mpf(10) ** (-12); cnt += 1
    report('Fourier coefficients of 1/(s+k^2)', cnt)
    cnt = 0
    for n in range(2, 14):
        m = n - 1
        for dp in ('0', '0.7'):
            p = mp.mpf(m) + mp.mpf(dp)
            for i in (2, 4, 6, 10):
                for l in range(0, 6 * n + 1):
                    S = p ** (2 * i) + 2 * mp.fsum((1 - mp.mpf(k) / n) * (p * p - k * k) ** i * mp.cos(k * mp.pi * l / (3 * n)) for k in range(1, m + 1))
                    assert S > -mp.mpf(10) ** (-14) * p ** (2 * i), (n, p, i, l); cnt += 1
    report('S_i >= 0 for i = 2, 4, 6, 10', cnt)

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
    """Section 9: the explicit identity behind the pair test; counterexamples for H < -1; the pair kernel at H = -1,
       V = cosh(m tau) + 2 sum c_k cosh(log h_k(c')/h_k(c)) cos k theta, tau = log(c'/c), h_k(c) = [w^k](2c+w+1/w)^m, all c' > c > 0."""
    import mpmath as mp
    mp.mp.dps = 50
    def E(x, H, m):
        g = lambda k, b: mp.mpf(factorial(m)) / (factorial(b) * factorial(b + k) * factorial(m - 2 * b - k))
        return [mp.fsum(z ** k * mp.fsum(g(k, b) * abs(z) ** (2 * b) * (H + 1 + abs(z) ** 2) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1)) for z in x) for k in range(1, m + 1)]
    rnd = random.Random(5); worst = mp.mpf(0); cnt = 0             # the identity in the remark on constants
    for t in range(60):
        n = rnd.randint(2, 7); m = n - 1; H = mp.mpf(rnd.choice([0, 0, 1, 3])) * mp.mpf(rnd.random()); r = [mp.mpf(rnd.choice([0, 1, 1, 1])) * mp.mpf(rnd.uniform(.1, 3)) for _ in range(n)]
        if max(r) == 0: continue
        f = lambda k, r: mp.fsum(mp.mpf(factorial(m)) / (factorial(b) * factorial(b + k) * factorial(m - 2 * b - k)) * r ** (2 * b + k) * (H + 1 + r * r) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))
        th = [mp.mpf(rnd.uniform(0, 6.283)) for _ in range(n)]; J = [j for j in range(n) if r[j] > 0]; c = lambda k: 1 - mp.mpf(k) / n; e = E([a * mp.expj(b) for a, b in zip(r, th)], H, m)
        V = lambda a, b, x: mp.cosh(m * mp.log(a / b)) + 2 * mp.fsum(c(k) * mp.cosh(mp.log(f(k, a) / a ** m / (f(k, b) / b ** m))) * mp.cos(k * x) for k in range(1, m + 1))
        lhs = (n - len(J)) * mp.fsum(r[i] ** (2 * m) for i in J) + mp.fsum(2 * r[i] ** m * r[j] ** m * V(r[i], r[j], th[i] - th[j]) for i in J for j in J if i < j)
        rhs = 2 * mp.re(mp.fsum(c(k) * e[k - 1] * mp.fsum(r[i] ** (2 * m) * mp.expj(-k * th[i]) / f(k, r[i]) for i in J) for k in range(1, m + 1)))
        worst = max(worst, abs(lhs - rhs) / (1 + abs(lhs))); assert lhs > -mp.mpf(10) ** (-30) and worst < mp.mpf(10) ** (-30); cnt += 1
    report('explicit identity in the remark on constants, H >= 0', cnt, f'largest relative error {mp.nstr(worst, 3)}')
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
    report('Proposition 9.2(i): non-regular solutions for H < -1', cnt)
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

def shifts():
    """Section 9.2 (Theorem 9.1 for n <= 29).  T(C): symmetric Toeplitz matrix of order m = n-1, diagonal 1/m, entries P_k(C) = beta_k(C)/(m^2-k^2) for |i-j| = k >= 1,
       beta_k = C g_k'(C)/g_k(C) = m C g_k^{(m-1)}(C)/g_k^{(m)}(C), g_k^{(m)}(C) = [w^k](C+w+1/w)^m.  Claim: positive definite for 0 < C <= 2.
       (0,2] is covered by intervals [a,b] with dyadic end points.  P_k is nondecreasing in C.  With integers lo_k <= S P_k(a), hi_k >= S P_k(b), S = 2^60,
       mid = lo + hi, rad = hi - lo we have 2S T(C) = Mid + E with |E_ij| <= rad_|i-j| for all C in [a,b], hence |E|_2 <= rho = max row sum of rad;
       Mid - rho I is shown to be positive definite by fraction-free elimination (integers only)."""
    S = 2 ** 60
    coef = lambda m: [[factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k)) for l in range((m - k) // 2 + 1)] for k in range(m + 1)]
    def bounds(m, c, c1, A, D, S):                              # floor and ceiling of S P_k(A/D), 1 <= k < m
        pa = [1]; pd = [1]
        for _ in range(m): pa.append(pa[-1] * A); pd.append(pd[-1] * D)
        lo = [None]; hi = [None]
        for k in range(1, m):
            N0 = sum(q * pa[m - 2 * l - k] * pd[2 * l] for l, q in enumerate(c[k])); N1 = sum(q * pa[m - 1 - 2 * l - k] * pd[2 * l] for l, q in enumerate(c1[k]))
            num, den = S * m * A * N1, (m * m - k * k) * N0
            lo.append(num // den); hi.append(-((-num) // den))
        return lo, hi
    def posdef(M):                                              # all leading principal minors positive (Bareiss elimination, upper triangle)
        prev = 1
        for k in range(len(M)):
            p, Mk = M[k][k], M[k]
            if p <= 0: return False
            for i in range(k + 1, len(M)):
                q, Mi = Mk[i], M[i]
                for j in range(i, len(M)): Mi[j] = (Mi[j] * p - q * Mk[j]) // prev
            prev = p
        return True
    assert posdef([[2, 1], [1, 2]]) and not posdef([[1, 2], [2, 1]]) and not posdef([[1, 1, 0], [1, 2, 3], [0, 3, 1]])
    out = []
    for n in ([int(a) for a in sys.argv[2:]] or range(3, 30)):
        m = n - 1; c, c1 = coef(m), coef(m - 1); D = 2 ** 24; a = 0; h = D // 8; steps = 0
        lo = [None] + [0 if (m - k) % 2 == 0 else S // (m * m - k * k) for k in range(1, m)]                       # limits for C -> 0: beta_k -> 0 or 1
        while a < 2 * D:
            b = min(2 * D, a + h); lb, hb = bounds(m, c, c1, b, D, S)
            mid = [2 * (S // m)] + [lo[k] + hb[k] for k in range(1, m)]; rad = [2] + [hb[k] - lo[k] for k in range(1, m)]
            assert min(rad) >= 0
            rho = max(sum(rad[abs(i - j)] for j in range(m)) for i in range(m))
            if posdef([[mid[abs(i - j)] - (rho if i == j else 0) for j in range(m)] for i in range(m)]): steps += 1; a, lo = b, lb; h = max(1, 5 * h // 4)
            else:
                h //= 2
                if h == 0: raise AssertionError(f'n = {n}: no certificate near C = {a / D}')
        lt, ht = bounds(m, c, c1, 2, 1, S); assert all(x <= S / F(2 * m - 1) <= y for x, y in zip(lt[1:], ht[1:]))          # beta_k(2) = (m^2-k^2)/(2m-1)
        out.append(steps)
    report('T(C) positive definite for 0 < C <= 2', len(out), f'numbers of intervals {out}')
    # n = 30: T(0.745) has a negative direction v (integers, found by inverse iteration, checked exactly)
    m = 29; S2 = 10 ** 60; lo, hi = bounds(m, coef(m), coef(m - 1), 149, 200, S2); P = [1 / m] + [x / S2 for x in lo[1:]]
    v = [(-1.0) ** i * (1 + i % 3) for i in range(m)]
    for _ in range(12):
        M = [[P[abs(i - j)] + (0.0007 if i == j else 0) for j in range(m)] + [v[i]] for i in range(m)]
        for k in range(m):
            q = max(range(k, m), key=lambda i: abs(M[i][k])); M[k], M[q] = M[q], M[k]
            for i in range(m):
                if i != k: f = M[i][k] / M[k][k]; M[i] = [x - f * z for x, z in zip(M[i], M[k])]
        v = [M[i][m] / M[i][i] for i in range(m)]; t = max(map(abs, v)); v = [x / t for x in v]
    w = [round(x * 10 ** 9) for x in v]
    upper = F(S2, m) * sum(x * x for x in w) + sum(w[i] * w[j] * (hi if w[i] * w[j] > 0 else lo)[abs(i - j)] for i in range(m) for j in range(m) if i != j)
    assert upper < 0
    report('n = 30: T(0.745) is not positive semidefinite', 1, f'v^T T v / |v|^2 <= {float(upper / S2 / sum(x * x for x in w)):.3e}')
    # the expansion of V behind the criterion, and monotonicity of beta_k, numerically
    import mpmath as mp
    mp.mp.dps = 40; rnd = random.Random(3); worst = mp.mpf(0)
    for t in range(150):
        n = rnd.randint(3, 12); m = n - 1; c1 = mp.mpf(rnd.choice([.05, .4, .9, 1.5, 2, 3])) * mp.mpf(rnd.random()) + mp.mpf('.01'); tau = mp.mpf(rnd.choice([.05, .3, 1, 2])) * mp.mpf(rnd.random()) + mp.mpf('.001')
        g = lambda X: [mp.fsum(q * X ** (m - 2 * l - k) for l, q in enumerate(cf)) for k, cf in enumerate(coef(m))]
        L = [mp.log(x / z) for x, z in zip(g(c1 * mp.e ** tau), g(c1))]; th = mp.mpf(rnd.uniform(0, 3.2)); ck = lambda k: 1 - mp.mpf(k) / n
        V = mp.cosh(m * tau) + 2 * mp.fsum(ck(k) * mp.cosh(L[k]) * mp.cos(k * th) for k in range(1, m + 1)); Fn = 1 + 2 * mp.fsum(ck(k) * mp.cos(k * th) for k in range(1, m + 1))
        P = [tau / m] + [L[k] / (m * m - k * k) for k in range(1, m)]
        terms = [((m * m * P[0]) ** (2 * i) + 2 * mp.fsum(ck(k) * ((m * m - k * k) * P[k]) ** (2 * i) * mp.cos(k * th) for k in range(1, m))) / mp.factorial(2 * i) for i in range(1, 60)]
        assert min(terms) > -mp.mpf(10) ** (-30); worst = max(worst, abs(V - Fn - mp.fsum(terms)) / V); assert worst < mp.mpf(10) ** (-30)
    report('V = F_n + sum of Schur powers at H = -1, all terms >= 0', 150, f'largest relative error {mp.nstr(worst, 3)}')

def elementary():
    """Proposition 5.4 (second, elementary proof of Q_j >= 0): the two formulas, the chain g_0 >= ... >= g_N > 0, the identity in its proof, and the bound."""
    import sympy as sp
    import mpmath as mp
    N, k, lam = sp.symbols('N k lambda', positive=True)
    rho = (lam - 1) / (N * (N + lam))
    ratio = lambda kk: (N - kk) * (N + kk + lam) / ((N - kk + lam) * (N + kk + 1))       # A_{k+1}/A_k
    g_over_A = 1 - rho * k - (1 + rho * (k + 1)) * ratio(k)                               # g_k/A_k
    claim = (N + k + 1 + rho * k * (2 * k ** 2 + 2 * k - N)) / ((N - k + lam) * (N + k + 1))
    assert sp.simplify(g_over_A - claim) == 0
    g1_over_A = ratio(k) * g_over_A.subs(k, k + 1)                                        # g_{k+1}/A_k
    j = N - k
    r = j ** 3 + k * j ** 2 - (2 * k + 1) * j + k * (k + 1) * (2 * k + 1); q = N ** 2 - (3 * k + 1) * N + k * (2 * k + 1) * (k + 2)
    claim2 = 2 * (k + 1) * rho * (r + (lam - 1) * q) / ((N - k + lam) * (N + k + 1) * (N - k - 1 + lam) * (N + k + 2))
    assert sp.simplify(sp.together(g_over_A - g1_over_A - claim2)) == 0
    report('formulas for g_k and g_k - g_{k+1} (symbolic in N, k, lambda)', 2)
    # the coefficient ratio, the chain, r >= 0 and q >= 0, exactly
    cnt = 0; cq = 0
    for Nn in range(1, 13):
        for lm in (F(11, 10), F(3, 2), F(2), F(5, 2), F(3), F(7), F(40)):
            A = [rf(lm + 1, Nn - kk) * rf(lm, Nn + kk) / (factorial(Nn - kk) * factorial(Nn + kk)) for kk in range(Nn + 1)] + [F(0)]
            rh = (lm - 1) / (Nn * (Nn + lm)); g = [A[kk] - A[kk + 1] - rh * (kk * A[kk] + (kk + 1) * A[kk + 1]) for kk in range(Nn + 1)]
            assert all(A[kk + 1] * (Nn - kk + lm) * (Nn + kk + 1) == A[kk] * (Nn - kk) * (Nn + kk + lm) for kk in range(Nn))
            assert all(g[i] >= g[i + 1] for i in range(Nn)) and g[Nn] > 0 and g[Nn] == A[Nn] * (Nn + 1) / (Nn + lm); cnt += 1
    for Nn in range(1, 200):
        for kk in range(0, Nn):
            jj = Nn - kk
            assert jj ** 3 + kk * jj ** 2 - (2 * kk + 1) * jj + kk * (kk + 1) * (2 * kk + 1) >= 0 and Nn ** 2 - (3 * kk + 1) * Nn + kk * (2 * kk + 1) * (kk + 2) >= 0; cq += 1
    report('g_0 >= ... >= g_N > 0, g_N = A_N (N+1)/(N+lambda) (exact)', cnt); report('r >= 0 and q >= 0 for 0 <= k < N < 200 (exact)', cq)
    # identity rho cos(theta/2) T' + sin(theta/2) T = sum g_k sin((k+1/2) theta), and the bound, numerically
    mp.mp.dps = 30; worst = mp.inf; err = mp.mpf(0); pts = 0
    for Nn in (1, 2, 3, 5, 8, 13, 21):
        for lm in (mp.mpf('1.05'), mp.mpf('1.5'), mp.mpf(2), mp.mpf(3), mp.mpf('4.5'), mp.mpf(10)):
            A = [mp.rf(lm + 1, Nn - kk) * mp.rf(lm, Nn + kk) / (mp.factorial(Nn - kk) * mp.factorial(Nn + kk)) for kk in range(Nn + 1)] + [mp.mpf(0)]
            rh = (lm - 1) / (Nn * (Nn + lm)); g = [A[kk] - A[kk + 1] - rh * (kk * A[kk] + (kk + 1) * A[kk + 1]) for kk in range(Nn + 1)]
            T = lambda th: A[0] + 2 * mp.fsum(A[kk] * mp.cos(kk * th) for kk in range(1, Nn + 1))
            dT = lambda th: -2 * mp.fsum(kk * A[kk] * mp.sin(kk * th) for kk in range(1, Nn + 1))
            e = 2 * Nn * (Nn + lm) / (lm - 1)
            for i in range(1, 200):
                th = mp.pi * i / 200; pts += 1
                worst = min(worst, T(th) / T(0) - mp.cos(th / 2) ** e)
                err = max(err, abs(rh * mp.cos(th / 2) * dT(th) + mp.sin(th / 2) * T(th) - mp.fsum(g[kk] * mp.sin((kk + mp.mpf(1) / 2) * th) for kk in range(Nn + 1))) / T(0))
    assert worst >= 0 and err < mp.mpf(10) ** (-25)
    report('identity of the proof and T(theta) >= T(0) cos(theta/2)^(2N(N+lambda)/(lambda-1))', pts, f'smallest difference {mp.nstr(worst, 3)}, identity error {mp.nstr(err, 3)}')
    # consequence for Q_j, exactly at rational points cos(theta/2)^2 = c (even exponents only: j divides n(m-j))
    cnt = 0
    for n in range(2, 14):
        m = n - 1
        for jq in range(1, m + 1):
            if (n * (m - jq)) % jq: continue
            ex = n * (m - jq) // jq
            coeff = [(n - kk) * comb(m - kk, jq) * comb(m + kk, jq) for kk in range(m - jq + 1)]
            Q0 = coeff[0] + 2 * sum(coeff[1:])
            for c in (F(1, 10), F(1, 3), F(1, 2), F(3, 4), F(9, 10), F(99, 100)):       # c = cos^2(theta/2), cos(theta) = 2c - 1
                x = 2 * c - 1; ch = [F(1), x]
                for kk in range(2, m + 1): ch.append(2 * x * ch[-1] - ch[-2])
                Q = coeff[0] + 2 * sum(coeff[kk] * ch[kk] for kk in range(1, m - jq + 1))
                assert Q >= Q0 * c ** ex; cnt += 1
    report('Q_j(theta) >= Q_j(0) cos(theta/2)^(2n(m-j)/j) at rational points (exact)', cnt)

# ---------------------------------------------------------------- Section 9, n >= 30: the even solution and the chain of lemmas
def _series(mp, m, z, nu, odd=False, order=2):
    """The series of Lemma 9.4(i) with Taylor coefficients in nu:  g_e (odd=False) or g_o / C (odd=True), 0 <= z = C^2/4 < 1.
       Returns (g, b): g = [value, d/dnu, (1/2) d^2/dnu^2] of the series, b = the same for b_e = C d/dC log g_e (or for b_o)."""
    z = mp.mpf(z); nu = mp.mpf(nu); sh = 1 if odd else 0
    T = [mp.mpf(1)] + [mp.mpf(0)] * order; G0 = list(T); G1 = [mp.mpf(0)] * (order + 1)
    s = 0; tol = mp.mpf(10) ** (-mp.mp.dps - 6); smin = (m + mp.sqrt(abs(nu))) / 2 + 3
    while True:
        f = (m - sh - 2 * s) ** 2 - nu; q = z / ((2 * s + 1 + sh) * (2 * s + 2 + sh))
        T = [(T[i] * f - (T[i - 1] if i else 0)) * q for i in range(order + 1)]; s += 1
        for i in range(order + 1): G0[i] += T[i]; G1[i] += s * T[i]
        if s > smin and max(abs(x) for x in T) * (s + 1) < tol * abs(G0[0]) * (1 - z): break
        assert s < 400000
    i0 = 1 / G0[0]; inv = [i0, -G0[1] * i0 * i0 if order else 0, (G0[1] * G0[1] - G0[2] * G0[0]) * i0 ** 3 if order > 1 else 0][:order + 1]
    b = [2 * sum(G1[j] * inv[i - j] for j in range(i + 1)) for i in range(order + 1)]
    if odd: b[0] += 1
    return G0, b

def _sig(mp, m, z, nu):
    """b = b_e(C;nu), d_nu b, sigma = -(m^2-nu) d_nu log b, d_nu sigma   (z = C^2/4)."""
    g, b = _series(mp, m, z, nu); v = m * m - mp.mpf(nu); b0, b1, b2 = b[0], b[1], 2 * b[2]
    return b0, b1, -v * b1 / b0, b1 / b0 - v * (b2 * b0 - b1 * b1) / (b0 * b0)

def _gpoly(m):
    return [[factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k)) for l in range((m - k) // 2 + 1)] for k in range(m + 1)]

def shiftexact():
    """Section 9 (EXACT / SYMBOLIC): the identities and the rational constants in Lemmas 9.3, 9.4, 9.5, 9.6, 9.8, 9.12, 9.13 and in Section 9.2."""
    import sympy as sp
    cnt = 0
    # --- Lemma 9.4: recurrence of the coefficients gamma_{k,l}; g_k(2) and beta_k(2) (Lemma 9.3)
    for m in range(1, 41):
        gp = _gpoly(m)
        for k in range(m + 1):
            for l in range(1, (m - k) // 2 + 1):
                j = m - 2 * l - k
                assert 4 * (j + 1) * (j + 2) * gp[k][l - 1] == ((m - j) ** 2 - k * k) * gp[k][l]; cnt += 1
            g2 = sum(q * 2 ** (m - 2 * l - k) for l, q in enumerate(gp[k])); d2 = sum(q * (m - 2 * l - k) * 2 ** (m - 2 * l - k) for l, q in enumerate(gp[k]))
            assert g2 == comb(2 * m, m + k) and F(d2, g2) == F(m * m - k * k, 2 * m - 1); cnt += 1
    report('Lemma 9.4(ii) recurrence for gamma_{k,l}; g_k(2) = binom(2m,m+k), beta_k(2) = (m^2-k^2)/(2m-1)', cnt)
    # --- Section 9.2, n <= 4
    for n, val in ((3, F(2, 3)), (4, F(2, 9))):
        m = n - 1; assert 1 - 2 * sum(F(n - k, n) * F((m - k) ** 2, m * m) for k in range(1, m)) == val
    report('Section 9.2: the brackets 2/3 (n = 3) and 2/9 (n = 4)', 2)
    # --- the differential equation: Liouville form, Riccati equation, Wronskian (Lemma 9.4 and (42))
    C, nu, m, phi, g0, g1 = sp.symbols('C nu m phi g0 g1')
    g2 = ((2 * m - 1) * C * g1 - (m * m - nu) * g0) / (C * C - 4)                     # g'' from (41)
    s, c = sp.sin(phi), sp.cos(phi)
    Psi2 = s ** (-m) * (4 * s * s * g2 + (4 * m - 2) * c * g1 + m * (m + 1) * g0 * c * c / (s * s) + m * g0)   # second derivative of g(2 cos phi)/sin^m phi (chain rule)
    assert sp.simplify((Psi2 - (m * (m + 1) / (s * s) - nu) * g0 * s ** (-m)).subs(C, 2 * c)) == 0
    G = sp.Function('G'); ph = sp.symbols('ph')
    chain = sp.diff(G(2 * sp.cos(ph)) / sp.sin(ph) ** m, ph, 2)
    chain = chain.subs({q: sp.Symbol('G%d' % q.expr.derivative_count) for q in chain.atoms(sp.Subs)}).subs(G(2 * sp.cos(ph)), sp.Symbol('G0'))
    assert not chain.atoms(sp.Subs) and {sp.Symbol('G0'), sp.Symbol('G1'), sp.Symbol('G2')} <= chain.free_symbols
    mine = sp.sin(ph) ** (-m) * (4 * sp.sin(ph) ** 2 * sp.Symbol('G2') + (4 * m - 2) * sp.cos(ph) * sp.Symbol('G1') + m * (m + 1) * sp.Symbol('G0') * sp.cos(ph) ** 2 / sp.sin(ph) ** 2 + m * sp.Symbol('G0'))
    assert sp.simplify(chain - mine) == 0
    b = sp.symbols('b'); rho = 4 / C ** 2 - 1; v = m * m - nu
    bdot = C * sp.diff(C * g1 / g0, C) + C * (C * g2 / g0 - C * g1 ** 2 / g0 ** 2)                              # C d/dC (C g'/g), with g0' = g1, g1' = g2
    assert sp.simplify((rho * bdot - (v - rho * b * b - (2 * m - 1 - rho) * b)).subs(g1, b * g0 / C)) == 0
    W = sp.Function('W')(C)
    assert sp.simplify(((C * C - 4) * sp.diff((1 - C * C / 4) ** (m - sp.Rational(1, 2)), C) - (2 * m - 1) * C * (1 - C * C / 4) ** (m - sp.Rational(1, 2)))) == 0
    report('Lemma 9.4(iii),(iv) and (42): Liouville form, Riccati equation, Wronskian (symbolic)', 4)
    # --- Lemma 9.5 and 9.6: the auxiliary equations and the values at the barriers (symbolic); notation of the paper
    z, v, m = sp.symbols('z v m', positive=True); rho = (1 - z) / z
    dot = lambda f: sp.simplify(2 * z * sp.diff(f, z))
    assert sp.simplify(dot(rho) + 2 * (rho + 1)) == 0
    b, eta, epsv, E_, vp = sp.symbols('b eta epsv E_ f3', positive=True)
    rb = v - rho * b ** 2 - (2 * m - 1 - rho) * b                                     # rho * dot b            (42)
    reta = 1 - (2 * rho * b + 2 * m - 1 - rho) * eta                                  # rho * dot eta          (44)
    assert sp.simplify(sp.diff(rb, v) + sp.diff(rb, b) * eta - reta) == 0             # (44) is the v-derivative of (42)
    om = b * sp.sqrt(rho / v); rom = om * (rb / b - (rho + 1))                        # rho * dot varpi
    assert sp.simplify(rom - (sp.sqrt(rho * v) * (1 - om ** 2) - 2 * m * om)) == 0    # (45)
    assert sp.simplify(rom - sp.sqrt(rho / v) * (v - rho * b * b - 2 * m * b)) == 0
    c0 = (2 * m + 1) / sp.Integer(3); U = v / (rho + c0)
    assert sp.simplify((rho * dot(U) - rb.subs(b, U)) * (rho + c0) ** 2 / v - (rho * (v + 2 * m + 1 - 3 * c0) + c0 * (2 * m - 1 - c0))) == 0      # Step 4
    assert sp.simplify((rho * dot(U) - rb.subs(b, U)) * (rho + c0) ** 2 / v - (rho * v + c0 * (4 * m - 4) / 3)) == 0
    eps = b / (v * eta) - 1; reps = (1 + eps) * (rb / b - reta / eta)
    assert sp.simplify(reps - (1 + eps) * (rho * b - v * eps / b)) == 0               # (47)
    reps_s = (1 + E_) * (rho * b - v * E_ / b)
    assert sp.simplify(-reps_s.subs(E_, 1) - 2 * (v - rho * b * b) / b) == 0          # Step 5, at eps = 1
    Gam = sp.symbols('Gamma', positive=True)
    assert sp.simplify(-reps_s.subs(E_, Gam) - (1 + Gam) * (v * Gam - rho * b * b) / b) == 0        # Step 6
    rf2 = 2 * rho * (rho + 1) * b ** 2 - (2 * rho * b + m) * rb                       # rho * dot f_2, f_2 = v - rho b^2 - m b
    assert sp.simplify(rf2.subs(v, b * (rho * b + m)) - m * b * (2 * rho * b + m - 1 - rho)) == 0  # Step 7
    assert sp.simplify((rom - reps_s).subs(E_, om) - 2 * sp.sqrt(rho / v) * (v - rho * b * b - m * b)) == 0     # Step 8
    eta_s = b / (v * (1 + E_)); d_v = lambda e: sp.diff(e, v) + sp.diff(e, b) * eta_s + sp.diff(e, E_) * epsv
    N = (v / b) * (1 + 2 * E_) - rho * b
    assert sp.simplify(d_v(reps_s) + N * epsv - (om ** 2 - E_ ** 2) / b) == 0         # (48)
    rf3 = reps_s / v - (-N * epsv + (om ** 2 - E_ ** 2) / b)
    assert sp.simplify(rf3.subs(epsv, E_ / v - vp) + N * vp - 2 * E_ ** 2 / b) == 0   # (49)
    bo = sp.symbols('bo', positive=True); rbo = v - rho * bo ** 2 - (2 * m - 1 - rho) * bo
    assert sp.simplify(rbo - rb + (bo - b) * (rho * (2 * b + (bo - b)) + 2 * m - 1 - rho)) == 0 and sp.simplify((rbo - rb).subs(bo, b + 1) + (2 * rho * b + 2 * m - 1)) == 0   # Lemma 9.6
    report('Lemma 9.5 and 9.6: equations (44), (45), (47), (48), (49) and the values at the barriers (symbolic)', 14)
    # expansions (43) and the leading terms used in the proof
    def ser_g(odd, K=6):
        term, tot = sp.Integer(1), sp.Integer(1)
        for s_ in range(1, K):
            base = (m - 2 * (s_ - 1)) if not odd else (m - 1 - 2 * (s_ - 1))
            term = term * (base ** 2 - (m ** 2 - v)); tot += term * z ** s_ / sp.factorial(2 * s_ + (1 if odd else 0))
        return tot
    ser = lambda f, k=4: sp.series(f, z, 0, k).removeO()
    bs = ser(2 * z * sp.diff(sp.log(ser_g(False)), z), 5); bos = ser(1 + 2 * z * sp.diff(sp.log(ser_g(True)), z), 4)
    es = ser(bs / (v * sp.diff(bs, v)) - 1, 4); f3s = sp.expand(es / v - sp.diff(es, v)); f1s = ser(v * z / (1 - (1 - c0) * z) - bs, 4); ds = sp.expand(bos - bs)
    assert sp.simplify(bs.coeff(z, 1) - v) == 0 and sp.simplify(bs.coeff(z, 2) + v * (v + 2 * m - 2) / 3) == 0
    assert sp.simplify(bos.coeff(z, 0) - 1) == 0 and sp.simplify(bos.coeff(z, 1) - ((m - 1) ** 2 - (m * m - v)) / 3) == 0
    assert sp.simplify(sp.diff(bs, v).coeff(z, 1) - 1) == 0 and sp.simplify(es.coeff(z, 1) - v / 3) == 0
    assert sp.simplify(f3s.coeff(z, 1)) == 0 and sp.simplify(f3s.coeff(z, 2) - 2 * v / 45) == 0
    assert sp.simplify(f1s.coeff(z, 1)) == 0 and sp.simplify(f1s.coeff(z, 2) - v ** 2 / 3) == 0
    assert ds.coeff(z, 0) == 1 and sp.simplify(ds.coeff(z, 1) + (2 * v + 2 * m - 1) / 3) == 0
    report('expansions (43) and the leading terms of eta, eps, f_1, f_3, b_o - b_e at z = 0 (symbolic)', 9)
    # --- Lemma 9.8: the two polynomial identities, the bound for Sigma_2, the brackets with the exact sums
    M_ = sp.symbols('M_', positive=True); n_ = M_ + 1; b0_ = M_ ** 2 / (2 * M_ - 1)
    assert sp.simplify(M_ * (M_ - b0_) - M_ ** 2 * (2 * M_ + 3) / (6 * n_) - M_ ** 2 * (2 * M_ ** 2 - 4 * M_ - 3) / (6 * n_ * (2 * M_ - 1))) == 0
    assert sp.simplify((M_ ** 2 - b0_ ** 2) / 2 - M_ ** 2 * (2 * M_ + 3) / (6 * n_) - M_ ** 3 * (M_ ** 2 - 7 * M_ + 1) / (6 * n_ * (2 * M_ - 1) ** 2)) == 0
    assert sp.simplify(M_ * (M_ - b0_) - M_ ** 2 * (M_ - 1) / (2 * M_ - 1)) == 0 and sp.simplify((M_ ** 2 - b0_ ** 2) / 2 - M_ ** 2 * (3 * M_ - 1) * (M_ - 1) / (2 * (2 * M_ - 1) ** 2)) == 0
    cnt = 0; first = None
    for m in range(2, 3001):
        n = m + 1; b0 = F(m * m, 2 * m - 1)
        S2 = sum(F(n - k, n) * (m - k) for k in range(1, m) if (m - k) % 2); S1 = sum(F(n - k, n) * F(m * m - k * k, 2 * m - 1) for k in range(1, m) if (m - k) % 2)
        assert S1 <= S2 <= F(m * m * (2 * m + 3), 12 * n)
        good = F(m * m - b0 * b0, 2) - 2 * S1 > 0 and m * (m - b0) - 2 * S2 > 0
        if m >= 7: assert good and m * m - 7 * m + 1 > 0 and 2 * m * m - 4 * m - 3 > 0
        if good and first is None: first = m
        if not good: first = None
        cnt += 1
    report('Lemma 9.8: identities; Sigma_1 <= Sigma_2 <= m^2(2m+3)/(12n); both brackets positive', cnt, f'm = 2..3000; with the exact sums the brackets are positive from m = {first} on')
    # --- Lemma 9.12 (symbolic): the identity (56) for J = 2 and generic functions A_1, A_2
    x, a, s0 = sp.symbols('x a sigma0'); A1, A2 = sp.Function('A1')(x), sp.Function('A2')(x); t = 1 - x * x
    A = A1 * A2; om_ = (1 - a * x) * A; sg = -t * sp.diff(A1, x) / (2 * x * A1) - t * sp.diff(A2, x) / (2 * x * A2); D = (1 - a * x) / t; U = 2 * a * x - 1 + 2 * x * x * D * sg; mu = s0 + (sg - s0) / x ** 2
    lhs = sp.diff(-sp.diff(om_, x) - 2 * s0 * x * om_, x); rhs = -(2 * x * A / t) * (a * sg + x * mu * U - 2 * x * D * (sg + t * sp.diff(sg, x) / (2 * x)))
    assert sp.simplify(sp.expand(sp.simplify(lhs - rhs))) == 0
    assert sp.simplify(sp.diff(om_, x) + A * (a + 2 * x * D * sg)) == 0 and sp.simplify(sp.diff(x * om_, x) + A * U) == 0
    report('Lemma 9.12: identity (56), omega\' and (x omega)\' (symbolic, J = 2)', 3)
    # --- Lemma 9.13: polynomial identities and rational constants
    x, a = sp.symbols('x a'); t = 1 - x * x; D = (1 - a * x) / t; dl = 1 - a
    P = 1 - 3 * x + x ** 2 + 4 * x ** 3; R = 1 + 4 * x ** 2 - 4 * x ** 4
    E_half = a * (1 + 2 * x * x) - x - 2 * x * D * (2 - sp.Rational(1, 2) * (1 + 2 * x * x))
    assert sp.expand(sp.simplify(t * E_half) - (a - 4 * x + 4 * a * x ** 2 + 3 * x ** 3 - 4 * a * x ** 4)) == 0
    assert sp.expand(sp.simplify(t * E_half) - ((1 - x) * P - dl * R)) == 0 and sp.expand(R - (2 - (2 * x * x - 1) ** 2)) == 0
    assert sp.expand(P - sp.Rational(64, 343) - sp.Rational(3, 49) * x - (x - sp.Rational(3, 7)) ** 2 * (4 * x + sp.Rational(31, 7))) == 0
    sgm, q_, s2 = sp.symbols('sigma q s2'); Uu = 2 * a * x - 1 + 2 * x * x * D * sgm
    assert sp.simplify(a * sgm + x * sgm * Uu - 2 * x * D * (2 * sgm - s2) - (sgm * (a * (1 + 2 * x * x) - x) - 2 * x * D * (2 * sgm - s2 - x * x * sgm ** 2))) == 0       # case U >= 0
    assert sp.simplify(a - sp.Rational(3, 2) * x * (1 - 2 * a * x - 2 * x * x * D) - 3 * x * D - (a - sp.Rational(9, 2) * x + 6 * a * x * x)) == 0                         # case U < 0
    w_, th_ = sp.symbols('w theta_m'); assert sp.simplify(2 - (3 - 2 * w_ * th_) / (1 + w_) - (2 * w_ + 2 * w_ * th_ - 1) / (1 + w_)) == 0
    Pf = lambda q: 1 - 3 * q + q * q + 4 * q ** 3; Rf = lambda q: 1 + 4 * q * q - 4 * q ** 4
    assert Pf(F(3, 5)) == F(53, 125) and Pf(F(5, 6)) == F(163, 108) and Rf(F(5, 6)) == F(599, 324) and 12 * F(3, 7) ** 2 + 2 * F(3, 7) - 3 == F(3, 49)
    assert F(2, 5) * F(64, 343) - F(1, 15) == F(41, 5145) > 0 and F(1, 6) * F(53, 125) - F(1, 15) == F(1, 250) and F(4, 3) * F(163, 108) - F(599, 324) == F(53, 324)
    assert F(14, 5) * F(29, 30) - 1 == F(128, 75) and 1 + F(22, 5) * F(3, 8) == F(53, 20) and F(128, 75) - F(53, 20) * F(3, 5) == F(7, 60) and F(81, 4) < 24 * F(29, 30) ** 2
    assert F(8 * 29 + 4, 3 * 29 * 29) == F(236, 2523) < F(1, 10)
    for m in range(29, 5000):
        assert F(4 * m + 2, 3 * m * m) > F(4, 3 * (m + 1)) and F(3 * m * m, (m + 1) * (8 * m + 4)) < F(3, 8) and F(8 * m + 4, 3 * m * m) <= F(236, 2523)
    report('Lemma 9.13: polynomial identities and all rational constants of the proof', 20)

def _lemma913(m, x, sig):
    """left-hand side of Lemma 9.13 for rational data (exact)."""
    a = F(m, m + 1); t = 1 - x * x; D = (1 - a * x) / t; s = sum(sig); U = 2 * a * x - 1 + 2 * x * x * D * s
    mus = sum(q * (1 + t - q) / (1 - x * x * q) for q in sig); qq = sum(q * (2 - q) for q in sig)
    return a * s + x * min(s * U, mus * U) - 2 * x * D * qq

def shiftproducts():
    """Section 9.5 (EXACT / NUMERICAL): Lemma 9.13 at rational points; the ranges (58), the formula (57) and G' < 0 for the true functions;
       positivity of the Fourier transform; M_J >= 0 by direct summation; Lemmas 9.10 and 9.11 on an example."""
    import mpmath as mp
    rnd = random.Random(11); cnt = 0; worst = None
    for m in (29, 30, 31, 37, 50, 100, 1000, 10 ** 5):
        th = F(8 * m + 4, 3 * m * m)
        xs = [F(i, 40) for i in range(1, 40)] + [1 - F(1, 10 ** j) for j in range(2, 9)] + [F(1, 10 ** j) for j in range(2, 7)]
        xs += [x for w in (F(1, 50), F(5, 11), F(1, 2), F(9, 10), F(99, 100), F(101, 100), F(2), F(10)) for x in [F(int((1 - min(w * th, F(99, 100))) ** .5 * 10 ** 9), 10 ** 9)]]     # t near multiples of theta_m
        for x in xs:
            if not 0 < x < 1: continue
            t = 1 - x * x; lo = max(F(1, 2), th / (th + t))
            for J in (2, 3, 4, 7):
                cands = [[lo] * J, [F(1)] * J, [lo] + [F(1)] * (J - 1), [lo] * (J - 1) + [F(1)]] + [[lo + (1 - lo) * F(rnd.randint(0, 1000), 1000) for _ in range(J)] for _ in range(4)]
                for sig in cands:
                    val = _lemma913(m, x, sig); assert val > 0, (m, x, sig); cnt += 1
                    r = val / sum(sig)
                    if worst is None or r < worst[0]: worst = (r, m, float(x), J)
    report('Lemma 9.13 at rational points, m >= 29 (exact)', cnt, f'smallest value/sigma = {float(worst[0]):.4f} at m = {worst[1]}, x = {worst[2]:.4f}, J = {worst[3]}')
    assert _lemma913(13, F(12, 25), [F(1, 2), F(1, 2)]) < 0                              # the inequality fails for m = 13
    small = 0
    for m in range(14, 29):
        th = F(8 * m + 4, 3 * m * m)
        for i in range(1, 400):
            x = F(i, 400); t = 1 - x * x; lo = max(F(1, 2), th / (th + t))
            for J in (2, 3, 5):
                for sig in ([lo] * J, [F(1)] * J, [lo] + [F(1)] * (J - 1), [lo + (1 - lo) * F(rnd.randint(0, 100), 100) for _ in range(J)]):
                    assert _lemma913(m, x, sig) > 0, (m, x, sig); small += 1
    report('Lemma 9.13: fails at m = 13 (x = 12/25, sigma_j = 1/2); no failure found for 14 <= m <= 28 (not used in the proof)', small + 1)
    # --- the true functions
    mp.mp.dps = 50; cnt = 0; margins = [mp.inf, mp.inf, mp.inf]; worst_rel = mp.mpf(0); configs = []
    for m in (29, 30, 37):
        for J, mix in ((2, 0), (2, 1), (3, 0), (3, 2)):
            zeta = [mp.mpf(rnd.choice([.02, .3, .8, 1.3, 1.7, 1.95, 1.999])) * mp.mpf(rnd.uniform(.5, 1)) for _ in range(J)]
            for i in range(mix): zeta[i] = mp.mpf(2) if i == 0 and mix == 2 else mp.mpf(2) + mp.mpf(rnd.uniform(.1, 3))
            if all(q >= 2 for q in zeta): zeta[-1] = mp.mpf('1.2')
            configs.append((m, zeta))
    def data(m, zeta, x):
        """A_j, sigma_j, d_j = t sigma_j'/(2x), and A_j', A_j'' at x."""
        out = []; t = 1 - x * x; nu = m * m * x * x
        for q in zeta:
            if q < 2:
                g, b = _series(mp, m, q * q / 4, nu); b0, b1, b2 = b[0], b[1], 2 * b[2]; v = m * m * t
                out.append((b0, -v * b1 / b0, v * (b1 / b0 - v * (b2 * b0 - b1 * b1) / (b0 * b0)), 2 * m * m * x * b1, 2 * m * m * b1 + 4 * m ** 4 * x * x * b2))
            else: out.append((t, mp.mpf(1), mp.mpf(0), -2 * x, mp.mpf(-2)))
        return out
    for m, zeta in configs:
        a = mp.mpf(m) / (m + 1); th = mp.mpf(8 * m + 4) / (3 * m * m); J = len(zeta)
        sig0 = [(_sig(mp, m, q * q / 4, 0)[2] if q < 2 else mp.mpf(1)) for q in zeta]; lam = 2 * mp.fsum(sig0); assert J <= lam <= 2 * J
        for x in [mp.mpf(i) / 24 for i in range(1, 24)] + [mp.mpf('.001'), mp.mpf('.99'), mp.mpf('.999'), mp.mpf('.99999')]:
            t = 1 - x * x; dat = data(m, zeta, x); A = mp.fprod(d[0] for d in dat); sg = [d[1] for d in dat]; dj = [d[2] for d in dat]
            lo = max(mp.mpf(1) / 2, th / (th + t)); muj = [s0 + (s - s0) / x ** 2 for s, s0 in zip(sg, sig0)]
            for s, d, mu_, q in zip(sg, dj, muj, zeta):                               # the ranges (58)
                assert lo <= s <= 1 and s <= mu_ * (1 + mp.mpf(10) ** (-40)) and mu_ <= s * (1 + t - s) / (1 - x * x * s) * (1 + mp.mpf(10) ** (-40)) and -mp.mpf(10) ** (-40) <= d <= s * (1 - s) + mp.mpf(10) ** (-40)
                if q < 2: assert lo < s < 1 and d > 0
            s_ = mp.fsum(sg); D = (1 - a * x) / t; U = 2 * a * x - 1 + 2 * x * x * D * s_; mu = mp.fsum(muj)
            br = a * s_ + x * mu * U - 2 * x * D * (s_ + mp.fsum(dj)); assert br > 0
            Ap = A * mp.fsum(d[3] / d[0] for d in dat); App = A * (mp.fsum(d[3] / d[0] for d in dat) ** 2 + mp.fsum(d[4] / d[0] - (d[3] / d[0]) ** 2 for d in dat))
            om, omp, ompp = (1 - a * x) * A, -a * A + (1 - a * x) * Ap, -2 * a * Ap + (1 - a * x) * App
            Gp = -ompp - lam * om - lam * x * omp; formula = -(2 * x * A / t) * br                     # (57) against the direct derivative
            worst_rel = max(worst_rel, abs(Gp - formula) / abs(formula)); assert worst_rel < mp.mpf(10) ** (-25) and Gp < 0
            margins[0] = min(margins[0], br / s_); cnt += 1
    report('(58), (57) and G\' < 0 for the functions b_e(zeta_j; m^2 x^2), m = 29, 30, 37', cnt, f'smallest bracket/sigma = {mp.nstr(margins[0], 4)}; (57) against direct differentiation: relative error {mp.nstr(worst_rel, 3)}')
    # --- Fourier transform of omega (Gauss-Legendre), lower bound of Lemma 9.11, and M_J >= 0 by direct summation
    mp.mp.dps = 40; nodes = mp.calculus.quadrature.GaussLegendre(mp.mp).calc_nodes(7, mp.mp.prec)            # 192 nodes on [-1,1]
    cnt = 0; cntM = 0; worstM = mp.inf
    for m, zeta in configs[::2]:
        a = mp.mpf(m) / (m + 1); sig0 = [(_sig(mp, m, q * q / 4, 0)[2] if q < 2 else mp.mpf(1)) for q in zeta]; lam = 2 * mp.fsum(sig0)
        def omega(x):
            A = mp.mpf(1)
            for q in zeta: A *= _series(mp, m, q * q / 4, m * m * x * x, order=0)[1][0] if q < 2 else 1 - x * x
            return (1 - a * x) * A
        pts = [((u + 1) / 2, w / 2) for u, w in nodes]; vals = [(x, w, omega(x)) for x, w in pts]
        hat = lambda xi: mp.fsum(w * o * mp.cos(xi * x) for x, w, o in vals)
        h0 = hat(0); prev = h0; assert h0 > 0
        for xi in (mp.mpf('.5'), 1, 2, 3, 4, 6, 8, 10, 12):
            cur = hat(xi) * mp.e ** (xi * xi / (2 * lam)); assert cur >= prev * (1 - mp.mpf(10) ** (-20)) and hat(xi) > 0; prev = cur; cnt += 1
    report('Lemma 9.11 for the true omega: e^{xi^2/(2 lambda)} omega^(xi) nondecreasing and positive, 0 <= xi <= 12', cnt)
    for m in (29, 30, 33):
        gp = _gpoly(m)
        def beta_t(k, q):                                                               # interpolated exponent
            if q < 2: return _series(mp, m, q * q / 4, k * k, order=0)[1][0]
            return q * mp.fsum(c * (m - 2 * l - k) * q ** (m - 2 * l - k - 1) for l, c in enumerate(gp[k])) / mp.fsum(c * q ** (m - 2 * l - k) for l, c in enumerate(gp[k]))
        for J in (2, 3, 4, 6):
            for trial in range(3):
                zeta = [mp.mpf(rnd.choice([.05, .5, 1, 1.5, 1.9, 1.99, 2, 2.3, 4])) * (1 if rnd.random() < .3 else mp.mpf(rnd.uniform(.6, 1))) for _ in range(J)]
                co = [(1 - mp.mpf(k) / (m + 1)) * mp.fprod(beta_t(k, q) for q in zeta) for k in range(m + 1)]
                top = co[0] + 2 * mp.fsum(co[1:])
                for i in range(0, 241):
                    th = mp.pi * i / 240; val = co[0] + 2 * mp.fsum(co[k] * mp.cos(k * th) for k in range(1, m + 1))
                    assert val > -mp.mpf(10) ** (-30) * top, (m, zeta, th); worstM = min(worstM, val / top); cntM += 1
    report('Proposition 9.9: M_J(theta; zeta) >= 0 by direct summation, n = 30, 31, 34, J = 2, 3, 4, 6', cntM, f'smallest M_J(theta)/M_J(0) = {mp.nstr(worstM, 3)}')
    # --- Lemma 9.10 on the example omega = (1-x)^2, omega^(xi) = 2 (xi - sin xi)/xi^3
    worst = mp.mpf(0)
    for m in (3, 10, 29):
        for th in (mp.mpf('.1'), mp.mpf(1), mp.mpf(2), mp.pi):
            left = mp.fsum((1 - mp.mpf(abs(k)) / m) ** 2 * mp.cos(k * th) for k in range(-m, m + 1))
            term = lambda l: 2 * (m * (th + 2 * mp.pi * l) - mp.sin(m * th)) / (m * (th + 2 * mp.pi * l)) ** 3
            right = 2 * m * (term(0) + mp.nsum(lambda l: term(l) + term(-l), [1, mp.inf]))
            worst = max(worst, abs(left - right) / abs(left)); assert worst < mp.mpf(10) ** (-20)
    report('Lemma 9.10 (Poisson summation) for omega = (1-x)^2', 12, f'largest relative error {mp.nstr(worst, 3)}')

def shiftode():
    """Section 9.3 (NUMERICAL): Lemma 9.4 (the two solutions, positivity, Wronskian), the Riccati equation, Lemma 9.5 (i)-(iv) with the auxiliary
       functions of its proof, and Lemma 9.6, on grids of (m, C, nu), also for negative nu."""
    import mpmath as mp
    mp.mp.dps = 60; rnd = random.Random(7); cnt = 0; worst = mp.mpf(0)
    for t in range(60):                                                               # series against the hypergeometric form
        m = rnd.randint(1, 40); z = mp.mpf(rnd.uniform(.001, .97)); nu = mp.mpf(rnd.uniform(-2, 1)) * m * (m + 1); ka = mp.sqrt(mp.mpc(nu))
        ge = _series(mp, m, z, nu, order=0)[0][0]; go = _series(mp, m, z, nu, odd=True, order=0)[0][0]
        he = mp.hyp2f1(-(m - ka) / 2, -(m + ka) / 2, mp.mpf(1) / 2, z); ho = mp.hyp2f1(-(m - 1 - ka) / 2, -(m - 1 + ka) / 2, mp.mpf(3) / 2, z)
        worst = max(worst, abs(ge - he) / abs(ge), abs(go - ho) / abs(go)); assert worst < mp.mpf(10) ** (-40)
        if nu < m * (m + 1): assert ge >= (1 - z) ** (mp.mpf(m) / 2) * (1 - mp.mpf(10) ** (-40)) and go > 0             # Lemma 9.4(iii)
        cnt += 1
    report('Lemma 9.4(i),(iii): series = hypergeometric form; g_e >= (1-C^2/4)^(m/2), g_o > 0 for nu < m(m+1)', cnt, f'largest relative difference {mp.nstr(worst, 3)}')
    cnt = 0; worst = mp.mpf(0)
    for m in range(1, 13):                                                            # Lemma 9.4(ii) and (iv)
        gp = _gpoly(m)
        for k in range(m + 1):
            for Cv in (mp.mpf('.3'), mp.mpf('1.1'), mp.mpf('1.9')):
                z = Cv * Cv / 4; val = mp.fsum(c * Cv ** (m - 2 * l - k) for l, c in enumerate(gp[k]))
                if (m - k) % 2 == 0: ref = gp[k][(m - k) // 2] * _series(mp, m, z, k * k, order=0)[0][0]
                else: ref = gp[k][(m - k - 1) // 2] * Cv * _series(mp, m, z, k * k, odd=True, order=0)[0][0]
                worst = max(worst, abs(val - ref) / val); cnt += 1
                ge, be = _series(mp, m, z, k * k, order=0); go, bo = _series(mp, m, z, k * k, odd=True, order=0)
                wr = ge[0] * go[0] * Cv * (bo[0] - be[0]) / Cv                           # g_e g_o' - g_o g_e' = g_e g_o (b_o - b_e)/C, with g_o = C * series
                worst = max(worst, abs(wr - (1 - z) ** (m - mp.mpf(1) / 2)))
    assert worst < mp.mpf(10) ** (-45)
    report('Lemma 9.4(ii),(iv): g_k = multiple of g_e or g_o; Wronskian (1-C^2/4)^(m-1/2)', cnt, f'largest error {mp.nstr(worst, 3)}')
    cnt = 0; worst = mp.mpf(0)
    for t in range(40):                                                               # Riccati equation (42) by numerical differentiation
        m = rnd.randint(1, 30); z = mp.mpf(rnd.uniform(.01, .9)); nu = mp.mpf(rnd.uniform(-1, 1)) * m * m; v = m * m - nu
        for odd in (False, True):
            f = lambda lz: _series(mp, m, mp.e ** lz, nu, odd=odd, order=0)[1][0]
            b = f(mp.log(z)); bd = 2 * mp.diff(f, mp.log(z), h=mp.mpf(10) ** (-12)); rho = (1 - z) / z          # C d/dC = 2 d/dlog z
            worst = max(worst, abs(rho * bd - (v - rho * b * b - (2 * m - 1 - rho) * b)) / (1 + abs(v))); cnt += 1
    assert worst < mp.mpf(10) ** (-15)
    report('Riccati equation (42) for b_e and b_o (numerical differentiation)', cnt, f'largest residual {mp.nstr(worst, 3)}')
    cnt = 0; ext = {'max sigma': mp.mpf(0), 'min sigma': mp.mpf(1), 'max eps/eps0': mp.mpf(0), 'max b(rho+c0)/v': mp.mpf(0), 'max eps/varpi': mp.mpf(0), 'max v d_nu sigma/(sigma(1-sigma))': mp.mpf(0), 'max b_o-b_e': mp.mpf(0)}
    for m in (1, 2, 3, 4, 6, 9, 13, 20, 29, 30, 45, 70):
        for z in (mp.mpf(10) ** (-8), mp.mpf(10) ** (-4), mp.mpf('.01'), mp.mpf('.1'), mp.mpf('.3'), mp.mpf('.5'), mp.mpf('.7'), mp.mpf('.9'), mp.mpf('.97'), mp.mpf('.99')):
            mp.mp.dps = 60 + int(m * (0.35 - 0.5 * float(mp.log10(1 - z))))
            for fr in ('-3', '-.5', '0', '.1', '.37', '.6', '.85', '.97', '.999', '.999999'):
                nu = mp.mpf(fr) * m * m; v = m * m - nu; rho = (1 - z) / z; c0 = mp.mpf(2 * m + 1) / 3
                b, b1, sg, dsg = _sig(mp, m, z, nu); eps = 1 / sg - 1; vpi = b * mp.sqrt(rho / v)
                assert 0 < b < v / (rho + c0) and rho * b * b < v                       # (i)
                assert b1 < 0 and mp.mpf(1) / 2 < sg < 1                                # (ii)
                assert eps < 3 * v / (8 * m + 4)                                        # (iii)
                assert 0 < dsg < sg * (1 - sg) / v                                      # (iv)
                assert eps < vpi < 1 and v - rho * b * b - m * b > 0                    # Steps 3, 7, 8
                ge0 = _series(mp, m, z, nu, order=0)[0][0]; so, bo = _series(mp, m, z, nu, odd=True, order=0); bo = bo[0]
                dd = (1 - z) ** (m - mp.mpf(1) / 2) / (ge0 * so[0])                     # b_o - b_e = C W/(g_e g_o); the difference itself may be below the working precision
                assert ge0 > 0 and so[0] > 0 and 0 < dd < 1 and abs(bo - b - dd) < mp.mpf(10) ** (-35) * (1 + abs(b))          # Lemma 9.6
                ext['max sigma'] = max(ext['max sigma'], sg); ext['min sigma'] = min(ext['min sigma'], sg); ext['max eps/eps0'] = max(ext['max eps/eps0'], eps * (8 * m + 4) / (3 * v))
                ext['max b(rho+c0)/v'] = max(ext['max b(rho+c0)/v'], b * (rho + c0) / v); ext['max eps/varpi'] = max(ext['max eps/varpi'], eps / vpi)
                ext['max v d_nu sigma/(sigma(1-sigma))'] = max(ext['max v d_nu sigma/(sigma(1-sigma))'], v * dsg / (sg * (1 - sg))); ext['max b_o-b_e'] = max(ext['max b_o-b_e'], dd); cnt += 1
    mp.mp.dps = 60
    report('Lemma 9.5 (i)-(iv), Steps 3, 7, 8 of its proof, and Lemma 9.6 on a grid, m <= 70, nu from -3 m^2 to m^2 (1 - 10^-6)', cnt, '; '.join(f'{k} = {mp.nstr(val, 6)}' for k, val in ext.items()))
    cnt = 0                                                                           # the function b_e at nu = m^2 x^2 used in Section 9.5: sigma increasing in nu
    for m in (5, 29, 40):
        for z in (mp.mpf('.05'), mp.mpf('.6'), mp.mpf('.95')):
            prev = None
            for i in range(0, 40):
                sg = _sig(mp, m, z, mp.mpf(i) / 40 * m * m)[2]; assert prev is None or sg > prev; prev = sg; cnt += 1
    report('sigma(C; nu) increasing in nu on [0, m^2)', cnt)

def shiftkernel():
    """Section 9.1, 9.4 (NUMERICAL): the reduction in Proposition 9.2, the decomposition of Lemma 9.7, S > 0 (Lemma 9.8), M >= 0 (Proposition 9.9, n >= 30)
       and V >= F_n + M + S > 0 for random C_1 > C_2 > 0."""
    import mpmath as mp
    mp.mp.dps = 50; rnd = random.Random(23); cnt = 0; worst = mp.mpf(0)
    for t in range(200):                                                              # Proposition 9.2(ii)
        n = rnd.randint(3, 9); m = n - 1; H = mp.mpf(rnd.choice([-1, -1, -.9, -.5, -.01, 0, 2])); r = mp.mpf(rnd.uniform(.05, 3)); s = mp.mpf(rnd.uniform(.05, 3)); th = mp.mpf(rnd.uniform(0, 3.2))
        gp = _gpoly(m); fk = lambda k, q: mp.fsum(c * q ** (2 * l + k) * (H + 1 + q * q) ** (m - 2 * l - k) for l, c in enumerate(gp[k])); gk = lambda k, Cv: mp.fsum(c * Cv ** (m - 2 * l - k) for l, c in enumerate(gp[k]))
        Cr, Cs = (H + 1 + r * r) / r, (H + 1 + s * s) / s; ell = abs(mp.log(r / s)); tau = abs(mp.log(Cr / Cs)); assert tau <= ell * (1 + mp.mpf(10) ** (-40))
        ck = lambda k: 1 - mp.mpf(k) / n
        V = mp.cosh(m * ell) + 2 * mp.fsum(ck(k) * mp.cosh(mp.log(fk(k, r) / r ** m / (fk(k, s) / s ** m))) * mp.cos(k * th) for k in range(1, m + 1))
        cal = mp.cosh(m * tau) + 2 * mp.fsum(ck(k) * mp.cosh(mp.log(gk(k, Cr) / gk(k, Cs))) * mp.cos(k * th) for k in range(1, m + 1))
        worst = max(worst, abs(V - (mp.cosh(m * ell) - mp.cosh(m * tau)) - cal) / V); assert worst < mp.mpf(10) ** (-40) and V > 0; cnt += 1
    report('Proposition 9.2(ii): tau <= ell and V(r,s,theta) = [cosh m ell - cosh m tau] + calV(C(r),C(s),theta), -1 <= H', cnt, f'largest relative error {mp.nstr(worst, 3)}')
    cnt = 0; smin = mp.inf; mmin = mp.inf; vmin = mp.inf; worst = mp.mpf(0)
    def ge(m, Cv, k):                                                                 # g_e(C; k^2), 0 < C <= 2
        return mp.hyp2f1(-mp.mpf(m - k) / 2, -mp.mpf(m + k) / 2, mp.mpf(1) / 2, Cv * Cv / 4)
    for n in (8, 9, 12, 20, 30, 31, 40):
        m = n - 1; gp = _gpoly(m); gk = lambda k, Cv: mp.fsum(c * Cv ** (m - 2 * l - k) for l, c in enumerate(gp[k])); ck = lambda k: 1 - mp.mpf(k) / n
        for trial in range(28):
            C2 = mp.mpf(rnd.choice([.01, .2, .7, 1.2, 1.7, 1.95, 2, 2.5])) * mp.mpf(rnd.uniform(.5, 1)); tau = mp.mpf(rnd.choice([.001, .05, .3, 1, 2.5])) * mp.mpf(rnd.uniform(.3, 1)); C1 = C2 * mp.e ** tau
            L = [mp.log(gk(k, C1) / gk(k, C2)) for k in range(m + 1)]
            Lam = []
            for k in range(m + 1):
                if C2 >= 2 or (m - k) % 2 == 0: Lam.append(L[k])
                else: Lam.append(mp.log(ge(m, min(C1, mp.mpf(2)), k) / ge(m, C2, k)) + (mp.log(gk(k, C1) / gk(k, 2)) if C1 > 2 else 0))
            assert all(-mp.mpf(10) ** (-40) <= Lam[k] <= L[k] * (1 + mp.mpf(10) ** (-40)) + mp.mpf(10) ** (-40) and L[k] <= (m - k) * tau * (1 + mp.mpf(10) ** (-40)) for k in range(m + 1))        # (51)
            tau1 = max(mp.mpf(0), min(mp.log(2), mp.log(C1)) - mp.log(C2)); assert all(L[k] - Lam[k] <= tau1 + mp.mpf(10) ** (-40) for k in range(m + 1))
            odd = [k for k in range(1, m) if (m - k) % 2]
            S = mp.cosh(m * tau) - mp.cosh(Lam[0]) - 2 * mp.fsum(ck(k) * (mp.cosh(L[k]) - mp.cosh(Lam[k])) for k in odd); assert S > 0; smin = min(smin, S / (mp.cosh(m * tau) - 1))
            for i in range(0, 61):
                th = mp.pi * i / 60
                V = mp.cosh(m * tau) + 2 * mp.fsum(ck(k) * mp.cosh(L[k]) * mp.cos(k * th) for k in range(1, m + 1)); Fn = 1 + 2 * mp.fsum(ck(k) * mp.cos(k * th) for k in range(1, m + 1))
                Mv = mp.cosh(Lam[0]) - 1 + 2 * mp.fsum(ck(k) * (mp.cosh(Lam[k]) - 1) * mp.cos(k * th) for k in range(1, m + 1))
                rest = 2 * mp.fsum(ck(k) * (mp.cosh(L[k]) - mp.cosh(Lam[k])) * (1 + mp.cos(k * th)) for k in odd)
                worst = max(worst, abs(V - Fn - Mv - S - rest) / V); assert worst < mp.mpf(10) ** (-35) and V > 0 and Fn > -mp.mpf(10) ** (-40)
                if n >= 30: assert Mv > -mp.mpf(10) ** (-30) * mp.cosh(m * tau); mmin = min(mmin, Mv / (mp.cosh(Lam[0]) - 1 + mp.mpf(10) ** (-60)))
                vmin = min(vmin, V / (mp.cosh(m * tau) - 1)); cnt += 1
    report('Lemma 9.7 (identity), (51), Lemma 9.8 (S > 0, n >= 8), Proposition 9.9 (M >= 0, n >= 30), calV > 0', cnt,
           f'identity error {mp.nstr(worst, 3)}; smallest S/(cosh(m tau)-1) = {mp.nstr(smin, 4)}; smallest M/(cosh Lambda_0 - 1) = {mp.nstr(mmin, 3)}; smallest calV/(cosh(m tau)-1) = {mp.nstr(vmin, 4)}')



def shifttopology():
    """Theorem 1.5 and Lemma 9.15: the chart (beta, s), nondegeneracy and index on the square, the two new families of
    limit systems, the further zeros for H < -1, and a numerical search for zeros of the limit systems."""
    import mpmath as mp
    mp.mp.dps = 60
    rnd = random.Random(15)
    tol = mp.mpf(10) ** (-28)
    def gam(m, k, l): return mp.mpf(factorial(m)) / (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))
    def E(x, H, m):
        return [mp.fsum(z ** k * mp.fsum(gam(m, k, l) * abs(z) ** (2 * l) * (H + 1 + abs(z) ** 2) ** (m - 2 * l - k) for l in range((m - k) // 2 + 1)) for z in x) for k in range(1, m + 1)]
    def Phi(a, al, be, m):
        return [mp.fsum(z ** k * mp.fsum(gam(m, k, l) * (al * be * (1 - be)) ** l * abs(z) ** (2 * l) * (be + (1 - be) * abs(z) ** 2) ** (m - 2 * l - k) for l in range((m - k) // 2 + 1)) for z in a) for k in range(1, m + 1)]
    def Psi(a, be, s, m):
        out = []
        for k in range(1, m + 1):
            lk = (m - k) // 2
            out.append(mp.fsum(z ** k * mp.fsum(gam(m, k, l) * s ** l * (1 - s) ** (lk - l) * abs(z) ** (2 * l) * (be + (1 - be) * abs(z) ** 2) ** (m - 2 * l - k) for l in range(lk + 1)) for z in a))
        return out
    def unit(n):
        a = [mp.mpc(rnd.gauss(0, 1), rnd.gauss(0, 1)) for _ in range(n)]; na = mp.sqrt(mp.fsum(abs(z) ** 2 for z in a))
        return [z / na for z in a]
    def intrinsic(fun, x, perm, n):
        """determinant of the derivative of fun at the labelled regular n-gon x, restricted to the complement of C x
        (real 2m x 2m matrix with respect to complex bases), and the size of the derivative along x and ix"""
        m = n - 1; w = mp.expjpi(mp.mpf(2) / n); nx = mp.sqrt(mp.fsum(abs(z) ** 2 for z in x))
        hh = mp.mpf(10) ** (-20); J = mp.matrix(2 * m, 2 * m)
        def der(d):
            fp = fun([z + hh * q for z, q in zip(x, d)]); fm = fun([z - hh * q for z, q in zip(x, d)])
            return [(p - q) / (2 * hh) for p, q in zip(fp, fm)]
        for c in range(1, n):
            v = [x[j] / nx * w ** (perm[j] * c) for j in range(n)]
            for part in (0, 1):
                dv = der([z * (mp.mpc(0, 1) if part else 1) for z in v])
                for k in range(m):
                    J[2 * k, 2 * (c - 1) + part] = dv[k].real; J[2 * k + 1, 2 * (c - 1) + part] = dv[k].imag
        dr = der([z / nx for z in x]); di = der([mp.mpc(0, 1) * z / nx for z in x]); radial = mp.mpf(0)
        for k in range(m):                      # positive scaling of the k-th complex component: the sign of det is unchanged
            sc = max(abs(J[i, j]) for i in (2 * k, 2 * k + 1) for j in range(2 * m))
            for i in (2 * k, 2 * k + 1):
                for j in range(2 * m): J[i, j] = J[i, j] / sc
            radial = max(radial, abs(dr[k]) / sc, abs(di[k]) / sc)   # derivative along x and ix, relative to the same scale
        return mp.det(J), radial

    # (60), the bijection, and the relation to the chart (36)
    cnt = 0
    for n in range(3, 9):
        m = n - 1
        for H in ('-1', '-0.999', '-0.5', '0', '0.37', '12'):
            H = mp.mpf(H)
            for scale in ('0.05', '1', '6'):
                x = [mp.mpf(scale) * mp.mpc(rnd.gauss(0, 1), rnd.gauss(0, 1)) for _ in range(n)]
                nx2 = mp.fsum(abs(z) ** 2 for z in x); nx = mp.sqrt(nx2)
                D = 1 + H + nx2; be = (1 + H) / D; c = nx2 / D ** 2; s = c / (1 + c)
                assert 0 <= be < 1 and 0 < s < 1
                assert abs(D - (1 - be) / c) < tol * D and abs(nx2 - (1 - be) ** 2 / c) < tol * nx2 and abs(1 + H - be * (1 - be) / c) < tol * (2 + abs(H))
                a = [z / nx for z in x]; e = E(x, H, m); ps = Psi(a, be, s, m)
                for k in range(1, m + 1):
                    lk = (m - k) // 2
                    assert abs(e[k - 1] - nx ** k * D ** (m - k) * (1 + c) ** lk * ps[k - 1]) < tol * (1 + abs(e[k - 1])), (n, H, k)
                    cnt += 1
                if H > -1:
                    al = 1 / (1 + H); assert abs(c - al * be * (1 - be)) < tol * (1 + c)
                    ph = Phi(a, al, be, m)
                    for k in range(1, m + 1):
                        assert abs(ph[k - 1] - (1 + c) ** ((m - k) // 2) * ps[k - 1]) < tol * (1 + abs(ph[k - 1])); cnt += 1
        for be in ('0', '0.3', '1'):
            a = unit(n); p0 = Psi(a, mp.mpf(be), mp.mpf(0), m); q0 = Phi(a, mp.mpf(0), mp.mpf(be), m)
            assert max(abs(u - v) for u, v in zip(p0, q0)) < tol; cnt += 1
    report('(60): E_k = |x|^k D^(m-k) (1+c)^(l_k) Psi_k, the inverse of the chart, c = alpha beta (1-beta), Psi(.;beta,0) = Phi(.;0,beta)', cnt)

    # Lemma 9.15: regular n-gons are zeros, kernel C a*, index +1, on the closed square
    cnt = 0; mn = mp.inf; grid = [mp.mpf(v) for v in ('0', '0.25', '0.5', '0.75', '1')]
    for n in range(3, 8):
        m = n - 1; w = mp.expjpi(mp.mpf(2) / n)
        for be in grid:
            for s in grid:
                perm = list(range(n)); rnd.shuffle(perm)
                a = [w ** j / mp.sqrt(n) for j in perm]
                assert max(abs(v) for v in Psi(a, be, s, m)) < mp.mpf(10) ** (-35)
                det, radial = intrinsic(lambda b: Psi(b, be, s, m), a, perm, n)
                assert det > mp.mpf(10) ** (-12) and radial < mp.mpf(10) ** (-30), (n, be, s, det, radial); mn = min(mn, det); cnt += 1
    report('Lemma 9.15: on the square [0,1]^2 the regular n-gons are zeros of Psi with kernel C a* and index +1, n = 3..7', cnt, f'smallest determinant after scaling the rows to size 1: {mp.nstr(mn, 5)}')

    # Theorem 1.5(i): index +1 for the systems E(.;H) with -1 <= H < 0
    cnt = 0; mn = mp.inf
    for n in range(3, 8):
        m = n - 1; w = mp.expjpi(mp.mpf(2) / n)
        for H in ('-1', '-0.99', '-0.6', '-0.2'):
            for rho in ('0.3', '1', '2.5'):
                H_, rho_ = mp.mpf(H), mp.mpf(rho)
                perm = list(range(n)); rnd.shuffle(perm)
                x = [rho_ * w ** j / mp.sqrt(n) for j in perm]
                e = E(x, H_, m); assert max(abs(v) for v in e) < mp.mpf(10) ** (-30)
                det, radial = intrinsic(lambda b: E(b, H_, m), x, perm, n)
                assert det > mp.mpf(10) ** (-12) and radial < mp.mpf(10) ** (-30), (n, H, rho, det, radial); mn = min(mn, det); cnt += 1
    report('Theorem 1.5(i): the zeros of the section for -1 <= H < 0 are nondegenerate of index +1, n = 3..7', cnt, f'smallest determinant after scaling the rows to size 1: {mp.nstr(mn, 5)}')

    # Lemma 9.15, case beta = 1: the pair kernel of the limit system is calV
    def gpol(m, k, C): return mp.fsum(gam(m, k, l) * C ** (m - 2 * l - k) for l in range((m - k) // 2 + 1))
    cnt = 0; mnV = mp.inf
    for n in (3, 4, 5, 8, 13):
        m = n - 1
        for c in ('0.1', '1', '7'):
            c = mp.mpf(c)
            def f(k, r): return r ** k * mp.fsum(gam(m, k, l) * c ** l * r ** (2 * l) for l in range((m - k) // 2 + 1))
            for _ in range(6):
                r = mp.mpf(10) ** rnd.uniform(-1.2, 1.2); r2 = r * mp.mpf(10) ** rnd.choice((-1, 1)) * mp.mpf(10) ** rnd.uniform(-2.5, -0.1)
                C1, C2 = 1 / (mp.sqrt(c) * r), 1 / (mp.sqrt(c) * r2)
                if C1 < C2: C1, C2 = C2, C1
                tau = mp.log(C1 / C2)
                Lf = [mp.log(f(k, r) * r2 ** m / (f(k, r2) * r ** m)) for k in range(1, m + 1)]
                Lg = [mp.log(gpol(m, k, C1) / gpol(m, k, C2)) for k in range(1, m + 1)]
                for i in range(0, 2 * n + 1):
                    th = mp.pi * i / n
                    V = (r ** m / r2 ** m + r2 ** m / r ** m) / 2 + 2 * mp.fsum((1 - mp.mpf(k) / n) * mp.cosh(Lf[k - 1]) * mp.cos(k * th) for k in range(1, m + 1))
                    cV = mp.cosh(m * tau) + 2 * mp.fsum((1 - mp.mpf(k) / n) * mp.cosh(Lg[k - 1]) * mp.cos(k * th) for k in range(1, m + 1))
                    assert abs(V - cV) < tol * (1 + abs(V)) and V > 0, (n, c, r, r2, i); mnV = min(mnV, V / (mp.cosh(m * tau) - 1)); cnt += 1
    report('Lemma 9.15, beta = 1: the pair kernel (10) of the limit system equals calV(C_1,C_2,theta), C = 1/(sqrt(c) r), and is positive', cnt, f'smallest V/(cosh(m tau)-1) = {mp.nstr(mnV, 5)}')

    # Lemma 9.15, case s = 1: V >= (m^2-m)(cosh ell - 1)
    cnt = 0; mnq = mp.inf
    for n in (3, 4, 5, 9, 20, 30):
        m = n - 1
        for be in ('0', '0.2', '0.5', '0.95', '1'):
            be = mp.mpf(be)
            def eta(r): return mp.log(be / r + (1 - be) * r)
            def f(k, r): return r ** m if (m - k) % 2 == 0 else r ** (m - 1) * (be + (1 - be) * r ** 2)
            for (r, r2) in ((mp.mpf('0.5'), mp.mpf('0.51')), (mp.mpf('0.2'), mp.mpf(3)), (mp.mpf(1), mp.mpf('1.4')), (mp.mpf('0.05'), mp.mpf('0.3')), (mp.mpf('0.9'), 1 / mp.mpf('0.9')), (mp.mpf(2), mp.mpf('2.000001'))):
                ell = abs(mp.log(r / r2)); tau = abs(eta(r) - eta(r2)); assert tau <= ell * (1 + mp.mpf(10) ** (-30))
                Lf = [mp.log(f(k, r) * r2 ** m / (f(k, r2) * r ** m)) for k in range(1, m + 1)]
                for k in range(1, m + 1):
                    assert abs(abs(Lf[k - 1]) - (tau if (m - k) % 2 else 0)) < mp.mpf(10) ** (-30)
                low = (m * m - m) * (mp.cosh(ell) - 1)
                for i in range(0, 4 * n + 1):
                    th = mp.pi * i / (2 * n)
                    V = (r ** m / r2 ** m + r2 ** m / r ** m) / 2 + 2 * mp.fsum((1 - mp.mpf(k) / n) * mp.cosh(Lf[k - 1]) * mp.cos(k * th) for k in range(1, m + 1))
                    assert V > 0 and V >= low * (1 - mp.mpf(10) ** (-20)), (n, be, r, r2, i, V, low); mnq = min(mnq, V / low); cnt += 1
    report('Lemma 9.15, s = 1: tau <= ell and V >= (m^2-m)(cosh ell - 1) > 0', cnt, f'smallest V/bound = {mp.nstr(mnq, 5)}')

    # Theorem 1.5(ii): further zeros for H < -1 on the sphere of radius sqrt(n(-1-H))
    cnt = 0
    for n in range(3, 9):
        m = n - 1; w = mp.expjpi(mp.mpf(2) / n)
        for H in ('-1.5', '-3'):
            H_ = mp.mpf(H); R = mp.sqrt(-1 - H_)
            if n % 2 == 0:
                x = []
                for i in range(n // 2):
                    z = R * mp.expj(mp.mpf(rnd.uniform(0, 6.283))); x += [z, -z]
            else:
                x = [R * w ** j for j in range(n)]; x[0] = -x[0]
            assert max(abs(v) for v in E(x, H_, m)) < mp.mpf(10) ** (-30) * (1 + R) ** (2 * m)
            assert abs(mp.fsum(abs(z) ** 2 for z in x) - n * (-1 - H_)) < tol
            assert max(abs(mp.fsum(z ** k for z in x)) / R ** k for k in range(1, n)) > mp.mpf('0.1')        # not a regular n-gon
            y = [R * w ** j for j in range(n)]
            assert max(abs(v) for v in E(y, H_, m)) < mp.mpf(10) ** (-30) * (1 + R) ** (2 * m); cnt += 1
    report('Theorem 1.5(ii): for H < -1 and rho^2 = n(-1-H) there are zeros which are not regular n-gons (and the regular n-gons are zeros)', cnt)

    # numerical search for zeros of Psi(.;beta,s) on the sphere (not part of any proof)
    import numpy as np
    from scipy.optimize import least_squares
    from itertools import permutations
    nrnd = np.random.default_rng(15)
    def gamf(m, k, l): return factorial(m) / (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))
    def psi_np(a, be, s, m, scaled):
        r2 = np.abs(a) ** 2; out = np.empty(m, dtype=complex)
        for k in range(1, m + 1):
            lk = (m - k) // 2; tot = 0.0
            for l in range(lk + 1):
                tot = tot + gamf(m, k, l) * s ** l * (1 - s) ** (lk - l) * r2 ** l * (be + (1 - be) * r2) ** (m - 2 * l - k)
            out[k - 1] = np.sum(a ** k * tot) / (gamf(m, k, 0) if scaled else 1.0)
        return out
    params = [(be, 1.0) for be in (0.0, 0.3, 0.7, 1.0)] + [(1.0, s) for s in (0.2, 0.5, 0.9)] + [(0.0, s) for s in (0.3, 0.8)] + [(0.5, 0.5)]
    found = runs = 0; worst = 0.0
    for n in (3, 4, 5):
        m = n - 1
        for (be, s) in params:
            got = 0
            for trial in range(40):
                v0 = nrnd.normal(size=2 * n); v0 /= np.linalg.norm(v0)
                def res(v):
                    p = psi_np(v[:n] + 1j * v[n:], be, s, m, True)
                    return np.concatenate([p.real, p.imag, [np.dot(v, v) - 1.0]])
                sol = least_squares(res, v0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=300); runs += 1
                if np.max(np.abs(sol.fun)) < 1e-10:
                    a = sol.x[:n] + 1j * sol.x[n:]
                    dev = max(float(np.max(np.abs(np.abs(a) - 1 / np.sqrt(n)))), max(abs(np.sum(a ** k)) for k in range(1, n)))
                    assert dev < 1e-6, (n, be, s, dev, a)
                    got += 1; worst = max(worst, dev)
            assert got >= 1, (n, be, s); found += got
    report('numerical search: every zero of Psi(.;beta,s) on the sphere that was found is a regular n-gon (n = 3, 4, 5; points with s = 1, with beta = 1, with beta = 0, and (1/2,1/2))', runs, f'{found} runs converged to a zero; largest deviation from a regular n-gon {worst:.1e}')
    # numerical values of dist(a, R_n)/|Psi(a;beta,s)| (the estimate of Theorem 1.5 says that this is bounded)
    txt = []
    for n in (3, 4, 5):
        m = n - 1; w = np.exp(2j * np.pi / n)
        gons = np.array([[w ** p[j] for j in range(n)] for p in ([0] + list(q) for q in permutations(range(1, n)))]) / np.sqrt(n)
        assert len(gons) == factorial(n - 1)
        best = 0.0; N = 6000
        for i in range(N):
            if i % 4 == 0:
                a = nrnd.normal(size=n) + 1j * nrnd.normal(size=n)
            else:
                a = gons[nrnd.integers(len(gons))] * np.exp(1j * nrnd.uniform(0, 2 * np.pi)) + 10 ** nrnd.uniform(-4, -0.5) * (nrnd.normal(size=n) + 1j * nrnd.normal(size=n))
            a = a / np.linalg.norm(a)
            be, s = [(0.0, 1.0, nrnd.uniform(), 1e-6 * nrnd.uniform(), 1 - 1e-6 * nrnd.uniform())[nrnd.integers(5)] for _ in range(2)]
            dist = np.sqrt(max(0.0, 2 - 2 * np.max(np.abs(gons.conj() @ a))))
            val = np.linalg.norm(psi_np(a, be, s, m, False))
            if dist > 1e-7:
                assert val > 0; best = max(best, dist / val)
        assert best < 1e3
        txt.append(f'n = {n}: {best:.3f}')
    report('largest dist(a, R_n)/|Psi(a;beta,s)| in a random sample of a and (beta,s) in [0,1]^2 with edges and corners (only a lower bound for the supremum)', 18000, '; '.join(txt))


def limits():
    """Theorem 1.6 (Section 8.4), the remarks after its proof, and the estimate for n <= 5 in Section 9.2"""
    import mpmath as mp
    import numpy as np
    rnd = random.Random(16); nrnd = np.random.default_rng(16)
    # ---- part (ii), identities.  Laurent polynomials in w = exp(it) with integer coefficients: {exponent: coefficient}
    def lm(p, q):
        r = {}
        for a, x in p.items():
            for b, y in q.items(): r[a + b] = r.get(a + b, 0) + x * y
        return {a: x for a, x in r.items() if x}
    def la(p, q, c=1):
        r = dict(p)
        for a, x in q.items(): r[a] = r.get(a, 0) + c * x
        return {a: x for a, x in r.items() if x}
    C = lambda j: la({j: 1}, {-j: 1})                       # 2 cos(j t)
    S2 = lambda j: la({0: 2}, C(2 * j), -1)                 # 4 sin^2(j t)
    lhs = la(lm(S2(3), C(1)), lm(S2(1), C(3)))              # 8 Q for theta_1 = t, theta_2 = 3t
    rhs = lm(lm(lm(S2(1), C(1)), C(2)), la({0: 3}, C(2)))   # 8 * 2 sin^2 t cos t cos 2t (3 + 2 cos 2t) = (4 sin^2 t)(2 cos t)(2 cos 2t)(3 + 2 cos 2t)
    assert lhs == rhs
    for l in range(1, 40):
        T = {}; U = {0: 1}
        for q in range(1, l + 1): T = la(T, C(2 * q - 1)); U = la(U, C(2 * q))
        s = la({1: 1}, {-1: 1}, -1)                         # 2i sin t
        assert lm(T, s) == la({2 * l: 1}, {-2 * l: 1}, -1) and lm(U, s) == la({2 * l + 1: 1}, {-2 * l - 1: 1}, -1)
    report('identities for Q (odd n) and for the partial sums T_l(k), as Laurent polynomials', 79, 'EXACT')
    # ---- part (ii), the sets of directions: every k has a positive and a negative partial sum
    mp.mp.dps = 40
    def levels(n):
        pi = mp.pi
        if n == 6: e = mp.mpf('0.05'); return [(2, pi / 2 + e), (2, pi / 4), (1, mp.mpf(0)), (1, mp.mpf(0))]
        if n % 2: M = (n - 1) // 2; lev = [[2, (2 * l - 1) * pi / n] for l in range(1, M + 1)] + [[1, pi]]; a, b = 0, 1
        else: M = n // 2; lev = [[1, mp.mpf(0)]] + [[2, 2 * pi * l / n] for l in range(1, M)] + [[1, pi]]; a, b = 1, 2
        s1, s2 = mp.sin(lev[a][1]), mp.sin(lev[b][1]); best = None
        for t in range(4, 45, 4):
            eps = mp.mpf(2) ** (-t / mp.mpf(4)); L = [x[:] for x in lev]; L[a][1] += eps * s2; L[b][1] -= eps * s1
            m = min(min(max(v), -min(v)) for v in ([sums for sums in partial(L, k)] for k in range(1, n)))
            if best is None or m > best[0]: best = (m, L)
        assert best[0] > 0, n
        return [tuple(x) for x in best[1]]
    def partial(lev, k):
        s = mp.mpf(0); v = []
        for c, th in lev: s += c * mp.cos(k * th); v.append(s)
        return v
    worst = mp.inf; LEV = {}
    for n in range(5, 41):
        LEV[n] = lev = levels(n); assert sum(c for c, _ in lev) == n
        m = min(min(max(v), -min(v)) for v in (partial(lev, k) for k in range(1, n))); assert m > 0, n; worst = min(worst, m)
    report('part (ii): for the sets of the proof every k = 1..n-1 has a positive and a negative partial sum, n = 5..40', 36, f'smallest margin {mp.nstr(worst, 3)}')
    # ---- part (ii), polynomials g_k with nonnegative coefficients and g_k(0) > 0, and the irregular zero
    mp.mp.dps = 80; txt = []; res = mp.mpf(0)
    for n in range(5, 13):
        lev = LEV[n]; N = len(lev)
        for a in (2, 3, 5, 10, 20, 50, 100, 200, 400, 1000, 3000):
            r = [mp.mpf(1)] + [mp.exp(-mp.mpf(a) ** (-2 * (N - l + 1)) / 2) for l in range(2, N + 1)]
            p = [a ** (2 * (N - j) + 1) for j in range(1, N)] + [0]; g = {}
            for k in range(1, n):
                Tt = [mp.fsum(r[l] ** (k + 2 * p[j]) * lev[l][0] * mp.cos(k * lev[l][1]) for l in range(N)) for j in range(N)]
                if not max(Tt) > 0 > min(Tt): break
                c = [mp.mpf(1)] * N; R = mp.fsum(Tt); i = Tt.index(min(Tt)) if R > 0 else Tt.index(max(Tt)); c[i] -= R / Tt[i]; assert min(c) > 0; g[k] = c
            if len(g) == n - 1: break
        assert len(g) == n - 1, n
        x = []
        for l in range(N): x += [r[l] * mp.expj(lev[l][1]), r[l] * mp.expj(-lev[l][1])] if lev[l][0] == 2 else [r[l] * mp.expj(lev[l][1])]
        assert len(x) == n and max(abs(z) for z in x) - min(abs(z) for z in x) > mp.mpf(10) ** -30
        for k in range(1, n):
            val = [z ** k * mp.fsum(c * (abs(z) ** 2) ** q for c, q in zip(g[k], p)) for z in x]
            res = max(res, abs(mp.fsum(val)) / mp.fsum(abs(v) for v in val))
        txt.append(f'n={n}: a={a}, {N} moduli')
    assert res < mp.mpf(10) ** -50
    report('part (ii): polynomial systems with an irregular zero, n = 5..12 (80 digits)', 8, f'relative residual <= {mp.nstr(res, 2)}; ' + '; '.join(txt))
    # ---- the explicit example for n = 5 (rational coordinates and moduli), and the sets close to the regular hexagon
    def cpow(z, k):
        u = (F(1), F(0))
        for _ in range(k): u = (u[0] * z[0] - u[1] * z[1], u[0] * z[1] + u[1] * z[0])
        return u
    A, B, s, c = (F(55, 73), F(48, 73)), (F(-60, 229), F(221, 229)), F(1499, 1500), F(-99, 100); sg = []
    assert A[0] ** 2 + A[1] ** 2 == 1 == B[0] ** 2 + B[1] ** 2
    for k in range(1, 5):
        v = [2 * cpow(A, k)[0] + 2 * s ** (k + 2 * p) * cpow(B, k)[0] + c ** (k + 2 * p) for p in (1400, 90, 0)]; sg.append(''.join('+' if y > 0 else '-' for y in v))
        co = [F(1)] * 3; R = sum(v); i = v.index(min(v)) if R > 0 else v.index(max(v)); co[i] -= R / v[i]
        assert min(co) > 0 and sum(y * z for y, z in zip(co, v)) == 0         # rational a_k, b_k, c_k > 0 with E_k(x) = 0
    assert sg == ['++-', '+--', '-+-', '--+'], sg
    report('part (ii): the explicit example for n = 5, all four equations with positive rational coefficients', 4, 'EXACT')
    mp.mp.dps = 40; w = []
    for e in (mp.mpf(1) / 20, mp.mpf(1) / 100, mp.mpf(1) / 1000, mp.mpf(1) / 10 ** 5):
        lev = [(2, 2 * mp.pi / 3 + e + e * e), (1, mp.mpf(0)), (2, mp.pi / 3 + e), (1, mp.pi)]
        w.append(min(min(max(v), -min(v)) for v in (partial(lev, k) for k in range(1, 6)))); assert w[-1] > 0
    report('part (ii): the sets close to the regular hexagon, eps = 1/20, 10^-2, 10^-3, 10^-5: both signs for k = 1..5', 20, 'smallest margins ' + ', '.join(mp.nstr(y, 2) for y in w))
    # ---- part (i): ordered positive weights w_1 <= ... <= w_n with sum w_j z_j^k = 0 exist iff 0 lies in the hull of the sums of the i heaviest terms
    def feas(z, k):
        P = np.cumsum(z ** k, axis=1); a = np.sort(np.angle(P), axis=1)
        return np.maximum(np.max(np.diff(a, axis=1), axis=1), a[:, 0] + 2 * np.pi - a[:, -1]) < np.pi
    lev5 = [(int(c), float(t)) for c, t in LEV[5]]
    # control: for the directions of part (ii), n = 5, such weights exist for every k (in a pair of conjugate directions both weights are equal)
    for k in range(1, 5):
        P = np.array([[sum(c * np.cos(k * t) for c, t in lev5[:i + 1]) for i in range(len(lev5))]]); assert P.max() > 0 > P.min()
    cnt = {3: 0, 4: 0}; some = {3: 0, 4: 0}
    for rep in range(12):
        N = 250000
        for n in (3, 4):
            sq = np.exp(2j * np.pi * nrnd.permuted(np.tile(np.arange(n), (N, 1)), axis=1) / n)
            sc = [None, 1.0, 0.3, 0.05, 1e-2, 1e-4][rep % 6]
            z = np.exp(1j * nrnd.uniform(-np.pi, np.pi, (N, n))) if sc is None else sq * np.exp(1j * sc * nrnd.normal(size=(N, n)))
            f = np.ones(N, bool); g2 = np.ones(N, bool)
            for k in range(1, n):
                f &= feas(z, k)
                if k < n - 1: g2 &= feas(z, k)
            some[n] += int(g2.sum()); cnt[n] += int(f.sum())
    assert cnt[3] == 0 and cnt[4] == 0 and some[3] > 1000 and some[4] > 1000
    report('part (i): random directions near and far from the regular n-gons, n = 3, 4: never ordered positive weights for all k', 6000000, f'for all k < n-1 alone they exist in {some[3]} and {some[4]} cases')
    # ---- actual systems with increasing functions: Levenberg-Marquardt finds only regular n-gons for n <= 4, and for n = 5 under the bound on the degrees
    def search(n, kind, B, reps):
        m = n - 1; zeros = 0; worst = 0.0
        for _ in range(reps):
            if kind == 'degree': C_ = [(np.exp(3 * nrnd.normal(size=(B, m - k + 1))), np.arange(m - k + 1)) for k in range(1, n)]
            else: C_ = [(np.exp(3 * nrnd.normal(size=(B, 4))), np.sort(nrnd.integers(0, 12, 4))) for k in range(1, n)]
            def system(x):
                r2 = np.abs(x) ** 2; F_ = np.zeros((B, 2 * m + 1)); J = np.zeros((B, 2 * m + 1, 2 * n))
                for k in range(1, n):
                    c, q = C_[k - 1]; g = (r2[:, :, None] ** q * c[:, None, :]).sum(-1); dg = (q * r2[:, :, None] ** np.maximum(q - 1, 0) * c[:, None, :]).sum(-1)
                    e = x ** k * g; s = np.abs(e).sum(1)[:, None]; v = e.sum(1) / s[:, 0]
                    a = (k * x ** (k - 1) * g + x ** k * dg * np.conj(x)) / s; b = x ** (k + 1) * dg / s; dr, di = a + b, 1j * (a - b)
                    F_[:, 2 * k - 2] = v.real; F_[:, 2 * k - 1] = v.imag
                    J[:, 2 * k - 2, :n] = dr.real; J[:, 2 * k - 1, :n] = dr.imag; J[:, 2 * k - 2, n:] = di.real; J[:, 2 * k - 1, n:] = di.imag
                F_[:, 2 * m] = r2.sum(1) - n; J[:, 2 * m, :n] = 2 * x.real; J[:, 2 * m, n:] = 2 * x.imag
                return F_, J
            x = np.exp(nrnd.normal(size=(B, n)) * nrnd.choice([0.05, 0.3, 1.0], size=(B, 1)) + 2j * np.pi * nrnd.random((B, n))); x *= np.sqrt(n / (np.abs(x) ** 2).sum(1))[:, None]
            lam = np.full(B, 1e-2); F_, J = system(x); f = (F_ ** 2).sum(1)
            for it in range(50):
                A = np.einsum('bij,bik->bjk', J, J) + lam[:, None, None] * np.eye(2 * n); d = -np.linalg.solve(A, np.einsum('bij,bi->bj', J, F_)[:, :, None])[:, :, 0]
                y = x + d[:, :n] + 1j * d[:, n:]; F2, J2 = system(y); f2 = (F2 ** 2).sum(1); ok = f2 < f
                x = np.where(ok[:, None], y, x); F_ = np.where(ok[:, None], F2, F_); J = np.where(ok[:, None, None], J2, J); f = np.where(ok, f2, f); lam = np.where(ok, lam * 0.2, lam * 5).clip(1e-14, 1e8)
            z = f < 1e-22; u = x / np.sqrt((np.abs(x) ** 2).mean(1))[:, None]; dev = sum(np.abs((u ** k).sum(1)) for k in range(1, n))
            zeros += int(z.sum()); worst = max(worst, float(dev[z].max()) if z.any() else 0.0)
        assert zeros > 500 and worst < 1e-5, (n, kind, zeros, worst)
        return zeros, worst
    out = [search(3, 'any', 200, 6), search(4, 'any', 300, 10), search(5, 'degree', 200, 9)]
    report('numerical search for zeros of random systems: n = 3, 4 with polynomials of degree <= 11, n = 5 with degrees <= 4-k', 6000, f'{out[0][0]} + {out[1][0]} + {out[2][0]} zeros found, all regular n-gons (deviation <= {max(o[1] for o in out):.0e})')
    # ---- remark on two moduli: tr M_Z^2 >= n^2 |Z| and tr(M_Z M_Z') >= 0
    low = 9.0; low2 = 9.0
    for _ in range(4000):
        n = int(nrnd.integers(2, 13)); a = int(nrnd.integers(1, n + 1)); b = int(nrnd.integers(1, n + 1)); ix = np.arange(n)[:, None] - np.arange(n)[None, :]
        A = [sum(z ** ix for z in np.exp(2j * np.pi * (nrnd.random(q) if nrnd.random() < .7 else np.arange(q) / n))) for q in (a, b)]
        low = min(low, np.trace(A[0] @ A[0]).real / (n * n * a)); low2 = min(low2, np.trace(A[0] @ A[1]).real / (n * a * b))
    assert low > 1 - 1e-9 and low2 > -1e-9
    report("remark on two moduli: tr M_Z^2 >= n^2 |Z|, tr(M_Z M_Z') >= 0 for random families", 4000, f'smallest quotients {low:.6f}, {low2:.1e}')
    # ---- the estimate for n <= 5: exact coefficients, and random kernels with |L_k| <= (m-k) tau
    co = lambda n: [2 * (1 - F(k, n)) * F(n - 1 - k, n - 1) ** 2 for k in range(1, n - 1)]
    assert 1 - sum(co(3)) == F(2, 3) and 1 - sum(co(4)) == F(2, 9) and co(5) == [F(9, 10), F(3, 10), F(1, 20)]
    assert 1 - co(5)[0] - co(5)[2] == F(1, 20) and 1 - co(5)[1] - co(5)[2] == F(13, 20) and 2 * F(13, 20) ** 2 > F(9, 10) ** 2
    lo = 9.0; N = 400000
    for n in (2, 3, 4, 5):
        m = n - 1; t = 10 ** nrnd.uniform(-2, 1, N); th = nrnd.uniform(0, np.pi, N); v = np.cosh(m * t)
        for k in range(1, n): v = v + 2 * (1 - k / n) * np.cosh(np.minimum(1, nrnd.choice([0, 1, 2], N) * nrnd.random(N)) * (m - k) * t) * np.cos(k * th)
        lo = min(lo, float((v / (np.cosh(m * t) - 1)).min()))
    assert lo > 0
    report('Section 9.2, n <= 5: the coefficients of the estimate (EXACT) and random kernels with |L_k| <= (m-k) tau', 4 * N, f'smallest V/(cosh(m tau) - 1): {lo:.3f}')
    # n = 6: polynomials with nonnegative coefficients and deg g_k <= 5-k whose kernel with weight r^5 is negative at theta = pi
    g6 = {1: lambda u: 1, 2: lambda u: 1 + u ** 3, 3: lambda u: 1, 4: lambda u: 1 + u, 5: lambda u: 1}; q = F(3, 2); ch = lambda z: (z + 1 / z) / 2
    V = ch(q ** 5) + sum(2 * (1 - F(k, 6)) * ch(q ** (k - 5) * F(g6[k](F(3, 2))) / g6[k](F(2, 3))) * (-1) ** k for k in range(1, 6))   # r^2 = 3/2, s^2 = 2/3, r/s = 3/2
    assert V == F(-1043, 5184)
    report('after Proposition 8.5(i): for n = 6 the kernel with weight r^5 can be negative', 1, f'EXACT, V = {V} for r^2 = 3/2, s^2 = 2/3, theta = pi')
    # ---- n = 3: further solutions of norm rho exist for H < -1 iff (16-4 sqrt 2)/7 <= rho^2/(-1-H) <= (16+4 sqrt 2)/7
    def coef(x, H):
        f = [mp.fsum((H + abs(mp.expjpi(mp.mpf(t) / 4) - z) ** 2) ** 2 for z in x) for t in range(8)]
        return max(abs(mp.fsum(f[t] * mp.expjpi(mp.mpf(k * t) / 4) for t in range(8))) / 8 for k in (1, 2))
    lo, hi = (16 - 4 * mp.sqrt(2)) / 7, (16 + 4 * mp.sqrt(2)) / 7; got = 0; w = mp.mpf(0)
    for H in (mp.mpf('-1.2'), mp.mpf(-2), mp.mpf(-5)):
        for q in (mp.mpf(1), lo * mp.mpf('0.999'), lo * mp.mpf('1.001'), mp.mpf(2), mp.mpf(3), hi * mp.mpf('0.999'), hi * mp.mpf('1.001'), mp.mpf(5)):
            rho2 = q * (-1 - H); c = 1 - 2 / q                       # nu = (a,a,b): 2a^2 + b^2 = 1, ab = -c
            disc = 1 - 8 * c * c; sols = []
            if disc >= 0:
                for sg in (1, -1):
                    a = mp.sqrt((1 + sg * mp.sqrt(disc)) / 4); sols.append((a, -c / a)) if a else None
            assert bool(sols) == bool(lo <= q <= hi)
            for a, b in sols:
                nu = [a, a, b]; u = [1 / mp.sqrt(2), -1 / mp.sqrt(2), mp.mpf(0)]; v = [nu[1] * u[2] - nu[2] * u[1], nu[2] * u[0] - nu[0] * u[2], nu[0] * u[1] - nu[1] * u[0]]
                x = [mp.sqrt(rho2 / 2) * mp.mpc(p, q_) for p, q_ in zip(u, v)]
                assert abs(sum(abs(z) ** 2 for z in x) - rho2) < mp.mpf(10) ** -30 and abs(sum(x)) > mp.mpf(10) ** -3      # a regular 3-gon has sum x_j = 0
                w = max(w, coef(x, H)); got += 1
    assert w < mp.mpf(10) ** -30 and got == 3 * (3 * 2 + 1), (got, w)   # two solutions for three of the norms inside the range, one (b = 0) for rho^2 = 2(-1-H)
    report('remark on n = 3: irregular solutions for H < -1 exactly in the stated range of norms', 24, f'{got} solutions, largest Fourier coefficient of order 1, 2: {mp.nstr(w, 2)}')


def degrees():
    """Proposition 8.5(ii): zeros which are not regular n-gons for polynomials g_k with deg g_k <= n-1-k, for every n >= 45.
    Data: degree_examples.json.  Integer arithmetic; floating point is used only to choose two exponents for every k."""
    import json, math
    here = os.path.dirname(os.path.abspath(__file__))
    J = json.load(open(os.path.join(here, 'degree_examples.json'), encoding='utf-8')); D = J['unit']; W = 10 ** 45; U = 10 ** 60
    # One example y: the number a = A0/D with multiplicity c, the number -R0/D (if R0 is given), and the pairs -r e^{+-i psi} with r = R/D,
    # e^{i psi} = (D + iT)^2/(D^2 + T^2).  The r of the pair number `free` is not R/D but defined by S_{m,0} = 0 (R/D is an approximation).
    # Conditions: S_{m,0} = 0, and for k = 1..m-1 two of the sums S_{k,p} = sum_i y_i^k |y_i|^(2p), 0 <= p <= m-k, have opposite signs.
    def verify(ex):
        m, (c, A0), pairs, fr = ex['order'], ex['positive'], ex['pairs'], ex['free']
        pts = [(2, R, T) for R, T in pairs] + ([(1, ex['negative'], 0)] if ex['negative'] else [])
        N = c + sum(mu for mu, R, T in pts); assert N == ex['N'] and m in (N, N - 1) and c > 0 and 0 <= fr < len(pairs)
        assert all(type(z) is int and z > 0 for q in pairs for z in q) and type(A0) is int and 0 < A0 < D
        C = []                                                              # C[j][k] = mu (-1)^k Re (D + iT)^(2k), an integer; the denominator is den[j]^k
        for mu, R, T in pts:
            u, v = D * D - T * T, 2 * D * T; x, y = 1, 0; L = [mu]
            for k in range(1, m + 1): x, y = x * u - y * v, x * v + y * u; L.append(mu * (-1) ** k * x)
            C.append(L)
        den = [D * D + T * T for mu, R, T in pts]
        def rest(k, e):                                                     # integers l <= U * (sum without the free pair) <= h
            q = c * U * A0 ** e // D ** e; l, h = q, q + 1
            for j, (mu, R, T) in enumerate(pts):
                if j != fr: q = C[j][k] * U * R ** e // (D ** e * den[j] ** k); l += q; h += q + 1
            return l, h
        # r^m = -(rest)/(C/den^m) for the free pair: A/W <= r <= B/W
        l, h = rest(m, m); cf, df = C[fr][m], den[fr] ** m; assert (cf > 0 and h < 0) or (cf < 0 and l > 0)
        lo_, hi_ = (-h, -l) if cf > 0 else (l, h); cf = abs(cf)             # lo_/U <= cf r^m/df <= hi_/U
        def root(X):                                                        # largest A with cf (A/W)^m / df <= X/U
            A, B = 0, 2 * W
            while B - A > 1:
                M = (A + B) // 2
                if cf * M ** m * U <= X * df * W ** m: A = M
                else: B = M
            return A
        A, B = root(lo_), root(hi_) + 1; assert 0 < A < B and B - A < 10 ** 6 and abs(A * D - pairs[fr][0] * W) < 10 ** 3 * W
        assert B * D < A0 * W or A0 * W < A * D                             # not all moduli are equal
        def total(k, e):                                                    # integers l <= U * sum_i y_i^k |y_i|^(e-k) <= h
            l, h = rest(k, e); q = C[fr][k]; d = W ** e * den[fr] ** k; X, Y = (A, B) if q >= 0 else (B, A)
            return l + q * U * X ** e // d, h + q * U * Y ** e // d + 1
        t = [(mu, math.log(A / W if j == fr else R / D), 2 * math.atan2(T, D)) for j, (mu, R, T) in enumerate(pts)]; la = math.log(A0 / D); worst = 9.0; used = {}
        for k in range(1, m):
            ex_ = range(k, 2 * m - k + 1, 2)                                # e = k + 2p
            S = [c * math.exp(e * la) + (-1) ** k * sum(mu * math.exp(e * lr) * math.cos(k * ps) for mu, lr, ps in t) for e in ex_]
            w = [c * math.exp(e * la) + sum(mu * math.exp(e * lr) for mu, lr, ps in t) for e in ex_]
            q = [s / v for s, v in zip(S, w)]; ep, en = ex_[q.index(max(q))], ex_[q.index(min(q))]
            assert total(k, ep)[0] > 0 and total(k, en)[1] < 0, (N, m, k)   # the two signs, exactly
            worst = min(worst, max(q), -min(q)); used[k] = (ep, en)
        return N, m, worst, (A, B), used
    direct, base, out = [], [], {}
    for ex in J['examples']:
        N, m, worst, ab, used = verify(ex); out[N, m] = (ex, worst, ab, used); (base if m == N else direct).append(N)
    base.sort(); direct.sort()
    report('Proposition 8.5(ii): admissible vectors of order N', len(base), f'EXACT; N = {base[0]}..{base[-1]}, smallest normalized margin {min(out[N, N][1] for N in base):.1e}')
    report('Proposition 8.5(ii): admissible vectors of order N-1', len(direct), f'EXACT; N = {direct[0]}..{direct[-1]}, smallest normalized margin {min(out[N, N - 1][1] for N in direct):.1e}')
    # ---- every n > lo is d N + r with d a power of 2, 1 <= r <= d and N in the list; the smaller n directly
    lo, hi = base[0], base[-1]; assert base == list(range(lo, hi + 1)) and hi + 1 >= 2 * lo and direct == list(range(direct[0], lo + 1))
    assert (direct[0], lo, hi) == (45, 59, 117)                             # the ranges used in the proof of the proposition
    def split(n):
        d = 1
        while n > d * (hi + 1): d *= 2
        N = (n - 1) // d; return d, N, n - d * N
    for n in range(lo + 1, 20001):
        d, N, r = split(n); assert lo <= N <= hi and 1 <= r <= d and all(k // d <= N and d * (N - k // d) <= n - 1 - k for k in (d, d * N, d * ((n - 1) // d)))
    report(f'every n from {direct[0]} on is covered: n = d N + r with d = 2^i, 1 <= r <= d (tested up to n = 20000)', 20001 - direct[0], 'EXACT')
    # ---- direct evaluation with polynomials g_k: positive coefficients, degree <= n-1-k
    import mpmath as mp
    mp.mp.dps = 60; res = mp.mpf(0); ns = [direct[0], lo, lo + 1, 61, hi + 2, 200, 240]
    for n in ns:
        d, N, r = (1, n, 0) if n in direct else split(n); m = N - 1 if n in direct else N; ex, _, (A, B), used = out[N, m]
        y = [mp.mpf(ex['positive'][1]) / D] * ex['positive'][0]
        for j, (R, T) in enumerate(ex['pairs']):
            z = -(mp.mpf(A) / W if j == ex['free'] else mp.mpf(R) / D) * mp.mpc(D, T) ** 2 / (D * D + T * T); y += [z, mp.conj(z)]
        if ex['negative']: y.append(mp.mpc(-mp.mpf(ex['negative']) / D))
        x = [abs(z) ** (mp.mpf(1) / d) * mp.expj((mp.arg(z) + 2 * mp.pi * i) / d) for z in map(mp.mpc, y) for i in range(d)]
        x += [mp.mpc(0)] * (n - len(x)); assert len(x) == n; ax = [abs(z) for z in x]; ay = [abs(z) for z in y]; assert max(ax) - min(ax) > 0.001
        def powers(v, q):
            L = [mp.mpf(1)]
            for _ in range(q): L.append(L[-1] * v)
            return L
        py = [powers(b * b, m) for b in ay]; px = [powers(b ** (2 * d), m) for b in ax]; zy = [mp.mpf(1)] * N; zx = [mp.mpf(1)] * n; H = {}
        for j in range(1, m + 1):                                           # h_j: all coefficients positive, two of them chosen such that the sum is zero
            zy = [u * z for u, z in zip(zy, y)]; V = [mp.fsum(mp.re(u) * q[i] for u, q in zip(zy, py)) for i in range(m - j + 1)]
            if j == m: H[j] = [mp.mpf(1)]; continue
            ip, im = (used[j][0] - j) // 2, (used[j][1] - j) // 2; h = [mp.mpf(1) / 1000] * (m - j + 1); h[ip] += 1; h[im] += 1
            R = mp.fsum(a_ * b_ for a_, b_ in zip(h, V)); i = im if R > 0 else ip; h[i] -= R / V[i]; H[j] = h
        for k in range(1, n):                                               # g_k(tau) = h_j(tau^d) for k = d j, and g_k = 1 for the other k
            zx = [u * z for u, z in zip(zx, x)]; h = H[k // d] if k % d == 0 else [mp.mpf(1)]
            assert min(h) > 0 and d * (len(h) - 1) <= n - 1 - k
            val = [u * mp.fsum(c * q[i] for i, c in enumerate(h)) for u, q in zip(zx, px)]
            res = max(res, abs(mp.fsum(val)) / mp.fsum(abs(v) for v in val))
    assert res < mp.mpf(10) ** -40
    report('direct evaluation of the systems with 60 digits, n = ' + ', '.join(map(str, ns)), len(ns), f'relative residual <= {mp.nstr(res, 2)}')


def _chebs(m):
    """coefficients of T_0..T_m (integers, low degree first)"""
    T = [[F(1)], [F(0), F(1)]]
    for k in range(2, m + 1): T.append(padd([F(0)] + [2 * v for v in T[-1]], T[-2], F(-1)))
    return T[:m + 1]

def _bernstein(p, a, b):
    """Bernstein coefficients of the polynomial p on [a,b]; p lies between the smallest and the largest of them there"""
    D = len(p) - 1; q = [F(0)]
    for v in reversed(p): q = padd(pmul(q, [a, b - a]), [v])                # q(s) = p(a + (b-a)s)
    q = q + [F(0)] * (D + 1 - len(q))
    return [sum(F(comb(i, j), comb(D, j)) * q[j] for j in range(i + 1)) for i in range(D + 1)]

def _no_positive_root(q):
    """exact, by Sturm's theorem: the polynomial q (q[0] > 0) has no zero in (0, oo)"""
    q = trim(q); assert q[0] > 0 and q[-1] > 0
    seq = [q, [i * v for i, v in enumerate(q)][1:]]
    while len(seq[-1]) > 1 or seq[-1][0] != 0:
        a, b = list(seq[-2]), seq[-1]
        while len(a) >= len(b):                                             # remainder of a by b
            c = a[-1] / b[-1]; s = len(a) - len(b)
            for i, v in enumerate(b): a[i + s] -= c * v
            a.pop()
            if not a: break
        a = trim(a) if a else [F(0)]
        if a == [F(0)]: break
        seq.append([-v for v in a])
    changes = lambda L: sum(1 for x, y in zip(L, L[1:]) if x * y < 0)
    at0 = [p[0] for p in seq if p[0] != 0]; atinf = [p[-1] for p in seq if p[-1] != 0]
    return changes(at0) == changes(atinf)

def refined():
    """Proposition 8.5(i): the refined pair test (Lemma 8.6), the chord estimate (Lemma 8.7) and the positivity of W(tau, theta) for n <= 10.
    The verification of W > 0 for n = 9 and n = 10 is part of the proof; everything else is a safeguard."""
    import sympy as sp, mpmath as mp
    rng = random.Random(86); q = lambda a, b: F(rng.randint(a * 60, b * 60), 60)
    # ---- Lemma 8.6: sum_{i,j} f_i f_j (u_i-u_j)^2 cos k(t_i-t_j) = 2 Re(B conj E) - 2|U|^2 with E = sum f e, U = sum f u e, B = sum f u^2 e; e_j on the unit circle
    cnt = 0
    for n in range(2, 10):
        z = []
        for _ in range(n): t = q(-3, 3); z.append(((1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)))
        e = [(F(1), F(0))] * n
        for k in range(1, n):
            e = [(a * c - b * d, a * d + b * c) for (a, b), (c, d) in zip(e, z)]
            f = [q(1, 5) for _ in range(n)]; u = [q(-4, 4) for _ in range(n)]
            S = lambda w: (sum(a * c for a, (c, _) in zip(w, e)), sum(a * d for a, (_, d) in zip(w, e)))
            E, U, B = S(f), S([a * b for a, b in zip(f, u)]), S([a * b * b for a, b in zip(f, u)])
            lhs = sum(f[i] * f[j] * (u[i] - u[j]) ** 2 * (e[i][0] * e[j][0] + e[i][1] * e[j][1]) for i in range(n) for j in range(n))
            assert lhs == 2 * (B[0] * E[0] + B[1] * E[1]) - 2 * (U[0] ** 2 + U[1] ** 2); cnt += 1
    report('identity in the proof of Lemma 8.6 with rational data, n <= 9', cnt, 'EXACT')
    # ---- Lemma 8.7: the vectors X, T, N, their products and derivatives (computer algebra; phi arbitrary, q^2 = v^2 phi^2 - phi'^2, u' = q/phi^2)
    t = sp.symbols('t', real=True); v = sp.symbols('v', positive=True); P, Q, U, P1, P2 = sp.symbols('P Q U P1 P2')
    ph, qq, uu = (sp.Function(s)(t) for s in ('phi', 'q', 'u')); p1, p2 = ph.diff(t), ph.diff(t, 2)
    def D(x):
        x = x.diff(t)
        for a, b in ((uu.diff(t), qq / ph ** 2), (qq.diff(t), p1 * (v ** 2 * ph - p2) / qq)): x = x.subs(a, b)
        return x
    def zero(x):
        x = sp.numer(sp.together(x.subs(p2, P2).subs(p1, P1).subs(ph, P).subs(qq, Q).subs(uu, U)))
        return sp.expand(sp.rem(sp.expand(x), P1 ** 2 - v ** 2 * P ** 2 + Q ** 2, P1)) == 0
    form = lambda X, Y: X[0] * Y[2] + X[2] * Y[0] - 2 * X[1] * Y[1]
    X = [ph, ph * uu, ph * uu ** 2 + 1 / ph]; T = [D(x) / v for x in X]; N = [qq / v, (qq * uu - p1 / ph) / v, (qq * uu ** 2 - 2 * uu * p1 / ph - qq / ph ** 2) / v]
    kap = (v ** 2 * ph - p2) / qq
    ok = [zero(form(X, X) - 2), zero(form(T, T) + 2), zero(form(N, N) + 2), zero(form(X, T)), zero(form(X, N)), zero(form(T, N))]
    ok += [zero(D(T[i]) - v * X[i] + kap * N[i]) for i in range(3)] + [zero(D(N[i]) - kap * T[i]) for i in range(3)]
    d, y = sp.symbols('d y', positive=True); k0 = 1 - d ** 2 / v ** 2; dl = d * sp.sqrt(2 - d ** 2 / v ** 2); Z = sp.sqrt(2) * v / dl * sp.sinh(dl * t / 2)
    ok += [sp.simplify(v ** 2 * (1 - k0 ** 2) - dl ** 2) == 0, sp.expand((1 + y) ** 2 - 1 - y ** 2 - 2 * y) == 0, sp.expand((1 + y) ** 2 - 1 - k0 ** 2 * y ** 2 - y * (2 + (1 - k0 ** 2) * y)) == 0,
           sp.simplify(Z.diff(t) ** 2 - (2 * v ** 2 + dl ** 2 * Z ** 2) / 4) == 0, sp.simplify((2 * Z ** 2 - 2 * v ** 2 / dl ** 2 * (sp.cosh(dl * t) - 1)).rewrite(sp.exp)) == 0]
    assert all(ok)
    report("Lemma 8.7: products of X, T, N, the equations X' = vT, T' = vX - kN, N' = kT, and the algebra of the comparison", len(ok), 'SYMBOLIC')
    mp.mp.dps = 30; lo = hi = kl = kh = mp.inf; cnt = 0
    def random_phi(dd):
        ex = [j for j in range(-dd, dd + 1, 2) if rng.random() < .6] or [rng.choice(range(-dd, dd + 1, 2))]
        return [(mp.mpf(rng.random()) ** 3 * mp.exp(rng.uniform(-3, 3)) + mp.mpf(10) ** -4, j) for j in ex]
    def middle(co, v2, a, b):                                               # phi/phi + phi/phi + phi phi (u-u)^2 with u' = q/phi^2, q^2 = v2 phi^2 - phi'^2, by Gauss-Legendre quadrature
        f = lambda x: mp.fsum(A * mp.exp(j * x) for A, j in co); f1 = lambda x: mp.fsum(A * j * mp.exp(j * x) for A, j in co)
        du = mp.quad(lambda x: mp.sqrt(max(mp.mpf(0), v2 * f(x) ** 2 - f1(x) ** 2)) / f(x) ** 2, [a, (a + b) / 2, b])
        return f(a) / f(b) + f(b) / f(a) + f(a) * f(b) * du ** 2
    for i in range(400):
        dd = rng.randint(1, 8); co = random_phi(dd); v2 = mp.mpf(dd * dd) * (1 if i % 2 else 1 + mp.mpf(rng.expovariate(1.5))); a = mp.mpf(rng.uniform(-1, 1)); tau = mp.mpf(rng.uniform(.05, 2.5)) / dd
        M = middle(co, v2, a, a + tau); y = v2 * tau ** 2; d2 = dd * dd * (2 - dd * dd / v2)
        lo = min(lo, (M - 2 - y) / y); hi = min(hi, (2 + v2 / d2 * (2 * mp.cosh(mp.sqrt(d2) * tau) - 2) - M) / y); cnt += 1
        f0, f1, f2 = (mp.fsum(A * mp.mpf(j) ** e * mp.exp(j * a) for A, j in co) for e in (0, 1, 2)); q = mp.sqrt(max(mp.mpf(0), v2 * f0 ** 2 - f1 ** 2)); w = mp.sqrt(v2) * q; g = v2 * f0 - f2
        kl = min(kl, (g - (1 - dd * dd / v2) * w) / (v2 * f0)); kh = min(kh, (w - g) / (v2 * f0))
    assert min(lo, hi, kl, kh) > -mp.mpf(10) ** -12
    report('Lemma 8.7: both bounds, and the bounds for the curvature, for random exponential sums and random v >= d', cnt, f'smallest relative margins {mp.nstr(lo, 2)}, {mp.nstr(hi, 2)}; {mp.nstr(kl, 2)}, {mp.nstr(kh, 2)}')
    # ---- the numbers in the proof for n <= 8
    c = lambda n, k: F(n - k, n); tab = lambda n, e: [2 * c(n, k) * (n - 1 - k) ** e for k in range(1, n)]
    for n in range(2, 60):
        al = [c(n, k) * (n - 1 - k) ** 2 for k in range(n)] + [F(0), F(0)]
        assert all(al[k] - 2 * al[k + 1] + al[k + 2] >= 0 for k in range(n)) and al[0] - 2 * al[1] + al[2] == 6 - F(10, n)
    q8, s8, q7 = tab(8, 4), tab(8, 6), tab(7, 4); assert q8 == [2268, F(1875, 2), 320, 81, 12, F(1, 2), 0]
    assert all(2 * c(n, k) * F(n - 1 - k, n - 1) ** 4 <= q8[k - 1] / 2401 for n in range(2, 9) for k in range(1, n))
    assert sum(q8[1:]) == 1351 < 2401 and q8[1] + q8[0] ** 2 / (8 * q8[1]) + sum(q8[3:]) < 1717 < 2401
    assert q7[0] + sum(q7[2:]) < 1179 < 6 ** 4 and all(sum(tab(n, 4)) - (tab(n, 4) + [0])[1] <= F(1179, 1296) * (n - 1) ** 4 for n in range(2, 8))
    b2, b3 = 7 ** 4 - q8[0] - sum(q8[2:]), 7 ** 6 - s8[0] - sum(s8[2:]); assert (b2, b3) == (F(-561, 2), F(60207, 2)) and (b2 / 24) ** 2 < 4 * F(19, 8) * b3 / 720
    report('the numbers in the proof of Proposition 8.5(i) for n <= 8', 58 + 7, 'EXACT')
    # ---- W > 0 in exact arithmetic (needed for n = 9, 10): intervals for cos(theta), bounds by Bernstein coefficients, Sturm's theorem in tau^2
    speeds = {n: [F((n - 1 - k) ** 2) for k in range(1, n)] for n in range(3, 10)}; speeds[10] = [F(x) for x in (64, 62, 36, 33, 16, 23, 4, 1, 0)]
    for n in range(3, 11):
        m = n - 1; Ts = _chebs(m); cc = [c(n, k) for k in range(n)]; v2 = [None] + speeds[n]; d2 = [F((m - k) ** 2) for k in range(n)]
        dl = [None] + [d2[k] * (2 - d2[k] / v2[k]) if d2[k] else F(0) for k in range(1, n)]; assert all(v2[k] >= d2[k] and dl[k] <= m * m for k in range(1, n))
        Fn, Pq = [F(1)], [F(m * m)]
        for k in range(1, n): Fn = padd(Fn, Ts[k], 2 * cc[k]); Pq = padd(Pq, Ts[k], 2 * cc[k] * v2[k])
        down = lambda x: F((x * 2 ** 20).__floor__(), 2 ** 20); todo = [(F(-1), F(0), 0), (F(0), F(1), 0)]; cells = depth = 0
        while todo:
            a, b, dep = todo.pop(); assert dep < 25, (n, a, b)
            neg = [F(0)] + [max(F(0), -min(_bernstein(Ts[k], a, b))) for k in range(1, n)]
            A = [max(F(0), down(min(_bernstein(Fn, a, b)))), down(min(_bernstein(Pq, a, b)))]
            A += [down(m ** (2 * i) - 2 * sum(cc[k] * v2[k] * dl[k] ** (i - 1) * neg[k] for k in range(1, n))) for i in range(2, 7)]
            ok = A[1] > 0 and A[6] >= 0                                     # P_i/m^(2i) is nondecreasing in i >= 2, so P_i >= 0 for i >= 6
            if ok and min(A) < 0:
                poly = [x / factorial(2 * i) for i, x in enumerate(A)]; poly = poly if poly[0] > 0 else poly[1:]
                ok = trim(poly)[-1] > 0 and _no_positive_root(poly)
            if ok: cells += 1; depth = max(depth, dep)
            else: h = (a + b) / 2; todo += [(a, h, dep + 1), (h, b, dep + 1)]
        assert n < 9 or cells == {9: 7, 10: 29}[n]
        report(f'W(tau, theta) > 0 for n = {n}, all tau > 0 and all theta: intervals for cos(theta), shortest length 2^-{depth}', cells, 'EXACT' + (', part of the proof' if n >= 9 else ''))
    # ---- n = 10 with v_k = m-k: the lower bound W is negative at theta = pi, tau^2 = 17/50 (upper bound with 30 terms; the rest is estimated by a geometric series)
    m, x = 9, F(17, 50); W10 = 1 + 2 * sum(c(10, k) * (-1) ** k for k in range(1, 10)) + x / 2 * (m * m + 2 * sum(c(10, k) * (m - k) ** 2 * (-1) ** k for k in range(1, 10)))
    W10 += sum(x ** i / factorial(2 * i) * (m ** (2 * i) - 2 * sum(c(10, k) * (m - k) ** (2 * i) for k in range(1, 10, 2))) for i in range(2, 31)) + 2 * x ** 31 * m ** 62 / factorial(62)
    assert W10 < -6; report(f'for n = 10 and v_k = m-k the bound W is negative: W < {float(W10):.3f} at theta = pi, tau^2 = 17/50', 1, 'EXACT')
    # ---- direct test: V* for random systems with bounded degrees, 6 <= n <= 10, with the functions u_k of Lemma 8.7
    mp.mp.dps = 20; best = mp.inf; cnt = 0
    for n in range(6, 11):
        m = n - 1; cf = [mp.mpf(n - k) / n for k in range(n)]; vk = [None] + [mp.mpf(x.numerator) for x in speeds[n]]
        for _ in range(30):
            a = mp.mpf(rng.uniform(-1, 1)); tau = mp.mpf(rng.uniform(.05, 6)) / m
            M = [None] + [middle(random_phi(m - k), vk[k], a, a + tau) if k < m else mp.mpf(2) for k in range(1, n)]
            for i in range(60 * n + 1):
                th = mp.pi * i / (60 * n); val = mp.cosh(m * tau) + mp.fsum(cf[k] * M[k] * mp.cos(k * th) for k in range(1, n))
                assert val > 0; best = min(best, val / tau ** 2); cnt += 1
    report('V* > 0 for random systems with deg g_k <= n-1-k, n = 6..10', cnt, f'smallest value of V*/tau^2: {mp.nstr(best, 3)}')


if __name__ == '__main__':
    parts = {'squares': squares, 'elementary': elementary, 'newton': newton, 'monotone': monotone, 'kernel': kernel, 'second': second, 'topology': topology, 'large': large, 'negative': negative, 'shifts': shifts, 'shiftexact': shiftexact, 'shiftode': shiftode, 'shiftproducts': shiftproducts, 'shiftkernel': shiftkernel, 'shifttopology': shifttopology, 'limits': limits, 'degrees': degrees, 'refined': refined}
    want = sys.argv[1:2] or ['all']
    if want == ['all']: want = list(parts)
    for w in want:
        t0 = time.time(); print(f'[{w}]', flush=True); parts[w](); print(f'[{w}] all checks passed, {time.time() - t0:.0f} s', flush=True)
