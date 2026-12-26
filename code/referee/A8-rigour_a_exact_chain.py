# Referee A8-rigour (a): the chain of notes/PROOF-all-n.md, end to end, in EXACT rational arithmetic (Fractions; no rounding).
# Independent code, nothing imported from the project.
#   E1  For rational X1=e^{y1} > X2=e^{y2} >= 1 all numbers cosh L_k, a_j are rational.  Checked: a_0 = 0, a_j > 0 (j=1..m),
#       the coefficient identity  c_k (cosh L_k - 1) = (1/n) sum_j a_j (n-k) prod_{i<j}((m-i)^2-k^2),  and 1 <= cosh L_0 < cosh mD.
#   E2  Coefficients of T_N in the squares, computed WITHOUT the note's formula (triangular elimination in t = sin^2(theta/2)),
#       for every integer lambda = j+1 >= 1 and every N >= 0 with j+N = m <= MMAX; compared with the closed formula of the note.
#   E3  Negative control for E2: lambda = 1/2 (outside the hypothesis lambda >= 1) must give negative coefficients.
#   E4  the same identity at the size n = 607: lambda = j+1, N = 606-j, T_N(theta) summed directly against sum kappa_i C_i^2 with the closed
#       formula (c)+(d); all kappa_i of the right sign.  NUMERICAL, 120 digits.  Usage of E4: ... E4 j
# Usage: python3 A8-rigour_a_exact_chain.py E1 | E2 | E3 | E4 j
import sys, time
from fractions import Fraction as F
from math import comb, factorial


def rf(a, s):
    r = F(1)
    for i in range(s):
        r *= a + i
    return r


def h(m, k, X):
    return sum(F(comb(m, b) * comb(m, b + k)) * X ** (2 * b + k - m) for b in range(m - k + 1))


def newton_coeffs(vals, nodes):
    """a_j = (-1)^j f[nodes_0..nodes_j]"""
    d = list(vals)
    out = [d[0]]
    for j in range(1, len(nodes)):
        d = [(d[i + 1] - d[i]) / (nodes[i + j] - nodes[i]) for i in range(len(d) - 1)]
        out.append((-1) ** j * d[0])
    return out


def E1():
    pairs = [(F(1001, 1000), F(1)), (F(2), F(1)), (F(50), F(1)), (F(10**6 + 1, 10**6), F(1)),
             (F(3, 2), F(7, 5)), (F(10**6 + 1, 10**6) * F(6, 5), F(6, 5)), (F(5), F(3)), (F(301, 100), F(3)),
             (F(40), F(39)), (F(1000), F(999)), (F(10**5), F(3)), (F(200), F(199))]
    tot = 0
    t0 = time.time()
    for n in list(range(2, 15)) + [18, 22, 27, 33]:
        m = n - 1
        nodes = [F((m - i) ** 2) for i in range(m + 1)]
        for X1, X2 in pairs:
            ph, ch = [], []
            for k in range(m + 1):
                R = h(m, k, X1) / h(m, k, X2)
                ch.append((R + 1 / R) / 2)
                ph.append((R - 1) ** 2 / (2 * R))
            a = newton_coeffs([ph[m - i] for i in range(m + 1)], nodes)
            assert a[0] == 0, (n, X1, X2)
            assert all(x > 0 for x in a[1:]), ("SIGN", n, X1, X2, [j for j, x in enumerate(a) if x <= 0])
            for k in range(m + 1):
                s = F(0)
                for j in range(m + 1):
                    p = 1
                    for i in range(j):
                        p *= (m - i) ** 2 - k * k
                    s += a[j] * p
                assert s * F(n - k, n) == F(n - k, n) * ph[k]
            q = (X1 / X2) ** m
            assert 1 <= ch[0] < (q + 1 / q) / 2
            tot += m
    print(f"E1 EXACT: {tot} Newton coefficients a_1..a_m, n in 2..33, {len(pairs)} pairs (y2 = 0 and D ~ 1e-6 included): "
          f"all > 0, a_0 = 0, identity exact, 1 <= cosh L_0 < cosh mD   [{time.time()-t0:.1f}s]")


def polymul(p, q):
    r = [F(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                r[i + j] += a * b
    return r


def cos_k_poly(K):
    """cos(k theta) as polynomials in t = sin^2(theta/2):  cos theta = 1-2t, Chebyshev recurrence"""
    P = [[F(1)], [F(1), F(-2)]]
    for k in range(2, K + 1):
        q = polymul([F(2), F(-4)], P[k - 1])
        for i, c in enumerate(P[k - 2]):
            q[i] -= c
        P.append(q)
    return P


def gegen_sq(mu, N):
    """[C_i^mu(x)/C_i^mu(1)]^2 as polynomials in t = 1-x^2, i = 0..N, from the three-term recurrence of C_i^mu."""
    C = [[F(1)], [F(0), 2 * mu]]
    for i in range(2, N + 1):
        a = [F(0)] + [2 * (i + mu - 1) * c for c in C[i - 1]]
        for l, c in enumerate(C[i - 2]):
            a[l] -= (i + 2 * mu - 2) * c
        C.append([c / i for c in a])
    out = []
    for i in range(N + 1):
        one = sum(C[i])
        sq = polymul(C[i], C[i])          # even polynomial in x
        assert all(sq[l] == 0 for l in range(1, len(sq), 2))
        res = [F(0)] * (i + 1)
        for l in range(0, len(sq), 2):    # x^2 = 1-t
            e = l // 2
            for s in range(e + 1):
                res[s] += sq[l] * comb(e, s) * (-1) ** s
        out.append([c / one ** 2 for c in res])
    return out


def T_poly(lam, N, cosP):
    p = [F(0)] * (N + 1)
    for k in range(N + 1):
        w = rf(lam + 1, N - k) / factorial(N - k) * rf(lam, N + k) / factorial(N + k) * (1 if k == 0 else 2)
        for i, c in enumerate(cosP[k]):
            p[i] += w * c
    return p


def kappas(lam, N, cosP, sq):
    p = T_poly(lam, N, cosP)
    kap = [None] * (N + 1)
    for i in range(N, -1, -1):
        kap[i] = p[i] / sq[i][i]
        for l in range(i + 1):
            p[l] -= kap[i] * sq[i][l]
    assert all(c == 0 for c in p)
    return kap


def kappa_note(lam, N, i):
    """closed formula (c)+(d) of the note (lam > 1, N >= 1)"""
    M = N - i
    q = lambda s: rf(lam + 1, s) / factorial(s)
    if M == 0:
        Phi = F(1)
    elif M == 1:
        return F(0)
    else:
        Psi = sum(rf(F(-M), s) * rf(F(2 - M), s) * rf(F(i + 1), s) * rf(lam / 2 + 1 + i, s)
                  / (rf(lam + 2 * i + 2, s) * rf(F(3, 2) - M, s) * rf((3 - lam) / 2 - M, s) * factorial(s)) for s in range(M - 1))
        Phi = rf((lam - 1) / 2, M) * rf(F(-1, 2), M) / (rf(lam + F(1, 2) + i, M) * rf((lam + 1) / 2 + i, M)) * Psi
    pre = rf(lam, N) * (lam + N) / (lam * factorial(N))
    pre *= (-1) ** i * rf(F(-N), i) * rf(N + lam, i) * rf(lam / 2 + 1, i) / (factorial(i) * rf(lam + 1 + i, i) * rf((lam + 1) / 2, i))
    pre *= rf(lam + F(1, 2) + i, M) / rf(F(1, 2), N)
    return pre * factorial(i) * (q(i) - q(N - 1)) * Phi


def E2(MMAX=20):
    t0 = time.time()
    cosP = cos_k_poly(MMAX)
    cnt = 0
    zero_ok = 0
    for j in range(0, MMAX + 1):
        lam = F(j + 1)
        sq = gegen_sq((lam + 1) / 2, max(1, MMAX - j))
        for N in range(0, MMAX - j + 1):
            kap = kappas(lam, N, cosP, sq)
            if N == 0:
                assert kap == [1]
            else:
                assert kap[N] > 0 and kap[N - 1] == 0
                if lam == 1:
                    assert all(x == 0 for x in kap[:N])
                else:
                    assert all(x > 0 for x in kap[:max(N - 1, 0)])
                    assert all(kap[i] == kappa_note(lam, N, i) for i in range(N + 1)), (lam, N)
                zero_ok += 1
            cnt += N + 1
    print(f"E2 EXACT: every integer lambda=j+1>=1 and N>=0 with j+N<={MMAX}: {cnt} coefficients by elimination; N=0 gives T=1; "
          f"kappa_N>0, kappa_(N-1)=0, kappa_i>0 for i<=N-2 when lambda>=2 (all zero when lambda=1); closed formula agrees   [{time.time()-t0:.1f}s]")


def E3():
    cosP = cos_k_poly(8)
    for lam in (F(1, 2), F(9, 10)):
        sq = gegen_sq((lam + 1) / 2, 8)
        for N in (2, 3, 5, 8):
            kap = kappas(lam, N, cosP, sq)
            T = T_poly(lam, N, cosP)
            mn = min(sum(c * F(i, 400) ** l for l, c in enumerate(T)) for i in range(401))
            print(f"E3 control lambda={lam}, N={N}: signs of kappa_0..kappa_N:", "".join("+" if x > 0 else "-" if x < 0 else "0" for x in kap),
                  f"  min of T_N on a grid of 401 rational t: {float(mn):.4g}")


def E4(j, m=606):
    import mpmath as mp
    mp.mp.dps = 120
    t0 = time.time()
    lam, N = mp.mpf(j + 1), m - j
    # weights of T_N
    a = [mp.mpf(1)]; b = [mp.mpf(1)]
    for s in range(1, 2 * N + 1):
        a.append(a[-1] * (lam + s) / s); b.append(b[-1] * (lam + s - 1) / s)
    q = a                                                       # q_i = (lam+1)_i/i!
    lnrf = lambda x, s: mp.loggamma(x + s) - mp.loggamma(x)
    kap = []
    for i in range(N + 1):
        M = N - i
        if M == 1:
            kap.append(mp.mpf(0)); continue
        if M == 0:
            Phi = mp.mpf(1)
        else:
            term, Psi = mp.mpf(1), mp.mpf(1)
            for s in range(1, M - 1):
                u = s - 1
                term *= (u - M) * (u + 2 - M) * (u + i + 1) * (lam / 2 + 1 + i + u) / ((lam + 2 * i + 2 + u) * (mp.mpf(3) / 2 - M + u) * ((3 - lam) / 2 - M + u) * s)
                assert term > 0
                Psi += term
            Phi = -mp.exp(lnrf((lam - 1) / 2, M) + lnrf(mp.mpf(1) / 2, M - 1) - lnrf(lam + mp.mpf(1) / 2 + i, M) - lnrf((lam + 1) / 2 + i, M)) / 2 * Psi
        lg = (lnrf(lam, N) + mp.log(lam + N) - mp.log(lam) - mp.loggamma(N + 1)
              + mp.loggamma(N + 1) - mp.loggamma(N - i + 1) + lnrf(N + lam, i) + lnrf(lam / 2 + 1, i) - lnrf(lam + 1 + i, i) - lnrf((lam + 1) / 2, i)
              + lnrf(lam + mp.mpf(1) / 2 + i, M) - lnrf(mp.mpf(1) / 2, N))
        kap.append(mp.exp(lg) * (q[i] - q[N - 1]) * Phi)
    good = kap[N] > 0 and all(x > 0 for x in kap[:N - 1])
    mu = (lam + 1) / 2
    worst = mp.mpf(0); mn = mp.mpf(9)
    for th in (mp.mpf('0.01'), mp.mpf('1.3'), 2 * mp.pi / 607, mp.mpf('3.1')):
        T = a[N] * b[N] + 2 * mp.fsum(a[N - k] * b[N + k] * mp.cos(k * th) for k in range(1, N + 1))
        x = mp.cos(th / 2)
        c0, c1, o0, o1 = mp.mpf(1), 2 * mu * x, mp.mpf(1), 2 * mu
        S = kap[0] + (kap[1] * x * x if N >= 1 else 0)
        for i in range(2, N + 1):
            c0, c1 = c1, (2 * (i + mu - 1) * x * c1 - (i + 2 * mu - 2) * c0) / i
            o0, o1 = o1, (2 * (i + mu - 1) * o1 - (i + 2 * mu - 2) * o0) / i
            S += kap[i] * (c1 / o1) ** 2
        worst = max(worst, abs(T / S - 1)); mn = min(mn, T / (a[N] * b[N]))
    print(f"E4 m=606, j={j} (lambda={j+1}, N={N}): signs of kappa as claimed: {good}; T_N = sum of squares at 4 angles: max relative defect {mp.nstr(worst,3)}; min T/T_mean = {mp.nstr(mn,4)}   [{time.time()-t0:.0f}s]")


if __name__ == "__main__":
    if sys.argv[1:2] == ["E4"]:
        E4(int(sys.argv[2])); sys.exit()
    for w in (sys.argv[1:] or ["E1", "E2", "E3"]):
        globals()[w]()
