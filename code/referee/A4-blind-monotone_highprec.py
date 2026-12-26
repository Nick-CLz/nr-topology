#!/usr/bin/env python3
"""A4-blind-monotone, script 3: high-precision checks (400 to 1600 digits) of the analytic steps.

Closed form used (exactly verified in script 2):
    H(y,k) = sinh(y)^m e^{-ky} p(coth y - 1, k),  p(t,k) = sum_i (m+i)!/(2^i i!(m-i)!) (k+i+1)_{m-i} t^i,
    M(y,nu) = d/dy log(e^{-ky}p) = -k - t(t+2) p_t/p,  k = sqrt(nu).
Parts:
  taylor SEED    signs (-1)^j d^j M/dnu^j > 0 for j = 1..40, m <= 40, random (y,nu)
  integral       M_1, M_2, M_3 against the integrals over (y, infinity) that the proof uses
  nodes SEED     (-1)^j L[x_0..x_j] > 0 and (-1)^j phi[x_0..x_j] > 0 at random REAL nodes in [0,m^2]
  definition     (**) straight from the definition of h_k with irrational y (600 digits)
  ends           L(m^2)=0, continuity at nu=0, limit y2 -> 0, unboundedness of L' at nu=0
"""
import sys
import time
import random
from math import comb, factorial
from mpmath import mp, mpf


def pcoef(m, t):
    """coefficients (in k) of p(t,k) and of t(t+2)p_t(t,k)."""
    P = [mpf(0)] * (m + 1)
    Q = [mpf(0)] * (m + 1)
    q = [mpf(1)]
    ti = [mpf(1)]
    for i in range(m):
        ti.append(ti[-1] * t)
    for i in range(m, -1, -1):
        a = mpf(factorial(m + i)) / (2 ** i * factorial(i) * factorial(m - i))
        for r, c in enumerate(q):
            P[r] += a * ti[i] * c
            if i:
                Q[r] += a * i * ti[i] * (t + 2) * c
        if i:  # multiply q by (k+i)
            q = [(q[r] * i if r < len(q) else 0) + (q[r - 1] if r else 0) for r in range(len(q) + 1)]
    return P, Q


def ser_mul(a, b, J):
    r = [mpf(0)] * (J + 1)
    for i in range(J + 1):
        ai = a[i]
        if ai:
            for j in range(J + 1 - i):
                r[i + j] += ai * b[j]
    return r


def ser_horner(co, x, J):
    r = [mpf(0)] * (J + 1)
    for c in reversed(co):
        r = ser_mul(r, x, J)
        r[0] += c
    return r


def ser_div(a, b, J):
    r = []
    for i in range(J + 1):
        s = a[i]
        for j in range(i):
            s -= r[j] * b[i - j]
        r.append(s / b[0])
    return r


def M_taylor(m, y, nu0, J):
    """Taylor coefficients in s of M(y, nu0 (1+s)), so all of them have comparable size."""
    t = mp.coth(y) - 1
    P, Q = pcoef(m, t)
    k0 = mp.sqrt(nu0)
    ks = [k0 * mp.binomial(mpf(1) / 2, j) for j in range(J + 1)]
    pp = ser_horner(P, ks, J)
    qq = ser_horner(Q, ks, J)
    d = ser_div(qq, pp, J)
    return [-ks[j] - d[j] for j in range(J + 1)]


def logH(m, y, k):
    if y == 0:
        r = mpf(1)
        for s in range(1, 2 * m, 2):
            r *= s
        return mp.log(r)
    t = mp.coth(y) - 1
    P, _ = pcoef(m, t)
    return m * mp.log(mp.sinh(y)) - k * y + mp.log(mp.polyval(P[::-1], k))


def divdiff(xs, fs):
    """returns f[x0..xj] for all j"""
    c = list(fs)
    n = len(xs)
    out = [c[0]]
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            c[i] = (c[i] - c[i - 1]) / (xs[i] - xs[i - j])
        out.append(c[j])
    return out


def part_taylor(seed):
    t0 = time.time()
    rng = random.Random(seed)
    tot = 0
    bad = []
    cases = 0
    agree = mpf(10) ** 6
    J = 40
    while time.time() - t0 < 42:
        m = rng.choice([1, 2, 3, 5, 8, 13, 20, 30, 40])
        y = mpf(10) ** mpf(rng.uniform(-6, 2))
        nu0 = mpf(m * m) * mpf(10) ** mpf(rng.uniform(-6, 1))
        mp.dps = 500
        c = M_taylor(m, y, nu0, J)
        mp.dps = 800
        c2 = M_taylor(m, y, nu0, J)
        cases += 1
        for j in range(1, J + 1):
            tot += 1
            v = (-1) ** j * c2[j]
            if not v > 0:
                bad.append((m, mp.nstr(y, 8), mp.nstr(nu0, 8), j, mp.nstr(v, 5)))
            if c[j] != c2[j]:
                agree = min(agree, -mp.log10(abs(c[j] - c2[j]) / abs(c2[j])))
    print(f"[taylor seed {seed}] {cases} random (m,y,nu), {tot} derivative signs, violations: {len(bad)}; "
          f"the 500- and 800-digit values agree to at least {mp.nstr(agree, 4)} digits; {time.time() - t0:.1f}s")
    for b in bad[:10]:
        print("   VIOLATION", b)


def part_integral():
    t0 = time.time()
    mp.dps = 40
    worst = mpf(0)
    n = 0
    for m, y, nu in ((1, '0.3', '0.5'), (2, '0.05', '3'), (4, '1.1', '0.01'), (7, '0.4', '20'), (12, '0.7', '100'), (20, '0.2', '7')):
        y, nu = mpf(y), mpf(nu)
        k = mp.sqrt(nu)

        def w(s):
            t = mp.coth(s) - 1
            P, _ = pcoef(m, t)
            return mp.exp(-k * s) * mp.polyval(P[::-1], k)

        def Mj(s):
            c = M_taylor(m, s, nu, 3)
            return [c[j] * factorial(j) / nu ** j for j in range(4)]
        w0 = w(y)
        X = y + mpf(50) / k
        br = [y, y * 1.5, y * 2.5, y * 5, y * 10, y * 10 + 1 / k, y * 10 + 4 / k, y * 10 + 12 / k, y * 10 + 25 / k, y * 10 + X]
        I1 = mp.quad(lambda s: (w(s) / w0) ** 2, br)
        I2 = mp.quad(lambda s: (w(s) / w0) ** 2 * 2 * Mj(s)[1] ** 2, br)
        I3 = mp.quad(lambda s: (lambda z: (w(s) / w0) ** 2 * 6 * z[1] * z[2])(Mj(s)), br)
        ex = Mj(y)
        errs = [abs(ex[1] + I1) / abs(ex[1]), abs(ex[2] - I2) / abs(ex[2]), abs(ex[3] - I3) / abs(ex[3])]
        worst = max([worst] + errs)
        n += 1
        # boundary term w^2 M_j at large s
        far = [mp.nstr((w(y + 40 / k) / w0) ** 2 * Mj(y + 40 / k)[j], 3) for j in (1, 2, 3)]
        print(f"   m={m} y={mp.nstr(y, 4)} nu={mp.nstr(nu, 4)}: M1={mp.nstr(ex[1], 12)} M2={mp.nstr(ex[2], 12)} M3={mp.nstr(ex[3], 12)}; "
              f"rel. errors {[mp.nstr(e, 2) for e in errs]}; w^2 M_j at y+40/k: {far}")
    print(f"[integral] {n} cases, worst relative difference {mp.nstr(worst, 3)}  ({time.time() - t0:.1f}s)")


def part_nodes(seed):
    t0 = time.time()
    rng = random.Random(seed)
    tot = 0
    bad = 0
    cases = 0
    margin = mpf(1)
    while time.time() - t0 < 42:
        mp.dps = 1600
        m = rng.choice([1, 2, 3, 4, 6, 9, 14, 20, 30, 40])
        J = rng.randint(2, 30)
        y2 = mpf(0) if rng.random() < 0.3 else mpf(10) ** mpf(rng.uniform(-4, 1))
        y1 = y2 + mpf(10) ** mpf(rng.uniform(-6, 1.5))
        # REAL nodes: some random, some clustered, always including 0 and m^2 with probability 1/2 each
        xs = set()
        if rng.random() < 0.5:
            xs.add(mpf(0))
        if rng.random() < 0.5:
            xs.add(mpf(m * m))
        while len(xs) <= J:
            z = rng.random()
            if z < 0.6:
                xs.add(mpf(rng.random()) * m * m)
            elif z < 0.8:
                xs.add(mpf(10) ** mpf(rng.uniform(-8, 0)) * m * m)
            else:
                xs.add(mpf(m * m) * (1 - mpf(10) ** mpf(rng.uniform(-6, 0))))
        xs = sorted(xs, reverse=True)
        if rng.random() < 0.5:
            rng.shuffle(xs)
        P1 = pcoef(m, mp.coth(y1) - 1)[0]
        P2 = pcoef(m, mp.coth(y2) - 1)[0] if y2 else None
        ls = m * mp.log(mp.sinh(y1)) - (m * mp.log(mp.sinh(y2)) if y2 else logH(m, 0, 0))
        L = []
        for x in xs:
            k = mp.sqrt(x)
            v = ls - k * (y1 - y2) + mp.log(mp.polyval(P1[::-1], k))
            if y2:
                v -= mp.log(mp.polyval(P2[::-1], k))
            L.append(v)
        phi = [2 * mp.sinh(v / 2) ** 2 for v in L]
        dL, dp = divdiff(xs, L), divdiff(xs, phi)
        cases += 1
        for j in range(1, len(xs)):
            for d, f, nm in ((dL, L, 'L'), (dp, phi, 'phi')):
                v = (-1) ** j * d[j]
                tot += 1
                if j == len(xs) - 1:  # margin for the highest order only (cost)
                    den = mpf(0)
                    for i in range(j + 1):
                        q = mpf(1)
                        for l in range(j + 1):
                            if l != i:
                                q *= abs(xs[i] - xs[l])
                        den += abs(f[i]) / q
                    margin = min(margin, abs(v) / den)
                if not v > 0:
                    bad += 1
                    print("   VIOLATION", nm, m, mp.nstr(y1, 6), mp.nstr(y2, 6), j, mp.nstr(v, 5))
    print(f"[nodes seed {seed}] {cases} random node sets in [0,m^2] (real nodes, up to 31), {tot} signs, violations: {bad}; "
          f"smallest margin at top order {mp.nstr(margin, 3)} (working precision 1600 digits); {time.time() - t0:.1f}s")


def part_definition():
    t0 = time.time()
    mp.dps = 600
    tot = 0
    bad = 0
    margin = mpf(1)
    pairs = 0
    for m in list(range(1, 11)) + [15, 20, 25, 30, 40]:
        for y2 in (mpf(0), mpf(1) / 1000, mp.log(2) / 3, mp.pi / 4, mpf(3), mpf(25)):
            for D in (mpf(10) ** -8, mpf(1) / 100, mp.sqrt(2) / 10, mpf(1), mpf(20), mpf(300)):
                y1 = y2 + D
                if y2 == 0 and D < mpf(1) / 100 and m > 25:
                    continue  # more than 600 digits needed here; done exactly in script 1
                pairs += 1
                v = []
                for k in range(m, -1, -1):
                    a = sum(comb(m, i) * comb(m, i + k) * mp.exp((m - k - 2 * i) * y1) for i in range(m - k + 1))
                    b = sum(comb(m, i) * comb(m, i + k) * mp.exp((m - k - 2 * i) * y2) for i in range(m - k + 1))
                    v.append((a - b) ** 2 / (2 * a * b))
                nodes = [mpf((m - i) ** 2) for i in range(m + 1)]
                d = divdiff(nodes, v)
                for j in range(1, m + 1):
                    tot += 1
                    s = (-1) ** j * d[j]
                    den = mpf(0)  # sum of the absolute Lagrange terms: margin = 10^-(digits cancelled)
                    for i in range(j + 1):
                        q = 1
                        for l in range(j + 1):
                            if l != i:
                                q *= abs((m - i) ** 2 - (m - l) ** 2)
                        den += v[i] / q
                    margin = min(margin, abs(s) / den)
                    if not s > 0:
                        bad += 1
                        print("   VIOLATION", m, mp.nstr(y1, 6), mp.nstr(y2, 6), j, mp.nstr(s, 5))
    print(f"[definition] {pairs} pairs with irrational y, 600 digits, {tot} signs, violations: {bad}; "
          f"smallest margin |difference|/sum|Lagrange terms| = {mp.nstr(margin, 3)}; {time.time() - t0:.1f}s")


def part_ends():
    mp.dps = 400
    w1 = w2 = mpf(0)
    for m in (1, 2, 5, 13, 40):
        for y1, y2 in (('0.7', '0'), ('2.5', '0.3'), ('9', '8.5')):
            y1, y2 = mpf(y1), mpf(y2)
            w1 = max(w1, abs(logH(m, y1, mpf(m)) - logH(m, y2, mpf(m))))
            for k in range(m + 1):  # L(k^2) against the definition
                a = sum(comb(m, i) * comb(m, i + k) * mp.exp((m - k - 2 * i) * y1) for i in range(m - k + 1))
                b = sum(comb(m, i) * comb(m, i + k) * mp.exp((m - k - 2 * i) * y2) for i in range(m - k + 1))
                w2 = max(w2, abs(logH(m, y1, mpf(k)) - logH(m, y2, mpf(k)) - mp.log(a / b)))
    print(f"[ends] max |L(m^2)| = {mp.nstr(w1, 3)};  max |L(k^2) - L_k| = {mp.nstr(w2, 3)}  (400 digits)")
    m, y1 = 6, mpf(1)
    print("       y2 -> 0 (m=6, k=2): log H(y2,k) - log (2m-1)!! =",
          [mp.nstr(logH(m, mpf(10) ** -e, mpf(2)) - logH(m, 0, 0), 5) for e in (1, 2, 4, 8)])
    L = lambda nu: logH(m, y1, mp.sqrt(nu)) - logH(m, mpf(1) / 3, mp.sqrt(nu))
    print("       nu -> 0 (m=6, y1=1, y2=1/3): L(0) - L(nu) =",
          [mp.nstr(L(mpf(0)) - L(mpf(10) ** -e), 6) for e in (2, 4, 8, 16, 32)])
    print("       so L is continuous at nu=0; the quotient (L(0)-L(nu))/sqrt(nu) =",
          [mp.nstr((L(mpf(0)) - L(mpf(10) ** -e)) / mpf(10) ** (-e / mpf(2)), 8) for e in (2, 4, 8, 16, 32)])


if __name__ == "__main__":
    part = sys.argv[1] if len(sys.argv) > 1 else "ends"
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    if part == "taylor":
        part_taylor(seed)
    elif part == "integral":
        part_integral()
    elif part == "nodes":
        part_nodes(seed)
    elif part == "definition":
        part_definition()
    elif part == "ends":
        part_ends()
    else:
        raise SystemExit("unknown part")
