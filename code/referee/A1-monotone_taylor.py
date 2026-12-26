# Referee A1-monotone: signs of ALL derivatives d_nu^j of L(nu) = log u(y1;sqrt nu) - log u(y2;sqrt nu) and of
# phi = cosh(L) - 1 at INTERIOR points nu_0 of (0,m^2] (not only at nu = m^2).   Independent code.
# Usage: python3 A1-monotone_taylor.py mp  m1,m2,...  [J] [dps]     NUMERICAL (default J = 40 derivatives, 320 digits)
#        python3 A1-monotone_taylor.py exact m1,m2,... [J]          EXACT rational arithmetic at rational kappa_0, e^{y} rational
#        python3 A1-monotone_taylor.py control                      NEGATIVE CONTROL: derivatives in kappa instead of nu = kappa^2 must show wrong signs
#        python3 A1-monotone_taylor.py beyond                       what happens for nu > m^2 and for a SINGLE y (title of Step 1)
# Method: (kappa+1)_m u(y;kappa) e^{-(m-kappa)y} = sum_b C(m,b)(-1)^b x^b (kappa-m)_b (kappa+b+1)_{m-b} =: P(x;kappa), x = e^{-2y},
# a polynomial in kappa; the factor (kappa+1)_m cancels in L:  L = (m-kappa)(y1-y2) + log P(x1;kappa) - log P(x2;kappa).
# Everything is expanded in t = nu - nu_0 with kappa = sqrt(nu_0 + t) as a truncated power series.
# PRECISION: for small y the scaled coefficients of order j > m are as small as about y1^(2m) (1e-354 for m = 59, y1 = 0.001), so the
# number of digits must grow with m: use dps >= 6*m + 250.
import sys, time
from fractions import Fraction as Fr
from math import comb
from mpmath import mp, mpf

t0 = time.time()


def smul(a, b, J):
    r = [0] * (J + 1)
    for i, u in enumerate(a):
        if u:
            for k in range(J + 1 - i):
                r[i + k] += u * b[k]
    return r


def slog(a, J, log0):
    """log of a series with a[0] > 0: l' a = a'"""
    l = [log0] + [0] * J
    for i in range(1, J + 1):
        s = i * a[i]
        for k in range(1, i):
            s -= k * l[k] * a[i - k]
        l[i] = s / (i * a[0])
    return l


def sexp(a, J, e0):
    """exp of a series: e' = a' e"""
    e = [e0] + [0] * J
    for i in range(1, J + 1):
        s = 0
        for k in range(1, i + 1):
            s += k * a[k] * e[i - k]
        e[i] = s / i
    return e


def kappa_series(k0, J):
    """sqrt(k0^2 + t) = sum_i binom(1/2,i) k0^{1-2i} t^i"""
    r = [k0]
    for i in range(1, J + 1):
        r.append(r[-1] * (3 - 2 * i) / (2 * i * k0 * k0))
    return r


def basis(m, ks, J, one):
    """T_b = (kappa-m)_b (kappa+b+1)_{m-b} as series in t, b = 0..m"""
    def shift(c):
        s = ks[:]
        s[0] = s[0] + c
        return s
    pre = [[one] + [0] * J]
    for b in range(m):
        pre.append(smul(shift(b - m), pre[-1], J))
    suf = [[one] + [0] * J]
    for b in range(m - 1, -1, -1):
        suf.append(smul(shift(b + 1), suf[-1], J))
    suf = suf[::-1]          # suf[b] = prod_{i=b+1}^{m} (kappa+i) = (kappa+b+1)_{m-b}
    return [smul(pre[b], suf[b], J) for b in range(m + 1)]


def Pser(m, T, x, J):
    r = [0] * (J + 1)
    p = x * 0 + 1
    for b in range(m + 1):
        w = p * comb(m, b) * (-1)**b
        for i in range(J + 1):
            r[i] += w * T[b][i]
        p = p * x
    return r


if sys.argv[1] == 'mp':
    ms = [int(v) for v in sys.argv[2].split(',')]
    J = int(sys.argv[3]) if len(sys.argv) > 3 else 40
    mp.dps = int(sys.argv[4]) if len(sys.argv) > 4 else 320
    # pairs (y1, y2), y2 = 0 and nearly equal / very different / very large values included
    pairs = [('1', '0'), ('0.001', '0'), ('0.3', '0.1'), ('0.050001', '0.05'), ('1', '0.999'), ('3', '1'), ('8', '0'), ('2', '1.9'),
             ('5', '0.01'), ('12', '11'), ('20', '6'), ('0.7', '0.69')]
    fr = ['1e-8', '0.0005', '0.01', '0.04', '0.1', '0.2', '0.35', '0.5', '0.65', '0.8', '0.9', '0.97', '0.9999', '1']
    tot = bad = 0
    small = None
    for m in ms:
        mworst = None
        for f in fr:
            nu0 = mpf(f) * m * m
            k0 = mp.sqrt(nu0)
            ks = kappa_series(k0, J)
            T = basis(m, ks, J, mpf(1))
            ys = sorted(set(v for p in pairs for v in p), key=mpf)
            lg = {}
            for v in ys:
                y = mpf(v)
                s = Pser(m, T, mp.exp(-2 * y), J)
                assert s[0] > 0          # u > 0
                l = slog(s, J, mp.log(s[0]))
                l = [l[i] - ks[i] * y for i in range(J + 1)]
                l[0] += m * y
                lg[v] = l
            for (a, b) in pairs:
                L = [lg[a][i] - lg[b][i] for i in range(J + 1)]
                if f == '1':
                    assert abs(L[0]) < mpf(10)**(-mp.dps + 40)   # L(m^2) = 0
                    L[0] = mpf(0)
                else:
                    assert L[0] > 0
                ep = sexp(L, J, mp.exp(L[0]))
                em = sexp([-v for v in L], J, mp.exp(-L[0]))
                ph = [(ep[i] + em[i]) / 2 for i in range(J + 1)]
                ph[0] -= 1
                # signs of (-1)^j L^{(j)}, j >= 1, and (-1)^j phi^{(j)}, j >= 0
                for j in range(1, J + 1):
                    v = (-1)**j * L[j] * nu0**j
                    tot += 1
                    if v <= 0:
                        bad += 1
                        print("  BAD L", m, f, a, b, j, mp.nstr(v, 5))
                    r = v / (-L[1] * nu0)
                    if mworst is None or r < mworst[0]:
                        mworst = (r, 'L', f, a, b, j)
                    w = (-1)**j * ph[j] * nu0**j
                    tot += 1
                    if w < 0 or (w == 0 and not (f == '1' and j == 1)):
                        # at nu = m^2: phi = L^2/2 + ... vanishes to second order, so phi' = 0 there
                        if not (f == '1' and j == 1 and abs(w) < mpf(10)**(-mp.dps + 60)):
                            bad += 1
                            print("  BAD phi", m, f, a, b, j, mp.nstr(w, 5))
                    if not (f == '1' and j == 1):
                        r = w / max(abs(ph[1]) * nu0, abs(ph[2]) * nu0**2)
                        if r < mworst[0]:
                            mworst = (r, 'phi', f, a, b, j)
        small = mworst if small is None or mworst[0] < small[0] else small
        print("m=%2d J=%d dps=%d: smallest scaled |coefficient| ratio %s at %s" % (m, J, mp.dps, mp.nstr(mworst[0], 4), mworst[1:]))
    print("NUMERICAL: %d signs (derivatives 1..%d of L and of phi, %d interior nu_0 per m, %d pairs), wrong signs: %d; time %.1f s"
          % (tot, J, len(fr), len(pairs), bad, time.time() - t0))

if sys.argv[1] == 'exact':
    ms = [int(v) for v in sys.argv[2].split(',')]
    J = int(sys.argv[3]) if len(sys.argv) > 3 else 14

    def log_bounds(r, terms=400):
        """rational lo <= log r <= hi for rational r > 1:  log r = 2 atanh(z), z = (r-1)/(r+1)"""
        z = (r - 1) / (r + 1)
        s = Fr(0)
        p = z
        for i in range(terms):
            s += p / (2 * i + 1)
            p *= z * z
        rest = p / ((2 * terms + 1) * (1 - z * z))
        lo, hi = 2 * s, 2 * (s + rest)
        # round outwards to 400 decimals to keep numbers small
        D = 10**400
        return Fr(lo.numerator * D // lo.denominator, D), Fr(-((-hi.numerator * D) // hi.denominator), D)
    # e^{y1} > e^{y2} >= 1 rational
    pairs = [(Fr(2), Fr(1)), (Fr(11, 10), Fr(1)), (Fr(3), Fr(2)), (Fr(101, 100), Fr(1)), (Fr(21, 10), Fr(2)), (Fr(10), Fr(1)), (Fr(50), Fr(40)), (Fr(6, 5), Fr(23, 20))]
    tot = 0
    mn = None
    for m in ms:
        for num in (Fr(1, 50), Fr(1, 7), Fr(1, 3), Fr(1, 2), Fr(2, 3), Fr(9, 10), Fr(1)):
            k0 = num * m
            ks = kappa_series(k0, J)
            T = basis(m, ks, J, Fr(1))
            memo = {}
            for (p, q) in pairs:
                for X in (p, q):
                    if X not in memo:
                        memo[X] = slog(Pser(m, T, 1 / X**2, J), J, Fr(0))
                lo, hi = log_bounds(p / q)
                assert 0 < lo <= hi and hi - lo < Fr(1, 10**30)
                for j in range(1, J + 1):
                    rat = memo[p][j] - memo[q][j]
                    # L_j = rat - ks[j]*D with D in [lo,hi]
                    vals = [(-1)**j * (rat - ks[j] * d) for d in (lo, hi)]
                    assert min(vals) > 0, (m, num, p, q, j)
                    r = float(min(vals) * k0**(2 * j))
                    tot += 1
                    if mn is None or r < mn[0]:
                        mn = (r, m, str(num), str(p), str(q), j)
    print("EXACT: (-1)^j L^{(j)}(nu_0) > 0 certified with rational arithmetic for", tot, "cases (m, kappa_0, pair, j <= %d), m in %s; smallest scaled value %.3e at %s; time %.1f s"
          % (J, ms, mn[0], mn[1:], time.time() - t0))

if sys.argv[1] == 'beyond':
    # (i) L < 0 for nu > m^2, so L itself is not completely monotone on (0,oo), only on (0,m^2]
    # (ii) for a SINGLE y the statement 'log h_k is a completely monotone function of k^2' (title of Step 1) is false: y = 0
    from math import comb as C
    for m in (2, 3, 6):
        L = [mp.log(C(2 * m, m - k)) for k in range(m + 1)]
        s1 = (L[1] - L[0]) / 1
        s2 = (L[2] - L[1]) / 3
        dd = (s2 - s1) / 4
        print("m=%d, y=0: log h_k = %s; second divided difference at k^2 = 0,1,4: %s (complete monotonicity would need >= 0)"
              % (m, [mp.nstr(v, 6) for v in L], mp.nstr(dd, 6)))
        assert dd < 0
    mp.dps = 60
    m = 4
    for f in ('0.5', '0.99', '1.01', '2'):
        k = mp.sqrt(mpf(f)) * m
        T = basis(m, [k], 0, mpf(1))
        v = [mp.log(Pser(m, T, mp.exp(-2 * mpf(y)), 0)[0]) + (m - k) * mpf(y) for y in ('1', '0.2')]
        print("m=4, nu/m^2=%s: L(1, 0.2) = %s" % (f, mp.nstr(v[0] - v[1], 8)))

if sys.argv[1] == 'control':
    mp.dps = 200
    J = 8
    for m in (2, 5, 12, 30):
        for f in ('0.05', '0.5', '0.95'):
            k0 = mpf(f) * m
            for name, ks in (('nu', kappa_series(k0, J)), ('kappa', [k0, mpf(1)] + [mpf(0)] * (J - 1))):
                T = basis(m, ks, J, mpf(1))
                l = []
                for y in (mpf('0.9'), mpf('0.4')):
                    q = slog(Pser(m, T, mp.exp(-2 * y), J), J, mpf(0))
                    l.append([q[i] - ks[i] * y for i in range(J + 1)])
                wrong = [j for j in range(1, J + 1) if (-1)**j * (l[0][j] - l[1][j]) < 0]
                assert (name == 'nu') == (wrong == [])
                print("control m=%2d kappa_0/m=%s: derivatives in %-5s wrong signs at j = %s" % (m, f, name, wrong))
