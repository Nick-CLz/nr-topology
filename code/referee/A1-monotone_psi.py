# Referee A1-monotone: the analytic part of Step 1 of notes/PROOF-all-n.md.  Independent code.
# Usage: python3 A1-monotone_psi.py {sturm|wronskian|second|zero|stieltjes|phase}
#   sturm      EXACT: for rational kappa in [0,m] (and some > m) the polynomial S(x) = sum_b a_b(kappa) x^b, x = e^{-2y},
#              has no root in (0,1] (Sturm count over the rationals) and S(1) > 0, hence u, psi > 0 for all y >= 0
#   wronskian  NUMERICAL (40 digits): d_nu Q by differentiating the explicit finite sum in kappa  vs  int_y^oo (psi(v)/psi(y))^2 dv
#   second     NUMERICAL: d_nu^2 Q  vs  the differentiated integral  int_y^oo e^g d_nu g dv,  g = -2 int_y^v Q  (the induction step j=1 -> 2)
#   zero       NUMERICAL: behaviour at nu = 0:  (Q(y;kappa)-Q(y;0))/kappa -> (2^m/psi(y;0))^2 != 0, so L is continuous but NOT
#              differentiable at nu = 0  (d_nu L ~ - const / (2 sqrt nu)); W(oo) != 0 is the reason why nu > 0 is needed
#   stieltjes  NUMERICAL (30 digits): independent second proof of Step 1, checked as an identity:
#              Q(y;nu) = Q(y;0) + (1/pi) int_0^oo nu/(s(s+nu)) * 4^m sqrt(s)/|psi(y;i sqrt s)|^2 ds
#   phase      NUMERICAL (25 digits): consequence for L:  L(nu) = (m^2-nu)/pi * int_0^oo Delta(s) ds / ((s+nu)(s+m^2)),
#              Delta(s) = arg psi(y2;i sqrt s) - arg psi(y1;i sqrt s) > 0 (continuous branch), hence for the divided differences at any nodes
#              (-1)^j L[nu_0..nu_j] = (1/pi) int Delta(s) ds / prod_i (s+nu_i) > 0  (j >= 1), the node nu = 0 included, no derivative needed
import sys, time
from fractions import Fraction as Fr
from math import comb, factorial
from mpmath import mp, mpf, mpc

t0 = time.time()
mode = sys.argv[1]


def rf(a, s):
    r = 1
    for i in range(s):
        r = r * (a + i)
    return r


# ------------------------------------------------------------------ exact Sturm count
def sturm_roots_01(c):
    """number of distinct real roots in (0,1] of the polynomial with rational coefficients c[0]+c[1]x+..., exact."""
    def trim(p):
        while p and p[-1] == 0:
            p.pop()
        return p

    def norm(p):
        # divide by a positive constant, to keep the numbers small
        from math import gcd
        den = 1
        for v in p:
            den = den * v.denominator // gcd(den, v.denominator)
        ints = [int(v * den) for v in p]
        g = 0
        for v in ints:
            g = gcd(g, v)
        return [Fr(v // g) for v in ints] if g else p

    def ev(p, x):
        r = Fr(0)
        for v in reversed(p):
            r = r * x + v
        return r
    p0 = norm(trim([Fr(v) for v in c]))
    p1 = norm(trim([i * p0[i] for i in range(1, len(p0))]))
    seq = [p0]
    if p1:
        seq.append(p1)
    while len(seq) >= 2 and len(seq[-1]) > 1:
        a, b = seq[-2][:], seq[-1]
        while len(a) >= len(b):
            f = a[-1] / b[-1]
            s = len(a) - len(b)
            for i in range(len(b)):
                a[s + i] -= f * b[i]
            a = trim(a[:-1]) if a[-1] == 0 else trim(a)
            if not a:
                break
        if not a:
            break
        seq.append(norm([-v for v in a]))

    def var(x):
        s = [ev(p, x) for p in seq]
        s = [v for v in s if v != 0]
        return sum(1 for i in range(len(s) - 1) if (s[i] > 0) != (s[i + 1] > 0))
    return var(Fr(0)) - var(Fr(1))


if mode == 'sturm':
    # self test of the Sturm routine: (x-1/3)(x-1/2)(x-2)(x+1) has 2 roots in (0,1]; (x-1)(x-1/4) has 2; x^2+1 has 0
    def pmul(a, b):
        r = [Fr(0)] * (len(a) + len(b) - 1)
        for i, u in enumerate(a):
            for j, v in enumerate(b):
                r[i + j] += u * v
        return r
    P = [Fr(1)]
    for root in (Fr(1, 3), Fr(1, 2), Fr(2), Fr(-1)):
        P = pmul(P, [-root, Fr(1)])
    assert sturm_roots_01(P) == 2
    assert sturm_roots_01(pmul([Fr(-1), Fr(1)], [Fr(-1, 4), Fr(1)])) == 2
    assert sturm_roots_01([Fr(1), Fr(0), Fr(1)]) == 0
    cnt = neg = 0
    for m in (1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 15, 18):
        ks = sorted(set([Fr(i, 7) * m for i in range(8)] + [Fr(1, 1000), Fr(1, 3), Fr(1, 2), Fr(m) - Fr(1, 1000), Fr(m) - Fr(1, 2),
                                                          Fr(m) + Fr(1, 2), Fr(2 * m + 1)] + [Fr(2 * i + 1, 2) for i in range(min(m, 6))]))
        for kap in ks:
            if kap < 0:
                continue
            c = [Fr(rf(-m, b)) * rf(kap - m, b) / (rf(kap + 1, b) * factorial(b)) for b in range(m + 1)]
            if any(v < 0 for v in c):
                neg += 1  # here positivity is NOT visible termwise, the ODE argument is really used
            assert c[0] == 1 and sum(c) == Fr(rf(m + 1, m)) / rf(kap + 1, m) > 0
            assert sturm_roots_01(c) == 0, (m, kap)
            cnt += 1
    print("sturm ok: S(x;kappa) has no root in (0,1] for", cnt, "pairs (m,kappa), m <= 18, rational kappa >= 0;",
          neg, "of them have negative coefficients (positivity not termwise)")

# ------------------------------------------------------------------ numerical tools


def S(m, kap, x, d=0):
    """sum_b a_b(kappa) x^b  and with weights (-2b)^d for y-derivatives"""
    tot = mpf(0)
    a = mpf(1)
    p = mpf(1)
    for b in range(m + 1):
        tot += a * p * (mpf(-2 * b)**d if d else 1)
        a = a * (b - m) * (kap - m + b) / ((kap + 1 + b) * (b + 1))
        p *= x
    return tot


def psi(m, kap, y):
    x = mp.exp(-2 * y)
    return 2**m * mp.exp(-kap * y) * S(m, kap, x) / (1 - x)**m


def Qf(m, kap, y):
    """Q = -psi'/psi = m coth y - u'/u, u = e^{(m-kappa)y} S"""
    x = mp.exp(-2 * y)
    return m * (1 + x) / (1 - x) - (m - kap) - S(m, kap, x, 1) / S(m, kap, x)


if mode == 'wronskian':
    mp.dps = 40
    worst = mpf(0)
    cnt = 0
    for m in (1, 2, 5, 12, 30):
        for y in (mpf('0.05'), mpf('0.4'), mpf(1), mpf(3)):
            # sanity: psi solves the ODE and Q = -psi'/psi
            for kap in (m * mpf('0.013'), m * mpf('0.31'), m * mpf('0.777'), mpf(m)):
                d1 = mp.diff(lambda t: psi(m, kap, t), y)
                d2 = mp.diff(lambda t: psi(m, kap, t), y, 2)
                p = psi(m, kap, y)
                assert abs(d2 / p - kap**2 - m * (m + 1) / mp.sinh(y)**2) < mpf(10)**(-14) * (1 + abs(d2 / p))
                assert abs(-d1 / p - Qf(m, kap, y)) < mpf(10)**(-20) * (1 + abs(d1 / p))
                dQ = mp.diff(lambda k: Qf(m, k, y), kap) / (2 * kap)       # d/dnu = (1/2kappa) d/dkappa
                L = 60 / kap + 5
                pts = [y, y + mpf('0.05') / m, y + mpf('0.3') / m, y + mpf(1) / m, y + mpf(3) / m, y + 1, y + 3, y + 10] + [y + 10 + 10 * i / kap for i in range(1, 7)]
                I = mp.quad(lambda v: (psi(m, kap, v) / p)**2, sorted(pts))
                tail = mp.quad(lambda v: (psi(m, kap, v) / p)**2, [sorted(pts)[-1], sorted(pts)[-1] + 40 / kap])
                I += tail
                assert dQ > 0
                worst = max(worst, abs(I / dQ - 1))
                cnt += 1
    print("wronskian: d_nu Q = int_y^oo (psi(v)/psi(y))^2 dv > 0 at", cnt, "points (m,y,kappa); worst relative difference", mp.nstr(worst, 3))

if mode == 'second':
    mp.dps = 25
    for (m, y, kap) in ((1, mpf(1), mpf('0.6')), (3, mpf('0.5'), mpf('1.4')), (6, mpf('0.3'), mpf('2.5'))):
        f = lambda k: mp.diff(lambda t: Qf(m, t, y), k) / (2 * k)
        d2 = mp.diff(f, kap) / (2 * kap)
        p = psi(m, kap, y)

        def dQnu(w):
            return mp.diff(lambda t: Qf(m, t, w), kap) / (2 * kap)

        def integrand(v):
            g1 = -2 * mp.quad(dQnu, [y, (y + v) / 2, v]) if v > y else mpf(0)
            return (psi(m, kap, v) / p)**2 * g1
        mp.dps = 15
        I = mp.quad(integrand, [y, y + mpf(1) / (2 * m), y + mpf(2) / m, y + 2, y + 5, y + 20 / kap], maxdegree=4)
        mp.dps = 25
        print("second: m=%d y=%s kappa=%s  d_nu^2 Q = %s, integral of e^g d_nu g = %s (both < 0)" % (m, mp.nstr(y, 3), mp.nstr(kap, 3), mp.nstr(d2, 12), mp.nstr(I, 12)))
        assert d2 < 0 and I < 0 and abs(I / d2 - 1) < mpf('1e-6')

if mode == 'zero':
    # the relative error is O(kappa) with a constant up to 1.5e29 (m=20, y=0.3), hence kappa = 1e-60 at 200 digits
    mp.dps = 200
    for m in (1, 2, 5, 20):
        for y in (mpf('0.3'), mpf(1), mpf(2)):
            kap = mpf(10)**(-60)
            lhs = (Qf(m, kap, y) - Qf(m, mpf(0), y)) / kap
            rhs = (2**m / psi(m, mpf(0), y))**2
            assert abs(lhs / rhs - 1) < mpf(10)**(-15)
            print("zero: m=%2d y=%s  (Q(kappa)-Q(0))/kappa -> %s = (2^m/psi(y;0))^2 = %s" % (m, mp.nstr(y, 2), mp.nstr(lhs, 10), mp.nstr(rhs, 10)))
    print("so Q, b, L are continuous at nu = 0 with a square-root singularity: d_nu Q -> +oo as nu -> 0+ (never used at nu = 0)")

if mode == 'stieltjes':
    mp.dps = 30
    worst = mpf(0)
    for m in (1, 2, 4, 9):
        for y in (mpf('0.4'), mpf(1), mpf('2.5')):
            Q0 = Qf(m, mpf(0), y)

            def dens(t):  # s = t^2, ds = 2 t dt :  4^m sqrt(s)/|psi|^2 * ds / s = 4^m * 2 dt / |psi(y;it)|^2
                return mpf(4)**m * 2 / abs(psi(m, mpc(0, t), y))**2
            for nu in (mpf('0.01'), mpf(1), mpf(m * m) / 2, mpf(m * m), mpf(5 * m * m)):
                k0 = mp.sqrt(nu)
                pts = sorted(set([mpf(0), k0 / 4, k0, 3 * k0, mpf(m), mpf(4 * m), 20 * k0 + 20 * m]))
                I = mp.quad(lambda t: dens(t) * nu / (t * t + nu), pts) + mp.quad(lambda s: dens(1 / s) * nu / (1 + nu * s * s), [0, 1 / pts[-1]])
                val = Q0 + I / mp.pi
                worst = max(worst, abs(val / Qf(m, k0, y) - 1))
    print("stieltjes: Q(y;nu) = Q(y;0) + (1/pi) int nu/(s(s+nu)) 4^m sqrt(s)/|psi(y;i sqrt s)|^2 ds, worst relative difference", mp.nstr(worst, 3))
    assert worst < mpf(10)**(-15)
if mode == 'phase':
    mp.dps = 25

    def lgu(m, kap, y):
        return mp.log(S(m, kap, mp.exp(-2 * y))) + (m - kap) * y

    def argS(m, t, y):
        """continuous branch of arg S(e^{-2y}; it), equal to 0 at y = +oo.  y = 0: S = (m+1)_m/(1+it)_m, exact arctan sum."""
        if y == 0:
            return -sum(mp.atan(t / b) for b in range(1, m + 1))
        xe = mp.exp(-2 * y)
        if t > 40:                      # here |arg S| is O(m^2 (coth y - 1)/t), far below pi: principal value (checked against the expansion)
            v = mp.arg(S(m, mpc(0, t), xe))
            assert abs(v + m * (m + 1) * (mp.coth(y) - 1) / (2 * t)) < mpf('0.3')
            return v
        tot = mpf(0)
        prev = mpc(1)
        for i in range(1, 25):          # track the branch along x from 0 to xe
            v = S(m, mpc(0, t), xe * i / 24)
            d = mp.arg(v / prev)
            assert abs(d) < 1
            tot += d
            prev = v
        return tot

    def phase(m, t, y1, y2):
        # arg psi(y;it) = -t y + arg S(y;it); d/dy arg psi = -Im Q = -t 4^m/|psi|^2, so Delta(t) = int_{y2}^{y1} t 4^m/|psi(y;it)|^2 dy > 0
        return t * (y1 - y2) + argS(m, t, y2) - argS(m, t, y1)
    worst = mpf(0)
    mnD = None
    for (m, y1, y2) in ((1, mpf(1), mpf(0)), (2, mpf('0.9'), mpf('0.2')), (3, mpf(1), mpf('0.3')), (4, mpf('0.6'), mpf(0))):
        nodes = [mpf((m - i)**2) for i in range(m + 1)]
        L = [lgu(m, mp.sqrt(v), y1) - lgu(m, mp.sqrt(v), y2) for v in nodes]
        tab = L[:]
        for j in range(m + 1):
            if j:
                tab = [(tab[i + 1] - tab[i]) / (nodes[i + j] - nodes[i]) for i in range(len(tab) - 1)]
            if j == 0:
                continue

            def f(t):   # s = t^2
                D = phase(m, t, y1, y2)
                global mnD
                mnD = D / t if mnD is None else min(mnD, D / t)
                return 2 * t * D / mp.fprod(t * t + v for v in nodes[:j + 1])
            mp.dps = 18
            T = mpf(41)
            I = mp.quad(f, [mpf('1e-30'), 1, 2, 4, 8, 16, T], maxdegree=5)
            I += mp.quad(lambda w: f(1 / w) / w**2, [mpf('1e-12'), 1 / (4 * T), 1 / T], maxdegree=5)
            I += 2 * (y1 - y2) * mpf('1e-12')**(2 * j - 1) / (2 * j - 1)   # the last piece t > 1e12, leading order
            mp.dps = 25
            lhs = (-1)**j * tab[0]
            print("phase: m=%d y1=%s y2=%s j=%d  (-1)^j L[nu_0..nu_j] = %s   integral = %s" % (m, mp.nstr(y1, 3), mp.nstr(y2, 3), j, mp.nstr(lhs, 10), mp.nstr(I / mp.pi, 10)))
            worst = max(worst, abs(I / mp.pi / lhs - 1))
    print("phase: worst relative difference", mp.nstr(worst, 3), "; smallest Delta(s)/sqrt(s) met:", mp.nstr(mnD, 5), "> 0")
    assert worst < mpf('1e-6') and mnD > 0
print("time %.1f s" % (time.time() - t0))
