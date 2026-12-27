"""R02-stieltjes, script 3.  NUMERICAL checks of parts (a)-(c) of the proof of Lemma lem:stieltjes:

 A. No zeros of kappa -> psi(y;kappa) in the closed half-plane Re kappa >= 0 (argument principle on
    the rectangle [0,R]x[-R,R], R = 60; the function e^{kappa y} psi / 2^p (1-w)^{-p} = F(w;kappa)
    tends to (1-w)^p at infinity).  For information: the same count in the strip -0.98 < Re kappa < 0.
 B. The bound |(kappa-p+j)/(kappa+1+j)| <= 1 + (p+1)/(j+1) for Re kappa >= 0 (random points), which
    dominates the series of F and F_w.
 C. Growth UNIFORMLY up to the cut (closed half-plane, including the imaginary axis and points
    at distance 1e-9 from it):
       (X(kappa)-kappa)*kappa -> p(p+1)/(2 sinh^2 y)   as |kappa| -> infinity,
       |X(kappa)-X(0)| <= c |kappa|                    for all kappa  (i.e. |chi(nu)-chi(0)| <= c |nu|^{1/2}).
 D. The formula of part (c) for COMPLEX nu off the cut:
       (chi(nu)-chi(0))/nu = (1/pi) int_0^infty Im X(i sqrt s) / (s (s+nu)) ds.
"""
import os, sys, importlib.util, time, random
from mpmath import mp, mpf, mpc, exp, sinh, sqrt, pi, arg, quad, inf, cos, sin, re, im

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r02lib", os.path.join(here, "R02-stieltjes_lib.py"))
L = importlib.util.module_from_spec(spec); spec.loader.exec_module(L)
t0 = time.time()

# ---------------------------------------------------------------- A
mp.dps = 20
def winding(f, verts, K=60):
    total = mpf(0)
    def seg(a, b, fa, fb, depth=0):
        d = arg(fb / fa)
        if abs(d) > 0.5 and depth < 40:
            m = (a + b) / 2; fm = f(m)
            return seg(a, m, fa, fm, depth + 1) + seg(m, b, fm, fb, depth + 1)
        return d
    n = len(verts)
    vals = [f(z) for z in verts]
    for i in range(n):
        a = verts[i]; b = verts[(i + 1) % n]
        prev = a; fprev = vals[i]
        for j in range(1, K + 1):
            z = a + (b - a) * j / K
            fz = f(z) if j < K else vals[(i + 1) % n]
            total += seg(prev, z, fprev, fz)
            prev = z; fprev = fz
    return total / (2 * pi)

print("A. zeros of psi(y;.) counted by the argument principle (R = 60)")
allzero = True
for p in [mpf('1'), mpf('1.5'), mpf('2.7'), mpf(3), mpf('7.25')]:
    for y in [mpf('0.1'), mpf('0.5'), mpf('1.5')]:
        w = exp(-2 * y)
        f = lambda k: L.series_F(p, k, w, nder=0)[0]
        R = 60
        wr = winding(f, [mpc(0, -R), mpc(R, -R), mpc(R, R), mpc(0, R)])
        ws = winding(f, [mpc('-0.98', -R), mpc(0, -R), mpc(0, R), mpc('-0.98', R)])
        allzero = allzero and abs(wr) < mpf('1e-10')
        print("   p=%-5s y=%-4s: in Re>=0: %d   in -0.98<Re<0: %d" % (mp.nstr(p, 4), mp.nstr(y, 3), int(round(float(wr))), int(round(float(ws)))))
print("   no zeros in the closed right half-plane in all cases:", allzero)

# ---------------------------------------------------------------- B
random.seed(1)
ok = True
for _ in range(20000):
    p = mpf(random.uniform(1, 30))
    k = mpc(random.uniform(0, 50) * random.choice([0, 1, 1]), random.uniform(-200, 200))
    j = random.randint(0, 300)
    ok = ok and abs((k - p + j) / (k + 1 + j)) <= 1 + (p + 1) / (j + 1) + mpf('1e-15')
print("B. domination bound holds at 20000 random points:", ok)

# ---------------------------------------------------------------- C
mp.dps = 30
half = pi / 2
angles = [-half, -half + mpf('1e-9'), -pi / 3, mpf(0), pi / 4, half - mpf('1e-9'), half]
print("C. growth of X on the closed half-plane (7 directions incl. the imaginary axis)")
for p in [mpf(1), mpf('2.7'), mpf(5)]:
    for y in [mpf('0.3'), mpf('1.2')]:
        q2 = p * (p + 1) / (2 * sinh(y) ** 2)
        X0 = L.X_of(p, y, mpf(0))
        devs = []
        for e in [1, 2, 4, 6, 8]:
            R = mpf(10) ** e
            devs.append(max(abs((L.X_of(p, y, R * mpc(cos(a), sin(a))) - R * mpc(cos(a), sin(a))) * R * mpc(cos(a), sin(a)) - q2) for a in angles))
        # sup of |X-kappa| and of |X-X(0)|/|kappa| on a logarithmic polar grid
        supA = 0; supB = 0
        for e in range(-12, 17):
            R = mpf(10) ** (mpf(e) / 2)
            for a in angles + [-pi / 8, pi / 6, mpf('1.5')]:
                k = R * mpc(cos(a), sin(a))
                X = L.X_of(p, y, k)
                supA = max(supA, abs(X - k)); supB = max(supB, abs(X - X0) / R)
        print("   p=%-4s y=%-4s: max|(X-k)k - p(p+1)/(2sinh^2 y)| at |k|=1e1,1e2,1e4,1e6,1e8: %s | sup|X-k| = %s, sup|X-X(0)|/|k| = %s"
              % (mp.nstr(p, 4), mp.nstr(y, 3), ", ".join(mp.nstr(d, 2) for d in devs), mp.nstr(supA, 6), mp.nstr(supB, 6)))

# ---------------------------------------------------------------- D
mp.dps = 30
print("D. formula of part (c) for complex nu (mp.quad, breakpoints near |sqrt(nu)|)")
worst = 0
for p in [mpf(1), mpf(3), mpf('2.7')]:
    for y in [mpf('0.7'), mpf('1.6')]:
        X0 = L.X_of(p, y, mpf(0))
        D = lambda t: mpf(4) ** p / L.psi_abs2(p, y, t)
        for nu in [mpc(2, 3), mpc(-1, 1), mpc(-3, -2), mpc(0, '0.01'), mpc(100, -50), mpc('-0.5', '0.05'), mpf('0.3')]:
            kap = sqrt(nu)          # principal branch: Re > 0
            lhs = (L.X_of(p, y, kap) - X0) / nu
            m = abs(kap)
            pts = sorted(set([mpf(0), m / 4, m * mpf('0.8'), m * mpf('0.95'), m, m * mpf('1.05'), m * mpf('1.25'), 4 * m, 40 * m + 10, inf]))
            rhs = 2 / pi * quad(lambda t: D(t) / (t * t + nu), pts)
            err = abs(lhs - rhs) / abs(lhs)
            worst = max(worst, err)
print("   max rel. error over 42 cases (nu = 2+3i, -1+i, -3-2i, 0.01i, 100-50i, -0.5+0.05i, 0.3): %s" % mp.nstr(worst, 3))
print("time %.1f s" % (time.time() - t0))
