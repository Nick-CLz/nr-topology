"""R02-stieltjes, script 3b.  NUMERICAL: argument principle for kappa -> F(w;kappa) = e^{kappa y} psi(y;kappa) (1-w)^p / 2^p
on the large rectangle [0,R] x [-R,R], R = 3000, for three hard cases (small y, non-integer p).
Part (a) of the proof of Lemma lem:stieltjes says that there are no zeros with Re kappa >= 0; on |kappa| = R
the function is already close to its limit (1-w)^p (part (b)).
"""
import os, importlib.util, time
from mpmath import mp, mpf, mpc, exp, pi, arg, cos, sin

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r02lib", os.path.join(here, "R02-stieltjes_lib.py"))
L = importlib.util.module_from_spec(spec); spec.loader.exec_module(L)
mp.dps = 20
t0 = time.time()

def winding(f, verts, K=200):
    total = mpf(0)
    def seg(a, b, fa, fb, depth=0):
        d = arg(fb / fa)
        if abs(d) > 0.5 and depth < 40:
            m = (a + b) / 2; fm = f(m)
            return seg(a, m, fa, fm, depth + 1) + seg(m, b, fm, fb, depth + 1)
        return d
    n = len(verts); vals = [f(z) for z in verts]
    for i in range(n):
        a = verts[i]; b = verts[(i + 1) % n]
        prev = a; fprev = vals[i]
        for j in range(1, K + 1):
            z = a + (b - a) * j / K
            fz = f(z) if j < K else vals[(i + 1) % n]
            total += seg(prev, z, fprev, fz)
            prev = z; fprev = fz
    return total / (2 * pi)

R = 3000
for (p, y) in [(mpf('7.25'), mpf('0.1')), (mpf('2.7'), mpf('0.05')), (mpf('12.5'), mpf('0.2'))]:
    w = exp(-2 * y)
    f = lambda k: L.series_F(p, k, w, nder=0)[0]
    wr = winding(f, [mpc(0, -R), mpc(R, -R), mpc(R, R), mpc(0, R)])
    dev = max(abs(f(R * mpc(cos(a), sin(a))) / (1 - w) ** p - 1) for a in [-pi / 2, -pi / 4, mpf(0), pi / 4, pi / 2])
    print("p=%-6s y=%-5s: number of zeros in [0,%d]x[-%d,%d] = %d (winding number %s);  max |F/(1-w)^p - 1| on |kappa| = %d: %s"
          % (mp.nstr(p, 5), mp.nstr(y, 3), R, R, R, int(round(float(wr))), mp.nstr(wr, 3), R, mp.nstr(dev, 3)))
print("time %.1f s" % (time.time() - t0))
