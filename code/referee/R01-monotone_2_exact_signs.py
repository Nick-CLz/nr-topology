"""R01-monotone_2_exact_signs.py -- EXACT rational arithmetic, integer p.

For integer p the Gauss series in (eq:u) terminates, so for rational w = e^{-2y} and rational
kappa0 = sqrt(nu0) the Taylor coefficients t_j = (1/j!) d^j b/d nu^j (y; nu0) are rational numbers.
We compute them exactly (fractions.Fraction) and test Proposition prop:monotone:

  (i)  (-1)^j t_j > 0 for 1 <= j <= J = 14,
  (ii) b(y;p^2) = 0 exactly, b > 0 for nu < p^2 (and b < 0 for nu > p^2).

Points: p in {1,...,8, 10, 13}, w in a list from 10^-12 (y = 13.8) to 1 - 10^-9 (y = 5e-10),
kappa0 in a list of rationals from 1/50 to 40 (integer and non-integer, below and above p).
For p = 1 the result is compared with the closed form b = (1-nu) t/(1 + sqrt(nu) t), t = tanh y.
"""
import importlib.util
import os
import time
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r01lib", os.path.join(HERE, "R01-monotone_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)

J = 14
t0 = time.time()
ps = [1, 2, 3, 4, 5, 6, 7, 8, 10, 13]
ws = [Fr(1, 10 ** 12), Fr(1, 10 ** 4), Fr(1, 50), Fr(1, 5), Fr(1, 2), Fr(4, 5), Fr(19, 20), Fr(999, 1000),
      1 - Fr(1, 10 ** 6), 1 - Fr(1, 10 ** 9)]
kappas = [Fr(1, 50), Fr(1, 7), Fr(1, 2), Fr(1), Fr(3, 2), Fr(2), Fr(17, 6), Fr(4), Fr(11, 2), Fr(7), Fr(10), Fr(40)]

n_pts = 0
n_bad = 0
worst = None            # smallest |t_j| / |t_1| seen (just for information)
bad_examples = []
for p in ps:
    for w in ws:
        for k0 in kappas:
            t = lib.b_taylor_exact(p, k0, w, J)
            n_pts += 1
            # (ii)
            nu0 = k0 * k0
            if nu0 < p * p:
                ok2 = t[0] > 0
            elif nu0 == p * p:
                ok2 = t[0] == 0
            else:
                ok2 = t[0] < 0
            # (i)
            ok1 = all((t[j] > 0) if j % 2 == 0 else (t[j] < 0) for j in range(1, J + 1))
            if not (ok1 and ok2):
                n_bad += 1
                if len(bad_examples) < 5:
                    bad_examples.append((p, w, k0, [1 if x > 0 else (-1 if x < 0 else 0) for x in t]))
print("exact points tested: %d   (p in %s, %d values of w, %d values of kappa0, orders 1..%d)"
      % (n_pts, ps, len(ws), len(kappas), J))
print("violations of (i) or (ii): %d" % n_bad)
for ex in bad_examples:
    print("   BAD", ex)

# b(y;p^2) = 0 exactly, all jets: u(y;p)=1 means F=1, E=0 at delta=0 only; check value
okz = True
for p in ps:
    for w in ws:
        t = lib.b_taylor_exact(p, Fr(p), w, 2)
        okz = okz and t[0] == 0 and t[1] < 0
print("b(y;p^2) == 0 exactly and d_nu b(y;p^2) < 0 for all (p,w):", okz)

# p = 1 closed form: b = (1-nu) t/(1+kappa t), t = (1-w)/(1+w); compare Taylor coefficients exactly
okc = True
for w in ws:
    tt = (1 - w) / (1 + w)
    for k0 in kappas:
        one = Fr(1)
        # jet in delta of (1-(k0+d)^2) tt / (1 + (k0+d) tt)
        num = [(1 - k0 * k0) * tt, -2 * k0 * tt, -tt] + [Fr(0)] * (J - 2)
        den = [1 + k0 * tt, tt] + [Fr(0)] * (J - 1)
        bd = lib.jet_div(num, den)
        ref = lib.to_eps_jet(bd, k0, J, one)
        okc = okc and ref == lib.b_taylor_exact(1, k0, w, J)
print("p=1: exact agreement with the closed form (1-nu)t/(1+sqrt(nu)t), all jets up to order %d:" % J, okc)

# information: size of the derivatives for small y (they are tiny, the signs are nevertheless exact)
p, w, k0 = 3, 1 - Fr(1, 10 ** 9), Fr(1, 2)
t = lib.b_taylor_exact(p, k0, w, J)
print("example p=3, w=1-1e-9 (y=5e-10), nu0=1/4:  t_j ~", ["%.2e" % float(x) for x in t[:8]])

# validation of the fixed-point code used in script 3 (real p) against the exact values (integer p)
import mpmath as mp
worst = mp.mpf(0)
for (p, w, k0) in [(1, Fr(1, 3), Fr(2)), (2, Fr(9, 10), Fr(1, 7)), (3, Fr(1, 2), Fr(1, 2)), (5, Fr(999, 1000), Fr(3, 2)),
                   (8, 1 - Fr(1, 10 ** 4), Fr(1, 7)), (13, Fr(4, 5), Fr(17, 6)), (6, Fr(1, 10 ** 4), Fr(7)), (10, Fr(19, 20), Fr(40))]:
    ex = lib.b_taylor_exact(p, k0, w, J)
    mp.mp.prec = 2400
    yv = -mp.log(mp.mpf(w.numerator) / w.denominator) / 2
    nu0 = (mp.mpf(k0.numerator) / k0.denominator) ** 2
    fx, _ = lib.b_taylor_fixed(p, yv, nu0, J, 160)
    mp.mp.prec = 2400
    for j in range(J + 1):
        e = mp.mpf(ex[j].numerator) / ex[j].denominator
        worst = max(worst, abs(fx[j] - e) / abs(e))
okv = worst < mp.mpf(10) ** -60
print("fixed-point jets (script 3) against exact jets, 8 points, orders 0..%d: max rel. deviation %s" % (J, mp.nstr(worst, 3)), okv)

print("time %.1fs" % (time.time() - t0))
print("RESULT:", "PASS" if (n_bad == 0 and okz and okc and okv) else "FAIL")
