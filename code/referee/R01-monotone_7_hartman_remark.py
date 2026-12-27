"""R01-monotone_7_hartman_remark.py -- NUMERICAL checks of the statements of Remark rem:hartman that can
be tested without the literature, and of the way Section 7 uses Proposition prop:monotone.

 a. "with t = coth y the equation becomes Legendre's equation" and "psi is its principal solution at
    infinity":   psi(y;kappa) = 2^p Gamma(kappa+1) P_p^{-kappa}(coth y)   (Legendre function on (1,infinity),
    mpmath legenp type 3), which is the solution that is recessive for t -> 1+ (y -> infinity).
    Principal solution: int^infinity dy/psi^2 = infinity (psi ~ 2^p e^{-kappa y}, kappa >= 0), whereas
    every other solution grows like e^{+kappa y} (or like y for kappa = 0).
 b. "For large p and fixed kappa_0 = sqrt(nu)/p the function chi(y;nu) is close to
    p sqrt(kappa_0^2 + sinh^{-2} y)":  relative and absolute deviation for p = 10, 40, 160, 640.
 c. complete monotonicity in integrated form: for y_1 > y_2 the quotient
    R(nu) = psi(y_1;sqrt(nu))/psi(y_2;sqrt(nu)) satisfies (-1)^j d^j R/d nu^j > 0, j = 0..10
    (this is what the remark attributes to [Hartman76, Theorem 1.1]; here it is only tested).
 d. the function used in the first proof of Theorem thm:kernel: L(nu) = log(u(y_1;sqrt nu)/u(y_2;sqrt nu)),
    y_1 > y_2 > 0, and phi = cosh L - 1:  L > 0 and (-1)^j L^(j) > 0 (j >= 1), (-1)^j phi^(j) > 0 (j >= 0)
    at points nu0 in (0, p^2), orders up to 14 (jets).
"""
import importlib.util
import os
import time
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r01lib", os.path.join(HERE, "R01-monotone_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)

t0 = time.time()
ok_all = True

# ---------------- a ----------------
mp.mp.dps = 30
worst = 0
for (p, kap, y) in [(1, 0.5, 0.7), (1.5, 0, 1.2), (2.5, 1.3, 0.4), (3, 2, 2.0), (4.2, 0.1, 0.9), (6, 7.5, 0.3), (2.5, 2.5, 1.0)]:
    pm, km, ym = mp.mpf(p), mp.mpf(kap), mp.mpf(y)
    lhs = lib.psi_mp(pm, km, ym)
    rhs = 2 ** pm * mp.gamma(km + 1) * mp.legenp(pm, -km, mp.coth(ym), type=3)
    worst = max(worst, abs(lhs / rhs - 1))
ok = worst < mp.mpf(10) ** -20
ok_all = ok_all and ok
print(("PASS  " if ok else "FAIL  ") + "a  psi(y;kappa) = 2^p Gamma(kappa+1) P_p^{-kappa}(coth y)   max rel. dev. %s" % mp.nstr(worst, 3))

# ---------------- b ----------------
print("b  relative deviation of chi(y;nu) from p*sqrt(kappa0^2 + 1/sinh^2 y)   [and from sqrt(q) + q'/(4q), q = nu + p(p+1)/sinh^2 y]")
ok_b = True
max_abs = 0
for kap0 in [0, 0.5, 1, 2]:
    for y in [0.3, 1.0, 3.0]:
        row = []
        prev = None
        for p in [10, 40, 160, 640]:
            mp.mp.dps = 60 + int(0.75 * p)        # the terminating series has terms up to ~4^p
            pm, ym = mp.mpf(p), mp.mpf(y)
            km = mp.mpf(kap0) * pm
            chi = lib.chi_mp(pm, km, ym)
            appr = pm * mp.sqrt(mp.mpf(kap0) ** 2 + 1 / mp.sinh(ym) ** 2)
            q = km ** 2 + pm * (pm + 1) / mp.sinh(ym) ** 2
            dq = -2 * pm * (pm + 1) * mp.cosh(ym) / mp.sinh(ym) ** 3
            appr2 = mp.sqrt(q) + dq / (4 * q)
            dev = abs(chi / appr - 1)
            dev2 = abs(chi / appr2 - 1)
            max_abs = max(max_abs, abs(chi - appr))
            row.append("p=%d: %s [%s]" % (p, mp.nstr(dev, 3), mp.nstr(dev2, 2)))
            tiny = mp.mpf(10) ** -40             # kappa0 = 1: chi = p coth y exactly, deviations are rounding noise
            if prev is not None and not (dev < tiny or dev < prev / 3):
                ok_b = False
            prev = dev
        print("   kappa0=%-4s y=%-4s " % (kap0, y) + "   ".join(row))
# absolute deviation on a wider y-grid
for kap0 in [0, 0.1, 0.5, 2, 5]:
    for p in [10, 40, 160]:
        mp.mp.dps = 60 + int(0.75 * p) + (int(2 * p) if kap0 > 1 else 0)
        for y in [0.05, 0.1, 0.2, 0.4, 0.7, 1, 1.5, 2, 3, 4, 6, 9, 14, 20]:
            pm, ym = mp.mpf(p), mp.mpf(y)
            chi = lib.chi_mp(pm, mp.mpf(kap0) * pm, ym)
            max_abs = max(max_abs, abs(chi - pm * mp.sqrt(mp.mpf(kap0) ** 2 + 1 / mp.sinh(ym) ** 2)))
ok_b = ok_b and max_abs < 1
ok_all = ok_all and ok_b
print(("PASS  " if ok_b else "FAIL  ") + "b  relative deviation drops by a factor > 3 whenever p is multiplied by 4 (it is O(1/p)); exact for kappa0 = 1;")
print("      largest absolute deviation |chi - p sqrt(kappa0^2+sinh^-2 y)| for p in {10,...,640}, kappa0 in [0,5], y in [0.05,20]: %s" % mp.nstr(max_abs, 4))


# ---------------- c, d ----------------
def log_u_jet(pm, k0, y, J, bits, with_sinh):
    """jet in delta = kappa-kappa0 of log u(y;kappa) (or of log psi if with_sinh)."""
    ym = mp.mpf(y)
    w = mp.exp(-2 * ym)
    F, E, _ = lib.FE_fixed(pm, k0, w, J, bits)
    Fm = [mp.ldexp(mp.mpf(x), -bits) for x in F]
    dF = [(i + 1) * Fm[i + 1] for i in range(J)] + [mp.mpf(0)]
    q = lib.jet_div(dF, Fm)                                  # (log F)' = F'/F
    lg = [mp.log(Fm[0])] + [q[i] / (i + 1) for i in range(J)]
    lg[0] += (pm - k0) * ym
    if with_sinh:
        lg[0] -= pm * mp.log(mp.sinh(ym))
    lg[1] -= ym
    return lg


def jet_exp(a):
    J = len(a) - 1
    R = [mp.exp(a[0])] + [mp.mpf(0)] * J
    for i in range(1, J + 1):
        R[i] = sum(k * a[k] * R[i - k] for k in range(1, i + 1)) / i
    return R


J = 10
bad = 0
cnt = 0
bits = 500
for (p, y1, y2) in [(1, 1.0, 0.5), (1.5, 0.6, 0.1), (2.5, 2.0, 1.9), (3, 0.3, 0.05), (4.7, 5.0, 0.2), (8, 1.0, 0.9), (12.3, 0.4, 0.2)]:
    for nu0 in [0.05, 1.0, 7.0, float(p) ** 2, 80.0]:
        mp.mp.prec = bits + 40
        pm = mp.mpf(p)
        k0 = mp.sqrt(mp.mpf(nu0))
        one = mp.mpf(1)
        a1 = log_u_jet(pm, k0, y1, J, bits, True)
        a2 = log_u_jet(pm, k0, y2, J, bits, True)
        d = [a1[i] - a2[i] for i in range(J + 1)]          # jet (in delta) of log R, R = psi(y1)/psi(y2)
        R = jet_exp(lib.to_eps_jet(d, k0, J, one))
        cnt += 1
        if not all((-1) ** j * R[j] > 0 for j in range(0, J + 1)):
            bad += 1
ok = bad == 0
ok_all = ok_all and ok
print(("PASS  " if ok else "FAIL  ") + "c  (-1)^j d^j/dnu^j [psi(y1;sqrt nu)/psi(y2;sqrt nu)] > 0, j=0..%d, y1>y2: %d cases, violations %d" % (J, cnt, bad))

J = 14
bad = 0
cnt = 0
bits = 700
for (p, y1, y2) in [(1, 1.0, 0.5), (1.5, 0.6, 0.1), (2, 3.0, 0.2), (2.5, 2.0, 1.9), (3, 0.3, 0.05), (4.7, 5.0, 0.2), (6, 12.0, 1.0),
                    (8, 1.0, 0.9), (12.3, 0.4, 0.2), (20, 2.0, 0.5)]:
    for frac in [0.001, 0.05, 0.3, 0.6, 0.9, 0.999]:
        mp.mp.prec = bits + 40
        pm = mp.mpf(p)
        nu0 = mp.mpf(frac) * pm * pm
        k0 = mp.sqrt(nu0)
        one = mp.mpf(1)
        a1 = log_u_jet(pm, k0, y1, J, bits, False)
        a2 = log_u_jet(pm, k0, y2, J, bits, False)
        Ld = [a1[i] - a2[i] for i in range(J + 1)]
        L = lib.to_eps_jet(Ld, k0, J, one)                  # Taylor coefficients of L at nu0
        e1 = jet_exp(L)
        e2 = jet_exp([-x for x in L])
        phi = [(x + z) / 2 for x, z in zip(e1, e2)]
        phi[0] -= 1
        cnt += 1
        okc = L[0] > 0 and all((-1) ** j * L[j] > 0 for j in range(1, J + 1)) and all((-1) ** j * phi[j] > 0 for j in range(0, J + 1))
        if not okc:
            bad += 1
ok = bad == 0
ok_all = ok_all and ok
print(("PASS  " if ok else "FAIL  ") + "d  L > 0, (-1)^j L^(j) > 0 and (-1)^j (cosh L - 1)^(j) > 0 on (0,p^2), j<=%d: %d cases, violations %d" % (J, cnt, bad))

print("time %.1fs" % (time.time() - t0))
print("RESULT:", "PASS" if ok_all else "FAIL")
