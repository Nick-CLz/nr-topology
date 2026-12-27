"""R11-sceptic, part 2: does the proof of Theorem thm:main prove too much?

One ingredient is changed at a time and the step that breaks is exhibited.
E1  weights c_k = 1 instead of 1 - k/n
E2  exponent p below n-1
E3  h_k replaced by another positive family (the g_k of Section sec:negkernel at C < 2)
E4  H < -1
All results are NUMERICAL (30 digits) except where stated.
Run:  python3 R11-sceptic_2_too_much_main.py
"""
import importlib.util
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r11lib", os.path.join(HERE, "R11-sceptic_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)

mp.mp.dps = 30
FAIL = []


def report(name, ok, extra=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("   " + extra if extra else ""))
    if not ok:
        FAIL.append(name)


def E1():
    print("E1  weights 1 in place of c_k = 1 - k/n")
    # (a) Theorem thm:cosine with phi = 1 is the Dirichlet kernel
    n = 6
    m = n - 1
    val = 1 + 2 * sum(mp.cos(k * mp.pi * 3 / (2 * m + 1)) for k in range(1, m + 1))
    report("  E1a  sum_{|k|<=m} e^{ik theta} < 0 somewhere (thm:cosine, prop:Q for j=0 fail)", val < 0,
           "n=6: value %s at theta=3pi/(2m+1)" % mp.nstr(val, 6))
    # (b) eq:core with weights 1, n = 3, p = 2, theta = pi
    p, y1, y2 = mp.mpf(2), mp.mpf("0.11"), mp.mpf("0.1")
    L = [mp.log(lib.h_fun(p, k, y1) / lib.h_fun(p, k, y2)) for k in range(3)]
    unweighted = (mp.cosh(L[0]) - 1) - 2 * (mp.cosh(L[1]) - 1) + 2 * (mp.cosh(L[2]) - 1)
    weighted = (mp.cosh(L[0]) - 1) - 2 * mp.mpf(2) / 3 * (mp.cosh(L[1]) - 1) + 2 * mp.mpf(1) / 3 * (mp.cosh(L[2]) - 1)
    report("  E1b  eq:toshow at theta=pi, n=3: weights 1 give a negative value, Fejer weights a positive one",
           unweighted < 0 < weighted, "weights 1: %s   Fejer: %s" % (mp.nstr(unweighted, 6), mp.nstr(weighted, 6)))
    # (c) Proposition prop:criterion needs 1 + 2 sum c_k = n and V(r,r,.) >= 0
    print("  E1c  (by inspection) in prop:criterion the term j=i must equal n and V(r,r,theta) must be >= 0;"
          " for weights 1 the term is 2n-1 and V(r,r,.) is the Dirichlet kernel")


def f1_n2(p, r):
    """f_1(r) of eq:fk for n=2, H=0:  r^p h_1(|log r|)"""
    r = mp.mpf(r)
    return r ** p * lib.h_fun(p, 1, abs(mp.log(r)))


def E2():
    print("E2  exponent p below n-1")
    # (a) L(m^2) < 0 and phi' > 0 near m^2
    n, m = 4, 3
    p = mp.mpf("2.9")
    y1, y2 = mp.mpf("1.0"), mp.mpf("0.4")
    Lm = lib.L_fun(p, y1, y2, m * m)
    phi = lambda nu: mp.cosh(lib.L_fun(p, y1, y2, nu)) - 1
    d = mp.diff(phi, mp.mpf("8.8"))
    report("  E2a  n=4, p=2.9: L(m^2) < 0 and phi'(8.8) > 0, so eq:cm fails for phi = cosh L - 1",
           Lm < 0 and d > 0, "L(9) = %s, phi'(8.8) = %s" % (mp.nstr(Lm, 6), mp.nstr(d, 6)))
    # (b) an explicit counterexample to the conclusion of thm:fourier for n=2, p=0.3 (< n-1), H=0
    p = mp.mpf("0.3")
    r1 = mp.mpf("0.5")
    target = f1_n2(p, r1)
    r2 = mp.findroot(lambda r: f1_n2(p, r) - target, (mp.mpf(3), mp.mpf(400)), solver="anderson")
    x = [r1, -r2]
    integrand = lambda th: sum(abs(mp.e ** (1j * th) - xj) ** (2 * p) for xj in x) * mp.cos(th)
    c1 = mp.quad(integrand, mp.linspace(0, 2 * mp.pi, 17)) / (2 * mp.pi)
    scale = mp.quad(lambda th: abs(mp.e ** (1j * th) - x[0]) ** (2 * p) * mp.cos(th), mp.linspace(0, 2 * mp.pi, 17)) / (2 * mp.pi)
    report("  E2b  n=2, p=0.3, H=0: x=(%s, -%s) has vanishing first Fourier coefficient but is no regular 2-gon"
           % (mp.nstr(r1, 6), mp.nstr(r2, 12)), abs(c1) < mp.mpf(10) ** -15 and abs(r2 - r1) > 1,
           "coefficient %s (single summand: %s)" % (mp.nstr(c1, 3), mp.nstr(scale, 6)))
    # (c) which step: f_1 is not monotone for p < 1/2, so the analogue of lem:f0 / V > 0 fails
    vals = [f1_n2(p, r) for r in (mp.mpf("0.5"), mp.mpf(2), mp.mpf(50), mp.mpf(5000))]
    report("  E2c  n=2, p=0.3: f_1 is not increasing (V(r,s,pi) <= 0 for suitable r != s)",
           vals[1] > vals[2] > vals[3], "f_1 at 0.5, 2, 50, 5000: " + ", ".join(mp.nstr(v, 5) for v in vals))
    # (d) for an integer p < n-1 the function h_k with k > p vanishes identically
    hv = lib.h_fun(mp.mpf(2), 3, mp.mpf("0.7"))
    report("  E2d  integer p=2 < k=3: h_3 = 0, so f_3 is not positive and prop:criterion cannot be applied",
           abs(hv) < mp.mpf(10) ** -25, "h_3(0.7) = %s" % mp.nstr(hv, 3))


def E3():
    print("E3  h_k replaced by the positive family g_k(C), C < 2 (two different solutions of eq:odeC)")
    worst = mp.inf
    where = None
    for n in (5, 6, 9):
        m = n - 1
        for C1, C2 in ((mp.mpf(1), mp.mpf("0.5")), (mp.mpf("0.3"), mp.mpf("0.1")), (mp.mpf("1.9"), mp.mpf("1.0"))):
            L = [mp.log(lib.g_val(m, k, C1)[0] / lib.g_val(m, k, C2)[0]) for k in range(m + 1)]
            for i in range(0, 241):
                th = mp.pi * i / 240
                v = (mp.cosh(L[0]) - 1) + 2 * sum((1 - mp.mpf(k) / n) * (mp.cosh(L[k]) - 1) * mp.cos(k * th)
                                                   for k in range(1, m + 1))
                if v < worst:
                    worst, where = v, (n, C1, C2, th)
    report("  E3   analogue of eq:toshow with L_k = log(g_k(C1)/g_k(C2)) is negative somewhere", worst < 0,
           "min %s at n=%d, C1=%s, C2=%s, theta=%s" % (mp.nstr(worst, 6), where[0], where[1], where[2], mp.nstr(where[3], 5)))
    # the numbers beta_k(C) are not a completely monotone function of k^2: not even monotone in k
    m = 8
    C = mp.mpf("0.4")
    betas = [lib.beta(m, k, C) for k in range(m + 1)]
    report("  E3'  beta_k(0.4), m=8, is not monotone in k (so prop:monotone has no analogue)",
           any(betas[k + 1] > betas[k] for k in range(m)), " ".join(mp.nstr(b, 4) for b in betas))


def E4():
    print("E4  H < -1")
    H = mp.mpf("-1.7")
    R = mp.sqrt(-1 - H)
    ok = True
    info = []
    for n in (3, 4, 5, 6, 7):
        m = n - 1
        if n % 2 == 0:
            angles = [mp.mpf("0.3")] * (n // 2)
            pts = []
            for a in angles:
                pts += [R * mp.e ** (1j * a), -R * mp.e ** (1j * a)]
        else:
            pts = [R * mp.e ** (2j * mp.pi * j / n) for j in range(n)]
            pts[0] = -pts[0]
        vals = [sum((H + abs(mp.e ** (1j * th) - xj) ** 2) ** m for xj in pts)
                for th in (mp.mpf(0), mp.mpf("0.7"), mp.mpf("1.9"), mp.mpf("3.3"), mp.mpf("5.1"))]
        spread = max(vals) - min(vals)
        info.append("n=%d spread %s" % (n, mp.nstr(spread, 2)))
        if spread > mp.mpf(10) ** -20:
            ok = False
    report("  E4a  prop:negative(i): the configurations give constant sums (numerical)", ok, "; ".join(info))
    # the step that fails: f_k is not positive on (0, infinity)
    m, k = 4, 3
    f = lambda r: sum(lib.gamma_kl(m, k, l) * r ** (2 * l + k) * (H + 1 + r * r) ** (m - 2 * l - k)
                      for l in range((m - k) // 2 + 1))
    report("  E4b  for H=-1.7 the radial function f_3 (m=4) changes sign: prop:criterion not applicable",
           f(mp.mpf("0.5")) < 0 < f(mp.mpf("1.5")), "f_3(0.5)=%s, f_3(1.5)=%s" % (mp.nstr(f(mp.mpf('0.5')), 5), mp.nstr(f(mp.mpf('1.5')), 5)))


if __name__ == "__main__":
    E1()
    E2()
    E3()
    E4()
    print()
    print("FAILED: %s" % FAIL if FAIL else "all checks of part 2 passed")
    sys.exit(1 if FAIL else 0)
