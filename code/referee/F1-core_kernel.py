#!/usr/bin/env python3
"""Referee F1-core, script 5b: Theorem 7.1 (the core inequality (eq:core)), real exponents.

  sum_{|k|<=m} c_|k| (cosh L_|k| - 1) e^{ik theta} >= 0,   L_k = log(h_k(y1)/h_k(y2)),  p >= m = n-1 real.

  B. NUMERICAL (320 digits), real p >= m: a_j = (-1)^j phi[nu_0..nu_j], phi = cosh L - 1, satisfy a_0 >= 0,
     a_j > 0 (1 <= j <= m), for all pairs y1 != y2 in {0, 0.1, 0.4, 1, 2.5} (the expression is symmetric in
     y1, y2), p in {m, m+0.001, m+0.5, m+1, 2m+0.3, 3m+0.7}, 2 <= n <= 8; and the signs
     (-1)^j L[nu_0..nu_j] > 0 (j >= 1), L >= 0, which is the form in which Proposition 6.2 enters.
  C. NUMERICAL (40 digits): direct evaluation of the left side of (eq:toshow) on 181 angles for the same
     parameters; the minimum is >= m!^2 a_m > 0 if y1 != y2 (strictness).
  D. INFO: p BELOW m (hypothesis violated): the inequality can fail (n = 2, p = 0.5 and n = 4, p = 2.5).
  E. NUMERICAL: divided differences of L at random (non-integer) nodes kappa^2 in (0, p^2): alternating signs.
The exact part (integer p = m, rational e^y) is in F1-core_kernel_exact.py.
Run time: about 25 seconds.
"""
import sys
import random
import mpmath as mp

OK = True


def report(name, ok, extra=""):
    global OK
    OK = OK and bool(ok)
    print(("PASS  " if ok else "FAIL  ") + name + ("   " + extra if extra else ""))


def divided_differences(nodes, vals):
    k = len(nodes)
    table = list(vals)
    out = [table[0]]
    for order in range(1, k):
        table = [(table[i + 1] - table[i]) / (nodes[i + order] - nodes[i]) for i in range(k - order)]
        out.append(table[0])
    return out


# ---------------------------------------------------------------- numerics for real p
_cache = {}


def hyp_direct(a, b, c, z):
    """2F1(a,b;c;z) for 0 < z < 1 by direct summation with 15 guard digits (mp.hyp2f1 is very slow at
    320 digits when z is close to 1; for z <= 0.45 both were compared, see the self-test in main)."""
    old = mp.mp.dps
    mp.mp.dps = old + 15
    try:
        a, b, c, z = mp.mpf(a), mp.mpf(b), mp.mpf(c), mp.mpf(z)
        eps = mp.mpf(10) ** (-(old + 12))
        term = mp.mpf(1)
        tot = mp.mpf(1)
        l = 0
        big = abs(a) + abs(b) + abs(c) + 5
        while True:
            term = term * (a + l) * (b + l) / ((c + l) * (l + 1)) * z
            tot += term
            l += 1
            # for l > |a|,|b| the terms have constant sign and ratio < z, so the tail is < |term| z/(1-z)
            if l > big and abs(term) * z / (1 - z) < eps * abs(tot):
                break
    finally:
        mp.mp.dps = old
    return +tot


def F21(a, b, c, z):
    return mp.hyp2f1(a, b, c, z) if z <= mp.mpf('0.45') else hyp_direct(a, b, c, z)


def h_real(p, k, y):
    """h_k(y) for real p: (eq:hkseries) for y > 0, Gamma formula for y = 0."""
    key = (mp.mp.dps, str(p), k, str(y))
    if key in _cache:
        return _cache[key]
    if y == 0:
        v = mp.gamma(2 * p + 1) * mp.rgamma(p + k + 1) * mp.rgamma(p - k + 1)
    else:
        v = (-1) ** k * mp.rf(-p, k) / mp.factorial(k) * mp.exp((p - k) * y) * F21(-p, k - p, k + 1, mp.exp(-2 * y))
    _cache[key] = v
    return v


def plist(m):
    return [mp.mpf(m), m + mp.mpf('0.001'), m + mp.mpf('0.5'), mp.mpf(m + 1), 2 * m + mp.mpf('0.3'), 3 * m + mp.mpf('0.7')]


YS = ['0', '0.1', '0.4', '1', '2.5']


def part_BC():
    okB = True
    okL = True
    okC = True
    okStrict = True
    ncases = 0
    worst = None
    for n in range(2, 9):
        m = n - 1
        c = [mp.mpf(n - k) / n for k in range(0, m + 1)]
        for p in plist(m):
            for s1 in YS:
                for s2 in YS:
                    if not (mp.mpf(s1) > mp.mpf(s2)):
                        continue
                    mp.mp.dps = 320
                    y1, y2 = mp.mpf(s1), mp.mpf(s2)
                    nodes = [mp.mpf((m - i) ** 2) for i in range(0, m + 1)]
                    Lk = [mp.log(h_real(p, k, y1) / h_real(p, k, y2)) for k in range(0, m + 1)]
                    for k in range(0, m + 1):
                        if not (h_real(p, k, y1) > 0 and h_real(p, k, y2) > 0):
                            okB = False
                    phi = [mp.cosh(Lk[m - i]) - 1 for i in range(0, m + 1)]
                    dd = divided_differences(nodes, phi)
                    a = [(-1) ** j * dd[j] for j in range(0, m + 1)]
                    scale = max(abs(v) for v in phi) + 1
                    ncases += 1
                    if a[0] < -scale * mp.mpf(10) ** (-280):
                        okB = False
                    for j in range(1, m + 1):
                        if not (a[j] > scale * mp.mpf(10) ** (-250) * 0 and a[j] > 0):
                            okB = False
                    # the function L itself (sign of L depends on the order of y1, y2)
                    sgn = 1 if y1 > y2 else -1
                    Lnodes = [sgn * Lk[m - i] for i in range(0, m + 1)]
                    ddL = divided_differences(nodes, Lnodes)
                    if min(Lnodes) < -mp.mpf(10) ** (-280):
                        okL = False
                    for j in range(1, m + 1):
                        if not ((-1) ** j * ddL[j] > 0):
                            okL = False
                    if p == m and abs(Lnodes[0]) > mp.mpf(10) ** (-280):      # L(m^2) = 0 for p = m
                        okL = False
                    # direct evaluation
                    lower = mp.factorial(m) ** 2 * a[m]
                    mp.mp.dps = 40
                    ch = [mp.cosh(Lk[k]) - 1 for k in range(0, m + 1)]
                    best = None
                    for g in range(181):
                        th = mp.pi * g / 180
                        val = c[0] * ch[0] + 2 * sum(c[k] * ch[k] * mp.cos(k * th) for k in range(1, m + 1))
                        if best is None or val < best:
                            best = val
                    if best < 0:
                        okC = False
                    if not (best >= lower * (1 - mp.mpf(10) ** (-25))):
                        okStrict = False
                    ratio = best / ch[0]
                    worst = ratio if worst is None else min(worst, ratio)
    mp.mp.dps = 40
    report("B1 NUMERICAL real p >= m: h_k > 0, a_0 >= 0, a_1..a_m > 0 (320 digits), %d cases" % ncases, okB)
    report("B2 NUMERICAL L >= 0 at the nodes and (-1)^j L[nu_0..nu_j] > 0 (j >= 1); L(m^2) = 0 if p = m", okL)
    report("C1 NUMERICAL left side of (eq:toshow) >= 0 on 181 angles", okC,
           "min over all cases of min_theta / (cosh L_0 - 1) = %s" % mp.nstr(worst, 4))
    report("C2 NUMERICAL strictness: min_theta >= m!^2 a_m > 0 for y1 != y2", okStrict)


def part_D():
    # hypothesis violated: p < m.  h_k(y) may vanish or be negative for k > p; use only cases with h_k > 0.
    mp.mp.dps = 40
    found = []
    for (n, p) in [(2, mp.mpf('0.5')), (2, mp.mpf('0.9')), (3, mp.mpf('1.5')), (3, mp.mpf('1.9')), (4, mp.mpf('2.5')),
                   (4, mp.mpf('2.9')), (6, mp.mpf('4.5'))]:
        m = n - 1
        c = [mp.mpf(n - k) / n for k in range(0, m + 1)]
        worst = None
        for s1 in ['0.1', '0.4', '1', '2.5']:
            for s2 in ['0', '0.1', '0.4', '1']:
                y1, y2 = mp.mpf(s1), mp.mpf(s2)
                if y1 <= y2:
                    continue
                hv1 = [h_real(p, k, y1) for k in range(0, m + 1)]
                hv2 = [h_real(p, k, y2) for k in range(0, m + 1)]
                if not all(v > 0 for v in hv1 + hv2):
                    continue
                ch = [mp.cosh(mp.log(hv1[k] / hv2[k])) - 1 for k in range(0, m + 1)]
                best = min(c[0] * ch[0] + 2 * sum(c[k] * ch[k] * mp.cos(k * mp.pi * g / 180) for k in range(1, m + 1))
                           for g in range(181))
                rel = best / ch[0]
                if worst is None or rel < worst[0]:
                    worst = (rel, s1, s2)
        found.append((n, p, worst))
    txt = "; ".join("n=%d p=%s: %s" % (n, mp.nstr(p, 3),
                                         ("min/(cosh L_0-1)=%s at y=(%s,%s)" % (mp.nstr(w[0], 3), w[1], w[2])) if w else "h_k changes sign")
                    for (n, p, w) in found)
    print("INFO  D  p < m (hypothesis violated): " + txt)


def u_real(p, kappa, y):
    return mp.exp((p - kappa) * y) * F21(-p, kappa - p, kappa + 1, mp.exp(-2 * y))


def part_E():
    random.seed(20261226)
    ok = True
    ntests = 0
    for trial in range(12):
        mp.mp.dps = 320
        p = mp.mpf(random.choice(['1', '1.3', '2', '2.5', '3.75', '5']))
        y2 = mp.mpf(random.choice(['0.15', '0.5', '1']))
        y1 = y2 + mp.mpf(random.choice(['0.2', '1', '2']))
        J = random.randint(3, 7)
        kap = sorted([mp.mpf(random.randint(1, 999)) / 1000 * p for _ in range(J + 1)])
        if len(set(kap)) < J + 1:
            continue
        nodes = [k * k for k in kap]
        L = [mp.log(u_real(p, k, y1) / u_real(p, k, y2)) for k in kap]
        dd = divided_differences(nodes, L)
        ntests += 1
        if min(L) <= 0:
            ok = False
        for j in range(1, J + 1):
            if not ((-1) ** j * dd[j] > 0):
                ok = False
    mp.mp.dps = 40
    report("E  NUMERICAL (-1)^j L[nu_0..nu_j] > 0 and L > 0 at random nodes nu = kappa^2 < p^2 (%d node sets, order up to 7)" % ntests, ok)


def self_test():
    # the two evaluations of 2F1 agree (60 digits), and the series agrees with the integral (eq:hk) at y = 0.1
    mp.mp.dps = 60
    worst = mp.mpf(0)
    for (a, b, c, z) in [(-2.5, -1.5, 2, 0.3), (-7.3, -4.3, 4, 0.44), (-3, 1.5, 5.5, 0.2)]:
        v1 = mp.hyp2f1(a, b, c, z)
        v2 = hyp_direct(a, b, c, z)
        worst = max(worst, abs(v1 - v2) / abs(v1))
    mp.mp.dps = 30
    for (p, k) in [(mp.mpf('2.5'), 1), (mp.mpf('4.3'), 3)]:
        y = mp.mpf('0.1')
        ser = (-1) ** k * mp.rf(-p, k) / mp.factorial(k) * mp.exp((p - k) * y) * hyp_direct(-p, k - p, k + 1, mp.exp(-2 * y))
        integ = (-1) ** k * mp.quad(lambda t: (2 * mp.cosh(y) - 2 * mp.cos(t)) ** p * mp.cos(k * t), mp.linspace(0, mp.pi, 9)) / mp.pi
        worst = max(worst, abs(ser - integ) / abs(integ))
    mp.mp.dps = 40
    report("0  self-test of the direct summation of 2F1", worst < mp.mpf(10) ** (-25), "max rel. err %s" % mp.nstr(worst, 3))


if __name__ == "__main__":
    self_test()
    part_BC()
    part_D()
    part_E()
    print("ALL PASS" if OK else "SOME FAILED")
    sys.exit(0 if OK else 1)
