"""
N3-slack_c_dfact.py -- fact (a) of step 3 of notes/NEGATIVE-SHIFTS-handoff.md:

      0 < d := b_o - b_e < 1   on 0 < C < 2   for every real nu <= m^2.

Usage:  python3 N3-slack_c_dfact.py PART      PART = 1 (m = 1..20), 2 (m = 21..40), 3 (m = 41..60),
                                              4 (m = 80, 100, 127, 200, 500 and special tests)

For each (m, nu, C), with g_e, g_o, C g_e', C g_o' from N3-slack_lib.eo_safe (45 controlled digits):
  D1  g_e >= 1 and g_o > 0, b_e >= 0 (b_e > 0 if nu < m^2, b_e = 0 if nu = m^2), b_o > 0
  D2  d computed in two ways: d_der = b_o - b_e (derivatives) and d_W = C (1-C^2/4)^(m-1/2)/(g_e g_o) (Wronskian);
      they must agree (absolute 1e-38 relative to max(1,b_o)); d_W is free of cancellation
  D3  0 < d_W < 1;  the margin (1 - d)/C^2 is recorded (limit at C -> 0: (2m^2+2m-1-2nu)/12 >= (2m-1)/12)
  D4  the barrier quantity of the handoff: 2 zeta b_e + 2m - 1 > 0
  D5  independent proof of d < 1 (mine, see the report): g_e >= 1 and g_o >= I(C) := int_0^C (1-s^2/4)^(m-1/2) ds
      > C (1-C^2/4)^(m-1/2), hence d <= C W / I < 1.  Tested: g_o >= I(C) (equality iff nu = m^2), I > C W.
      I(C) is evaluated as g_o(C; m^2) and compared with numerical quadrature at three points per m.
  D6  start at C -> 0: (1-d)/C^2 at C = 1e-12 against (2m^2+2m-1-2nu)/12
PART 4 also: sensitivity (the statement must FAIL for nu > m^2 + m - 1/2 near C = 0; and what happens for m^2 < nu < m^2+m-1/2).
"""
import os
import sys
import importlib.util
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("n3lib", os.path.join(HERE, "N3-slack_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)
import mpmath as mp

mp.mp.dps = 50
part = int(sys.argv[1]) if len(sys.argv) > 1 else 1
bad = 0
stats = {"n": 0, "min_margin_ratio": None, "max_d": mp.mpf(0), "max_d_at": None, "min_1md_over_C2": None,
         "max_agree": mp.mpf(0), "min_go_over_I": None, "min_ge": None}


def Cgrid(m):
    F = Fraction
    g = [F(1, 10 ** 12), F(1, 10 ** 6), F(1, 1000), F(1, 100), F(1, 10), F(1, m), F(17, 10 * m), F(1, 2), F(1), F(7, 5),
         F(3, 2), F(19, 10), F(199, 100), F(2) - F(1, 10 ** 6), F(2) - F(1, 10 ** 12)]
    # 1/sqrt(m) rationally
    g.append(F(int(1000 / m ** 0.5), 1000))
    return sorted(set(c for c in g if 0 < c < 2))


def nus(m, full):
    F = Fraction
    out = [F(k * k) for k in range(0, m + 1)] if full else [F(k * k) for k in sorted(set([0, 1, 2, m // 3, m // 2, m - 2, m - 1, m]))]
    out += [F(m * m) - F(1, 10 ** 9), F(m * m) - F(1, 3), F(m * m) - F(m, 2), F(2 * m * m, 3), F(m * m, 7), F(1, 3),
            -F(1), -F(m * m), -F(10 * m * m)]
    return sorted(set(n_ for n_ in out if n_ <= m * m))


_I = {}
EPS = mp.mpf(10) ** (-40)


def Iint(m, C):
    """I(C) = int_0^C (1 - s^2/4)^(m-1/2) ds.  For nu = m^2 the ODE gives g_o' = (1-C^2/4)^(m-1/2), so I(C) = g_o(C; m^2);
    this identity is itself compared with numerical quadrature for three values of C per m (check_I below)."""
    key = (m, C)
    if key not in _I:
        _I[key] = lib.eo_safe(m, Fraction(m * m), C, 1, 45)[0]
    return _I[key]


def check_I(m):
    global bad
    for C in (Fraction(1, 2), Fraction(3, 2), Fraction(199, 100)):
        Cq = lib.mpq(C)
        f = lambda s: (1 - s * s / 4) ** (m - mp.mpf(1) / 2)
        qd = mp.quad(f, mp.linspace(0, Cq, 9))
        if abs(qd / Iint(m, C) - 1) > mp.mpf(10) ** (-35):
            bad += 1
            print("check_I FAIL", m, C, mp.nstr(qd / Iint(m, C) - 1, 5))


def test(m, nu, C, record=True):
    global bad
    ge, dge = lib.eo_safe(m, nu, C, 0, 45)
    go, dgo = lib.eo_safe(m, nu, C, 1, 45)
    Cq = lib.mpq(C)
    v = lib.mpq(Fraction(m * m) - nu)
    zeta = 4 / Cq ** 2 - 1
    ok = True
    # D1
    if not (ge >= 1 - EPS and go > 0):
        ok = False
    be = dge / ge
    bo = dgo / go
    if nu == m * m:
        if dge != 0:
            ok = False
    else:
        if not be > 0:
            ok = False
    if not bo > 0:
        ok = False
    # D2
    W = lib.wronskian(m, C)
    dW = Cq * W / (ge * go)
    dder = bo - be
    agree = abs(dder - dW) / max(1, abs(bo))
    if agree > mp.mpf(10) ** (-38):
        ok = False
    # D3
    if not (0 < dW < 1):
        ok = False
    # D4
    if not (2 * zeta * be + 2 * m - 1 > 0):
        ok = False
    # D5
    I = Iint(m, C)
    r5 = go / I
    if not (r5 >= 1 - EPS) or not (I > Cq * W):
        ok = False
    if nu == m * m and abs(r5 - 1) > EPS:
        ok = False
    if nu < m * m and not (r5 > 1):
        ok = False
    if not ok:
        bad += 1
        print("FAIL m=%d nu=%s C=%s  ge=%s go=%s be=%s bo=%s dW=%s dder=%s" % (m, nu, C, mp.nstr(ge, 8), mp.nstr(go, 8), mp.nstr(be, 8), mp.nstr(bo, 8), mp.nstr(dW, 12), mp.nstr(dder, 12)))
    if record:
        stats["n"] += 1
        one_md = 1 - dW
        lim = lib.mpq(Fraction(2 * m * m + 2 * m - 1) - 2 * nu) / 12
        r = one_md / Cq ** 2
        if stats["min_1md_over_C2"] is None or r < stats["min_1md_over_C2"][0]:
            stats["min_1md_over_C2"] = (r, m, nu, C)
        rr = r / lim
        if stats["min_margin_ratio"] is None or rr < stats["min_margin_ratio"][0]:
            stats["min_margin_ratio"] = (rr, m, nu, C)
        if dW > stats["max_d"]:
            stats["max_d"] = dW
            stats["max_d_at"] = (m, nu, C)
        stats["max_agree"] = max(stats["max_agree"], agree)
        if stats["min_go_over_I"] is None or r5 < stats["min_go_over_I"][0]:
            stats["min_go_over_I"] = (r5, m, nu, C)
        if stats["min_ge"] is None or ge < stats["min_ge"][0]:
            stats["min_ge"] = (ge, m, nu, C)
    return dW, be, bo


if part in (1, 2, 3):
    ms = {1: range(1, 21), 2: range(21, 41), 3: range(41, 61)}[part]
    for m in ms:
        check_I(m)
        for nu in nus(m, full=(m <= 12 or m in (29, 30, 59, 60))):
            for C in Cgrid(m):
                test(m, nu, C)
        # D6: start
        for nu in [Fraction(0), Fraction(m * m), Fraction((m - 1) ** 2), -Fraction(m * m)]:
            C = Fraction(1, 10 ** 12)
            dW, be, bo = test(m, nu, C, record=False)
            lim = lib.mpq(Fraction(2 * m * m + 2 * m - 1) - 2 * nu) / 12
            val = (1 - dW) / lib.mpq(C) ** 2
            if abs(val / lim - 1) > mp.mpf(10) ** (-15):
                bad += 1
                print("D6 FAIL", m, nu, mp.nstr(val, 20), mp.nstr(lim, 20))
else:
    for m in (80, 100, 127, 200, 500):
        check_I(m)
        nulist = [Fraction(0), Fraction(1), Fraction((m // 2) ** 2), Fraction((m - 1) ** 2), Fraction(m * m), Fraction(m * m) - Fraction(1, 3), Fraction(m * m, 5), -Fraction(m * m)]
        Cl = [Fraction(1, 10 ** 12), Fraction(1, 1000), Fraction(1, m), Fraction(17, 10 * m), Fraction(int(1000 / m ** 0.5), 1000), Fraction(1, 2), Fraction(1), Fraction(3, 2), Fraction(19, 10), Fraction(2) - Fraction(1, 10 ** 6)]
        for nu in nulist:
            for C in Cl:
                test(m, nu, C)
    # very negative nu (few points; the connection branch needs a lot of precision there)
    for m, nu, C in [(7, -Fraction(10 ** 4), Fraction(1, 100)), (7, -Fraction(10 ** 4), Fraction(1)), (7, -Fraction(10 ** 4), Fraction(19, 10)),
                     (29, -Fraction(10 ** 5), Fraction(1, 1000)), (29, -Fraction(10 ** 5), Fraction(7, 5)), (29, -Fraction(10 ** 5), Fraction(199, 100)),
                     (60, -Fraction(10 ** 6), Fraction(1, 10)), (60, -Fraction(10 ** 6), Fraction(13, 10))]:
        test(m, nu, C)
    # the identity d_der = d_W where d is far below 1e-45: fixed high precision (1500 digits), relative comparison
    print("relative agreement of d_der = b_o - b_e with d_W = C W/(g_e g_o) where d is tiny (1500 digits):")
    for m, nu, C in [(19, Fraction(361), Fraction(2) - Fraction(1, 10 ** 12)), (19, Fraction(324), Fraction(2) - Fraction(1, 10 ** 12)),
                     (29, Fraction(784), Fraction(2) - Fraction(1, 10 ** 6)), (29, Fraction(0), Fraction(2) - Fraction(1, 10 ** 6)),
                     (60, Fraction(49), Fraction(199, 100)), (60, Fraction(3600), Fraction(2) - Fraction(1, 10 ** 12)),
                     (30, Fraction(2701, 3), Fraction(2) - Fraction(1, 10 ** 9))]:
        mp.mp.dps = 1500
        ge, dge = lib.eo(m, nu, C, 0)
        go, dgo = lib.eo(m, nu, C, 1)
        dder = dgo / go - dge / ge
        dW = lib.mpq(C) * lib.wronskian(m, C) / (ge * go)
        relerr = abs(dder / dW - 1)
        mp.mp.dps = 50
        print("   m=%d nu=%s C=2-%s: d_W = %s, |d_der/d_W - 1| = %s" % (m, nu, mp.nstr(lib.mpq(2 - C), 3), mp.nstr(dW, 10), mp.nstr(relerr, 3)))
        if not (dder > 0) or relerr > mp.mpf(10) ** (-40):
            bad += 1
            print("   FAIL")
    # dense scan in C for a few (m, nu): look for the largest d and the smallest (1-d)/C^2
    print("dense scans (400 points C = 0.005 i, i = 1..399):")
    for m, nu in [(7, Fraction(49)), (7, Fraction(36)), (7, Fraction(0)), (29, Fraction(841)), (29, Fraction(784)), (29, Fraction(0)), (30, Fraction(900)), (30, Fraction(1)),
                  (60, Fraction(3600)), (60, Fraction(59 * 59)), (60, Fraction(0))]:
        mx = mp.mpf(0)
        mn = None
        for i in range(1, 400):
            C = Fraction(i, 200)
            dW, be, bo = test(m, nu, C, record=False)
            mx = max(mx, dW)
            r = (1 - dW) / lib.mpq(C) ** 2
            if mn is None or r < mn[0]:
                mn = (r, C)
        lim = lib.mpq(Fraction(2 * m * m + 2 * m - 1) - 2 * nu) / 12
        print("   m=%d nu=%s: max d = %s (at the smallest C), min (1-d)/C^2 = %s at C = %s   [limit at 0: %s; value 1/4 at C = 2]"
              % (m, nu, mp.nstr(mx, 12), mp.nstr(mn[0], 10), mn[1], mp.nstr(lim, 10)))
    # sensitivity: nu > m^2
    print("sensitivity (outside the claimed range nu <= m^2):")
    for m in (7, 29, 30):
        for dn, lab in [(Fraction(m, 2), "m^2 + m/2"), (Fraction(m) - Fraction(1, 2), "m^2 + m - 1/2"), (Fraction(m), "m^2 + m"), (Fraction(m) + Fraction(1, 2), "m^2 + m + 1/2")]:
            nu = Fraction(m * m) + dn
            worst = None
            for C in [Fraction(1, 10 ** 6), Fraction(1, 100), Fraction(1, 10), Fraction(1, 2), Fraction(1), Fraction(3, 2), Fraction(19, 10)]:
                try:
                    ge, dge = lib.eo_safe(m, nu, C, 0, 45)
                    go, dgo = lib.eo_safe(m, nu, C, 1, 45)
                except Exception as ex:
                    print("   eval problem", m, nu, C, ex)
                    continue
                d = dgo / go - dge / ge
                if worst is None or d > worst[0]:
                    worst = (d, C, dge / ge)
            print("   m=%d nu=%s (%s): max d over 7 points = 1 %s %s at C=%s (b_e there = %s)"
                  % (m, nu, lab, "+" if worst[0] > 1 else "-", mp.nstr(abs(worst[0] - 1), 6), worst[1], mp.nstr(worst[2], 6)))

print("PART %d: %d points (m, nu, C)" % (part, stats["n"]))
if stats["n"]:
    print("  largest d: 1 - %s at (m, nu, C) = %s" % (mp.nstr(1 - stats["max_d"], 8), stats["max_d_at"]))
    r, m_, nu_, C_ = stats["min_1md_over_C2"]
    print("  smallest (1-d)/C^2: %s at m=%d nu=%s C=%s" % (mp.nstr(r, 10), m_, nu_, C_))
    r, m_, nu_, C_ = stats["min_margin_ratio"]
    print("  smallest (1-d)/C^2 divided by its limit (2m^2+2m-1-2nu)/12 at C=0: %s at m=%d nu=%s C=%s" % (mp.nstr(r, 10), m_, nu_, C_))
    print("  largest |d_der - d_W| / max(1,b_o): %s" % mp.nstr(stats["max_agree"], 3))
    r, m_, nu_, C_ = stats["min_go_over_I"]
    print("  smallest g_o / int_0^C (1-s^2/4)^(m-1/2) ds: 1 + %s at m=%d nu=%s C=%s" % (mp.nstr(r - 1, 6), m_, nu_, C_))
    r, m_, nu_, C_ = stats["min_ge"]
    print("  smallest g_e: 1 + %s at m=%d nu=%s C=%s" % (mp.nstr(r - 1, 6), m_, nu_, C_))
print("DFACT PART %d" % part, "ALL OK" if bad == 0 else "FAILURES: %d" % bad)
sys.exit(0 if bad == 0 else 1)
