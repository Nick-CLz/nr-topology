"""
N3-slack_d_chain.py -- step 2 and step 3 of notes/NEGATIVE-SHIFTS-handoff.md with the true functions.

Usage:  python3 N3-slack_d_chain.py M_LO M_HI [NRANDOM [SUB NSUB]]
        (SUB NSUB: only the pairs with index = SUB mod NSUB, to keep one run of a large m at about a minute)

For every m in [M_LO, M_HI] and every pair C_1 > C_2 > 0 of a fixed list (exact rationals; regimes: both below 2,
C_2 < 2 < C_1, both above 2, C -> 0, C -> 2 from both sides, C_1 = 2 or C_2 = 2 exactly, tiny tau, huge tau) plus NRANDOM
random pairs, the script evaluates

   tau, q, p, L_k (exact rational g_k, then log), Lambda_k, Del_k = L_k - Lambda_k (m-k odd: even solution g_e(.;k^2) below 2),
   B, B_k, slack = cosh(m tau) - cosh(Lambda_0), disc = 2 sum_{0<k<m, m-k odd} c_k (cosh L_k - cosh Lambda_k), S = slack - disc

and tests every link (X <= Y is recorded with the relative margin (Y - X)/|Y|):

   i0   tau = q + p,  B + lam q = m tau                                  (identities)
   a2   0 <= Lambda_k <= L_k for all k;  Lambda_k < L_k iff (m-k odd and C_2 < 2)
   i2   Del_k < q  (m-k odd, q > 0)                                       [fact (a): d < 1]
   i3   L_k <= B_k = mu_k q + (m-k) p  for all k,  B_k <= B,  Lambda_0 <= L_0 <= B   [fact (b)]
   e1   cosh L_k - cosh Lambda_k <= Del_k sinh L_k <= q sinh L_k <= q sinh B_k        (mean value, fact (a), fact (b))
   e2   sinh B_k <= (B_k/B) sinh B
   e3   slack >= E2 := cosh(B + lam q) - cosh B
   e4   E2 >= E1 := (sinh B/B) lam q (B + lam q/2)                         (Taylor)
   e5   disc <= (2 q sinh B/B)(q Sig1 + p Sig2)   and   S >= T := (q sinh B/B)[q br1 + p br2]   (exact Sig1, Sig2)
   e6   T >= T' := the same with Sig1, Sig2 replaced by the bound m^2(2m+3)/(12(m+1)); T' > 0 for m >= 7 when q > 0
   S    S > 0;   if q = 0:  S = cosh(m tau) - cosh(L_0) > 0 and disc = 0
   V    V - F_n - M - S = 2 sum c_k (cosh L_k - cosh Lambda_k)(1 + cos k theta) >= 0 at 7 angles (numerical identity)

Precision: all quantities are computed at D and at D + 50 digits (D starts at 70) and D is raised until S, every Del_k and
every margin q - Del_k agree to 30 significant digits; so tiny positive quantities (e.g. Del_k ~ 1e-700 near C = 2) are resolved.
"""
import os
import sys
import random
import importlib.util
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("n3lib", os.path.join(HERE, "N3-slack_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)
import mpmath as mp

F = Fraction
TWO = F(2)


def sig(m):
    n = m + 1
    s1 = F(0)
    s2 = F(0)
    for k in range(1, m):
        if (m - k) % 2 == 1:
            s1 += F(n - k, n) * lib.mu(m, k)
            s2 += F(n - k, n) * (m - k)
    return s1, s2


def chain(m, C1, C2):
    """all quantities at the current mp precision.  Returns a dict."""
    n = m + 1
    out = {}
    below = C2 < 2
    above = C1 > 2
    Chi = min(C1, TWO)
    Cmid = max(C2, TWO)
    tau = lib.log_ratio(C1, C2)
    q = lib.log_ratio(Chi, C2) if below else mp.mpf(0)
    p = lib.log_ratio(C1, Cmid) if above else mp.mpf(0)
    g1 = [lib.gk_exact(m, k, C1)[0] for k in range(m + 1)]
    g2 = [lib.gk_exact(m, k, C2)[0] for k in range(m + 1)]
    ghi = [lib.gk_exact(m, k, Chi)[0] for k in range(m + 1)] if below else None
    gmid = [lib.gk_exact(m, k, Cmid)[0] for k in range(m + 1)] if above else None
    L = [lib.log_ratio(g1[k], g2[k]) for k in range(m + 1)]
    Lam = []
    Del = []
    for k in range(m + 1):
        if (m - k) % 2 == 0 or not below:
            Lam.append(L[k])
            Del.append(mp.mpf(0))
            continue
        ge_hi = lib.eo(m, F(k * k), Chi, 0)[0]
        ge_lo = lib.eo(m, F(k * k), C2, 0)[0]
        lamA = mp.log1p((ge_hi - ge_lo) / ge_lo)                 # int_{C2}^{Chi} b_e dC/C
        lamB = lib.log_ratio(g1[k], gmid[k]) if above else mp.mpf(0)
        Lam.append(lamA + lamB)
        x = lib.mpq(ghi[k] / g2[k]) * ge_lo / ge_hi - 1          # (g_o(Chi)/g_o(C2)) / (g_e(Chi)/g_e(C2)) - 1
        Del.append(mp.log1p(x))
    mu = [lib.mu(m, k) for k in range(m + 1)]
    mu0 = lib.mpq(mu[0])
    lam = m - mu0
    B = mu0 * q + m * p
    Bk = [lib.mpq(mu[k]) * q + (m - k) * p for k in range(m + 1)]
    ck = [lib.mpq(F(n - k, n)) for k in range(m + 1)]
    # m tau - L_0 from exact rationals:  log( (g_0(C2)/C2^m) / (g_0(C1)/C1^m) )
    gap0 = lib.log_ratio(g2[0] / C2 ** m, g1[0] / C1 ** m)
    gapL = gap0 + Del[0]                                          # m tau - Lambda_0
    mt = m * tau
    slack = 2 * mp.sinh(mt - gapL / 2) * mp.sinh(gapL / 2)
    O = [k for k in range(1, m) if (m - k) % 2 == 1]
    cd = {k: 2 * mp.sinh((L[k] + Lam[k]) / 2) * mp.sinh(Del[k] / 2) for k in O}      # cosh L_k - cosh Lambda_k
    disc = 2 * mp.fsum(ck[k] * cd[k] for k in O)
    S = slack - disc
    out.update(tau=tau, q=q, p=p, L=L, Lam=Lam, Del=Del, B=B, Bk=Bk, lam=lam, slack=slack, disc=disc, S=S, cd=cd, O=O,
               gap0=gap0, mt=mt, ck=ck, below=below, above=above)
    return out


def evaluate(m, C1, C2):
    """chain() with precision control; returns (dict at the higher precision, digits used)."""
    D = 70
    prev = None
    tol = mp.mpf(10) ** (-30)
    while True:
        mp.mp.dps = D
        a = chain(m, C1, C2)
        mp.mp.dps = D + 50
        b = chain(m, C1, C2)
        ok = abs(a["S"] - b["S"]) <= tol * abs(b["S"])
        if ok:
            for k in range(m + 1):
                da, db = a["Del"][k], b["Del"][k]
                if db == 0 and da == 0:
                    if (m - k) % 2 == 1 and b["below"]:
                        ok = False            # a true Del_k is never exactly 0 here: not resolved
                        break
                    continue
                if abs(da - db) > tol * abs(db):
                    ok = False
                    break
                if (m - k) % 2 == 1 and b["below"]:
                    ma, mb = a["q"] - da, b["q"] - db
                    if mb == 0 or abs(ma - mb) > mp.mpf(10) ** (-20) * abs(mb):
                        ok = False
                        break
                    la, lb = a["Lam"][k], b["Lam"][k]
                    if lb == 0 and k < m or abs(la - lb) > mp.mpf(10) ** (-20) * abs(lb):
                        ok = False
                        break
        if ok:
            return b, D + 50
        D = 2 * D + 40
        if D > 20000:
            raise RuntimeError("precision limit: m=%d C1=%s C2=%s" % (m, C1, C2))


def pairs(m, nrand, rng):
    e = lambda j: F(1, 10 ** j)
    near = [6, 9, 12] if m <= 60 else [2, 3, 3]
    n6, n9, n12 = (e(j) for j in near)
    P = []
    # both below 2
    P += [("below", F(6, 5), F(3, 10)), ("below", F(19, 10), F(1)), ("below", F(1, 50), F(1, 100)), ("below ->2-", TWO - n6, F(3, 2)),
          ("below ~1/m", F(34, 10 * m), F(17, 10 * m)), ("below ~1/m", F(1, m) * F(1001, 1000), F(1, m)), ("below C1=2", TWO, F(1, 2)),
          ("below C1=2", TWO, TWO - e(3)), ("below ->2-", TWO - n9, F(199, 100)), ("below ->2-", TWO - n12, TWO - n6)]
    # mixed
    P += [("mixed", F(21, 10), F(19, 10)), ("mixed", F(4), F(1)), ("mixed ->2", TWO + n9, TWO - n9), ("mixed", F(100), F(1, 100)),
          ("mixed", F(10 ** 6), F(1999, 1000)), ("mixed ->2", TWO + n12, F(3, 2)), ("mixed ->2", F(50), TWO - n12),
          ("mixed ~1/m", F(3), F(17, 10 * m))]
    # both above 2
    P += [("above C2=2", F(3), TWO), ("above C2=2", TWO + n9, TWO), ("above ->2+", TWO + 2 * n9, TWO + n9), ("above", F(50), F(5)),
          ("above", F(10 ** 9), F(10 ** 3)), ("above", F(22, 10), F(21, 10))]
    # C -> 0
    P += [("C->0", 2 * e(12), e(12)), ("C->0", e(6), e(30)), ("C->0 tiny tau", e(8) * (1 + e(10)), e(8)), ("C->0", F(1), e(20))]
    # tiny tau
    t15 = 1 + e(15)
    P += [("tiny tau", F(1, 20) * t15, F(1, 20)), ("tiny tau", F(7, 10) * t15, F(7, 10)), ("tiny tau ~1/m", F(17, 10 * m) * t15, F(17, 10 * m)),
          ("tiny tau", F(199, 100) * t15, F(199, 100)), ("tiny tau C2=2", TWO * t15, TWO), ("tiny tau across 2", TWO + e(15), TWO - e(15) if m <= 60 else TWO - e(3)),
          ("tiny tau C1=2", TWO, TWO * (1 - e(15)) if m <= 60 else TWO * (1 - e(3)))]
    # huge tau
    P += [("huge tau", F(3, 2), e(40)), ("huge tau", F(10 ** 40), e(40)), ("huge tau", F(10 ** 50), F(19, 10)), ("huge tau C1=2", TWO, e(100))]
    for _ in range(nrand):
        r = rng.random()
        if r < 0.5:      # C2 below 2, log-uniform; tau log-uniform
            C2 = F(int(10 ** rng.uniform(-4, 0.30102) * 10 ** 8), 10 ** 8)
            t = 10 ** rng.uniform(-6, 1)
        elif r < 0.75:   # C2 ~ c/m
            C2 = F(int(rng.uniform(0.2, 6) / m * 10 ** 8), 10 ** 8)
            t = 10 ** rng.uniform(-3, 0.7)
        elif r < 0.9:    # close to 2 from below
            C2 = TWO - F(int(10 ** rng.uniform(-4, -0.5) * 10 ** 8), 10 ** 8)
            t = 10 ** rng.uniform(-4, 0.5)
        else:            # above 2
            C2 = TWO + F(int(10 ** rng.uniform(-4, 2) * 10 ** 8), 10 ** 8)
            t = 10 ** rng.uniform(-4, 1)
        if C2 <= 0:
            continue
        C1 = C2 * (1 + F(int((mp.e ** t - 1) * 10 ** 10) + 1, 10 ** 10))
        P.append(("random", C1, C2))
    return P


class Rec:
    def __init__(self):
        self.min = {}
        self.viol = []

    def le(self, name, X, Y, info, tol, strict=False):
        """record X <= Y"""
        if Y == 0 and X == 0:
            marg = mp.mpf(0)
        else:
            marg = (Y - X) / max(abs(Y), abs(X))
        if name not in self.min or marg < self.min[name][0]:
            self.min[name] = (marg, info)
        if marg < -tol or (strict and not marg > 0):
            self.viol.append((name, info, marg))


def run_pair(m, lab, C1, C2, rec, s1, s2, summary):
    r, D = evaluate(m, C1, C2)
    mp.mp.dps = D
    tol = mp.mpf(10) ** (-(D - 25))
    info = (m, lab, str(C1) if len(str(C1)) < 40 else "%.6e" % float(C1), str(C2) if len(str(C2)) < 40 else "%.6e" % float(C2))
    tau, q, p, L, Lam, Del, B, Bk, lam = r["tau"], r["q"], r["p"], r["L"], r["Lam"], r["Del"], r["B"], r["Bk"], r["lam"]
    O = r["O"]
    n = m + 1
    # i0
    rec.le("i0 tau=q+p", abs(tau - q - p), tol * tau, info, tol)
    rec.le("i0 B+lam q=m tau", abs(B + lam * q - m * tau), tol * m * tau, info, tol)
    # a2
    for k in range(m + 1):
        odd = (m - k) % 2 == 1
        if k < m:
            # Lambda_k > 0 strictly for k < m (b_e(.;k^2) > 0 below 2, beta_k > 0 above 2); recorded: Lambda_k / tau
            rec.le("a2 0<Lambda_k (recorded: Lambda_k/tau)", mp.mpf(0), Lam[k] / tau, info + (k,), 0)
            lt = Lam[k] / tau
            if "a2 min Lambda_k/tau" not in rec.min or lt < rec.min["a2 min Lambda_k/tau"][0]:
                rec.min["a2 min Lambda_k/tau"] = (lt, info + (k,))
            if not Lam[k] > 0:
                rec.viol.append(("a2 Lambda_k>0", info + (k,), Lam[k]))
        else:
            if Lam[k] != 0 or L[k] != 0:
                rec.viol.append(("a2 L_m=Lambda_m=0", info, Lam[k]))
        if odd and r["below"]:
            if not Del[k] > 0:
                rec.viol.append(("a2 Lambda_k<L_k strictly", info + (k,), Del[k]))
            # consistency of the two evaluations of Lambda_k
            rec.le("a2 L_k-Lambda_k=Del_k (consistency)", abs(L[k] - Lam[k] - Del[k]), mp.mpf(10) ** (-(D - 60)) * max(L[k], mp.mpf(10) ** (-D)), info + (k,), 0)
            rec.le("i2 Del_k<q", Del[k], q, info + (k,), tol, strict=True)
        else:
            if Del[k] != 0:
                rec.viol.append(("a2 equality case", info + (k,), Del[k]))
        rec.le("i3 L_k<=B_k", L[k], Bk[k], info + (k,), tol)
        rec.le("i3 B_k<=B", Bk[k], B, info + (k,), tol)
    rec.le("i3 Lambda_0<=L_0", Lam[0], L[0], info, tol)
    rec.le("i3 L_0<=B", L[0], B, info, tol)
    if not r["gap0"] > 0:
        rec.viol.append(("i3 L_0<m tau", info, r["gap0"]))
    g0 = r["gap0"] / (m * tau)
    if "i3 min (m tau-L_0)/(m tau)" not in rec.min or g0 < rec.min["i3 min (m tau-L_0)/(m tau)"][0]:
        rec.min["i3 min (m tau-L_0)/(m tau)"] = (g0, info)
    slack, disc, S = r["slack"], r["disc"], r["S"]
    if q > 0:
        shB = mp.sinh(B)
        for k in O:
            cd = r["cd"][k]
            rec.le("e1 cosh L-cosh Lam<=Del sinh L", cd, Del[k] * mp.sinh(L[k]), info + (k,), tol)
            rec.le("e1 Del sinh L<=q sinh L", Del[k] * mp.sinh(L[k]), q * mp.sinh(L[k]), info + (k,), tol)
            rec.le("e1 q sinh L<=q sinh B_k", q * mp.sinh(L[k]), q * mp.sinh(Bk[k]), info + (k,), tol)
            rec.le("e2 sinh B_k<=(B_k/B) sinh B", mp.sinh(Bk[k]), Bk[k] / B * shB, info + (k,), tol)
        E2 = 2 * mp.sinh(B + lam * q / 2) * mp.sinh(lam * q / 2)
        E1 = shB / B * lam * q * (B + lam * q / 2)
        rec.le("e3 slack>=cosh(B+lam q)-cosh B", E2, slack, info, tol)
        rec.le("e4 Taylor", E1, E2, info, tol)
        s1q, s2q = lib.mpq(s1), lib.mpq(s2)
        rec.le("e5 disc<=(2q sinh B/B)(q Sig1+p Sig2)", disc, 2 * q * shB / B * (q * s1q + p * s2q), info, tol)
        mu0 = lib.mu(m, 0)
        br1 = lib.mpq((m * m - mu0 * mu0) / 2 - 2 * s1)
        br2 = lib.mpq(m * (m - mu0) - 2 * s2)
        T = q * shB / B * (q * br1 + p * br2)
        rec.le("e5 S>=T (exact brackets)", T, S, info, tol)
        HH = F(m * m * (2 * m + 3), 12 * (m + 1))
        br1b = lib.mpq((m * m - mu0 * mu0) / 2 - 2 * HH)
        br2b = lib.mpq(m * (m - mu0) - 2 * HH)
        Tb = q * shB / B * (q * br1b + p * br2b)
        rec.le("e6 T>=T' (bound brackets)", Tb, T, info, tol)
        if m >= 7:
            rec.le("e6 T'>0 (m>=7)", mp.mpf(0), Tb, info, tol, strict=True)
        rec.le("S>=T'", Tb, S, info, tol)
        if T > 0:
            summary["minS_T"] = min(summary.get("minS_T", mp.inf), S / T)
    else:
        if disc != 0:
            rec.viol.append(("q=0: disc=0", info, disc))
        s_alt = 2 * mp.sinh((m * tau + L[0]) / 2) * mp.sinh(r["gap0"] / 2)
        rec.le("q=0: S=cosh(m tau)-cosh(L_0)", abs(S - s_alt), tol * abs(S), info, tol)
    rec.le("S>0", mp.mpf(0), S, info, tol, strict=True)
    rec.le("slack>0", mp.mpf(0), slack, info, tol, strict=True)
    ratio = S / slack
    if ratio < summary.get("minS_slack", (mp.inf,))[0]:
        summary["minS_slack"] = (ratio, info)
    summary["maxD"] = max(summary.get("maxD", 0), D)
    # identity for V at a few angles (numerical)
    ck = r["ck"]
    for th in (mp.mpf(0), mp.pi, mp.pi / 3, mp.mpf(1), mp.mpf("2.5"), 2 * mp.pi / n, mp.mpf("0.01")):
        # everything relative to cosh(m tau): the terms are divided by cosh(m tau) to keep the numbers finite
        ch = mp.cosh(m * tau)
        V = 1 + 2 * mp.fsum(ck[k] * (mp.cosh(L[k]) / ch) * mp.cos(k * th) for k in range(1, m + 1))
        Fn = (1 + 2 * mp.fsum(ck[k] * mp.cos(k * th) for k in range(1, m + 1))) / ch
        M = ((mp.cosh(Lam[0]) - 1) + 2 * mp.fsum(ck[k] * (mp.cosh(Lam[k]) - 1) * mp.cos(k * th) for k in range(1, m + 1))) / ch
        Rm = 2 * mp.fsum(ck[k] * r["cd"][k] * (1 + mp.cos(k * th)) for k in O) / ch
        rec.le("V identity (relative to cosh m tau)", abs(V - Fn - M - S / ch - Rm), mp.mpf(10) ** (-(D - 30)), info, 0)
        if Rm < 0:
            rec.viol.append(("V>=F_n+M+S", info, Rm))
    return S, slack, D


def main():
    mlo = int(sys.argv[1])
    mhi = int(sys.argv[2])
    nrand = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    sub = int(sys.argv[4]) if len(sys.argv) > 5 else 0
    nsub = int(sys.argv[5]) if len(sys.argv) > 5 else 1
    rng = random.Random(1000 + mlo)
    total_viol = 0
    npairs = 0
    glob = {}
    for m in range(mlo, mhi + 1):
        rec = Rec()
        summary = {}
        s1, s2 = sig(m)
        P = pairs(m, nrand, rng)
        P = [pr for i, pr in enumerate(P) if i % nsub == sub]
        for lab, C1, C2 in P:
            assert C1 > C2 > 0
            run_pair(m, lab, C1, C2, rec, s1, s2, summary)
            npairs += 1
        ms = summary["minS_slack"]
        print("m=%3d: %d pairs, max digits %d, min S/slack = %s (%s C1=%s C2=%s), min S/T = %s, violations: %d"
              % (m, len(P), summary["maxD"], mp.nstr(ms[0], 6), ms[1][1], ms[1][2], ms[1][3], mp.nstr(summary.get("minS_T", mp.nan), 6), len(rec.viol)))
        for vname, vinfo, vm in rec.viol[:12]:
            print("    VIOLATION %s at %s: %s" % (vname, vinfo, mp.nstr(vm, 8)))
        total_viol += len(rec.viol)
        for name, (marg, info) in rec.min.items():
            if name not in glob or marg < glob[name][0]:
                glob[name] = (marg, info)
    print("smallest relative margins over m = %d..%d (%d pairs):" % (mlo, mhi, npairs))
    for name in sorted(glob):
        marg, info = glob[name]
        print("   %-42s %12s   at %s" % (name, mp.nstr(marg, 4), info))
    print("CHAIN m=%d..%d" % (mlo, mhi), "ALL OK" if total_viol == 0 else "VIOLATIONS: %d" % total_viol)
    sys.exit(0 if total_viol == 0 else 1)


if __name__ == "__main__":
    main()
