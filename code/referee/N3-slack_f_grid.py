"""
N3-slack_f_grid.py -- all links of step 3 on a two-dimensional grid of pairs (C_2, tau), C_1 = C_2 e^tau.

Usage:  python3 N3-slack_f_grid.py M [SUB NSUB]

Uses chain(), evaluate(), run_pair() of N3-slack_d_chain.py (same links, same precision control).  The grid:
  C_2 in {1e-3, 1e-2, c/m (c = 1/2, 1, 3/2, 2, 3, 5, 8), 0.3, 0.5, 0.8, 1, 1.2, 1.4, 1.6, 1.8, 1.9, 1.95, 1.99, 1.999, 2, 2.01, 2.5, 4, 10},
  tau in {1e-3, 1e-2, 0.03, 0.1, 0.2, 0.4, 0.7, 1, 1.5, 2.5, 4, 7}   (C_1 = C_2 * r with r a rational approximation of e^tau).
Output: number of violations of any link; the smallest S/slack, S/T (exact brackets) and S/T' (brackets with the bound) and where.
"""
import os
import sys
import importlib.util
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("n3chain", os.path.join(HERE, "N3-slack_d_chain.py"))
ch = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ch)
import mpmath as mp

F = Fraction
m = int(sys.argv[1])
sub = int(sys.argv[2]) if len(sys.argv) > 3 else 0
nsub = int(sys.argv[3]) if len(sys.argv) > 3 else 1

C2s = [F(1, 1000), F(1, 100)] + [F(c, 2 * m) for c in (1, 2, 3, 4, 6, 10, 16)] + \
      [F(3, 10), F(1, 2), F(4, 5), F(1), F(6, 5), F(7, 5), F(8, 5), F(9, 5), F(19, 10), F(39, 20), F(199, 100), F(1999, 1000),
       F(2), F(201, 100), F(5, 2), F(4), F(10)]
taus = ["0.001", "0.01", "0.03", "0.1", "0.2", "0.4", "0.7", "1", "1.5", "2.5", "4", "7"]
mp.mp.dps = 30
ratios = [F(int(mp.exp(mp.mpf(t)) * 10 ** 9), 10 ** 9) for t in taus]

rec = ch.Rec()
summary = {}
s1, s2 = ch.sig(m)
cnt = 0
idx = 0
minT = (mp.inf, None)
minTb = (mp.inf, None)
for C2 in sorted(set(C2s)):
    for t, r in zip(taus, ratios):
        idx += 1
        if idx % nsub != sub:
            continue
        C1 = C2 * r
        S, slack, D = ch.run_pair(m, "grid tau~" + t, C1, C2, rec, s1, s2, summary)
        cnt += 1
print("m=%d: %d grid pairs, max digits %d, violations of any link: %d" % (m, cnt, summary["maxD"], len(rec.viol)))
for vname, vinfo, vm in rec.viol[:20]:
    print("    VIOLATION %s at %s: %s" % (vname, vinfo, mp.nstr(vm, 8)))
ms = summary["minS_slack"]
print("   min S/slack = %s at C2=%s, %s" % (mp.nstr(ms[0], 8), ms[1][3], ms[1][1]))
print("   min S/T (exact brackets) = %s" % mp.nstr(summary.get("minS_T", mp.nan), 8))
for name in sorted(rec.min):
    marg, info = rec.min[name]
    print("   %-42s %12s   at %s" % (name, mp.nstr(marg, 4), info[1:]))
print("GRID m=%d" % m, "ALL OK" if not rec.viol else "VIOLATIONS: %d" % len(rec.viol))
sys.exit(0 if not rec.viol else 1)
