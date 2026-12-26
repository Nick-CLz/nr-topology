"""
N3-slack_g_mutations.py -- sensitivity of the tests in N3-slack_d_chain.py: deliberately FALSE variants of the links of
step 3 must be detected on the same list of pairs.  (A test that cannot fail verifies nothing.)

Usage:  python3 N3-slack_g_mutations.py M        (default M = 7; also run with 29)

Mutations (each must be violated at least once; the script prints where):
  M1  Del_k <= 0.9 q                    (true: Del_k < q, sharp as C -> 0)
  M2  L_k <= 0.99 B_k                   (true: L_k <= B_k, equality for k = m-1)
  M3  Lambda_0 >= 0.999 L_0  for odd m  /  Lambda_k = L_k for some m-k odd      (true: strict inequality below 2)
  M4  cosh(B+x) - cosh B >= (sinh B/B) x (B + x/2) * 1.01      (true without the factor; sharp as tau -> 0)
  M5  S >= 3 T                          (true: S >= T; observed minimum of S/T about 1.9 to 2.4)
  M7  the interpolated exponent built with b_o instead of b_e for m-k EVEN (wrong parity): Lambda_k <= L_k must fail
  M8  (required only for m >= 20) S with all Lambda_k replaced by 0, i.e. disc = 2 sum c_k (cosh L_k - 1): S > 0 must fail
      for some pair (so the slack argument really needs L_k - Lambda_k <= q; the crude bound is not enough)
Control (not a mutation):
  M6  the number of pairs with S <= 0.9 slack must be 0 for m >= 7  (observed minimum of S/slack: 0.926 at m = 8)
"""
import os
import sys
import random
import importlib.util
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("n3chain", os.path.join(HERE, "N3-slack_d_chain.py"))
ch = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ch)
lib = ch.lib
import mpmath as mp

F = Fraction
m = int(sys.argv[1]) if len(sys.argv) > 1 else 7
rng = random.Random(7)
P = ch.pairs(m, 10, rng)
n = m + 1
hits = {k: [] for k in ("M1", "M2", "M3", "M4", "M5", "M6", "M7", "M8")}
s1, s2 = ch.sig(m)
for lab, C1, C2 in P:
    r, D = ch.evaluate(m, C1, C2)
    mp.mp.dps = D
    tau, q, p, L, Lam, Del, B, Bk, lam = r["tau"], r["q"], r["p"], r["L"], r["Lam"], r["Del"], r["B"], r["Bk"], r["lam"]
    tag = (lab, str(C1)[:24], str(C2)[:24])
    O = r["O"]
    if q > 0:
        if any(Del[k] > mp.mpf("0.9") * q for k in range(m + 1) if (m - k) % 2 == 1):
            hits["M1"].append(tag)
        if any(L[k] > mp.mpf("0.99") * Bk[k] for k in range(m)):
            hits["M2"].append(tag)
        if m % 2 == 1 and Lam[0] < mp.mpf("0.999") * L[0]:
            hits["M3"].append(tag)
        if m % 2 == 0 and Lam[1] < mp.mpf("0.999") * L[1]:
            hits["M3"].append(tag)
        E2 = 2 * mp.sinh(B + lam * q / 2) * mp.sinh(lam * q / 2)
        E1 = mp.sinh(B) / B * lam * q * (B + lam * q / 2)
        if E2 < mp.mpf("1.01") * E1:
            hits["M4"].append(tag)
        mu0 = lib.mu(m, 0)
        br1 = lib.mpq((m * m - mu0 * mu0) / 2 - 2 * s1)
        br2 = lib.mpq(m * (m - mu0) - 2 * s2)
        T = q * mp.sinh(B) / B * (q * br1 + p * br2)
        if r["S"] < 3 * T:
            hits["M5"].append(tag)
        if r["S"] <= mp.mpf("0.9") * r["slack"]:
            hits["M6"].append(tag)
        # M7: wrong parity -- use the ODD solution for an index with m-k even
        k = 1 if (m - 1) % 2 == 0 else 2
        Chi = min(C1, F(2))
        go_hi = lib.eo(m, F(k * k), Chi, 1)[0]
        go_lo = lib.eo(m, F(k * k), C2, 1)[0]
        lamA = mp.log(go_hi / go_lo)
        lamB = lib.log_ratio(lib.gk_exact(m, k, C1)[0], lib.gk_exact(m, k, F(2))[0]) if C1 > 2 else mp.mpf(0)
        if lamA + lamB > L[k]:
            hits["M7"].append(tag)
    # M8: crude discrepancy
    crude = 2 * mp.fsum(r["ck"][k] * 2 * mp.sinh(L[k] / 2) ** 2 for k in O)
    if r["slack"] - crude <= 0:
        hits["M8"].append(tag)

bad = 0
print("m = %d, %d pairs" % (m, len(P)))
for k in sorted(hits):
    if k == "M6":
        print("  M6 (control): S <= 0.9 slack at %d pairs" % len(hits[k]))
        if m >= 7 and hits[k]:
            bad += 1
        continue
    print("  %s: violated at %d pairs%s" % (k, len(hits[k]), ("; first: %s" % (hits[k][0],)) if hits[k] else ""))
    if not hits[k] and not (k == "M8" and m < 20):
        bad += 1
print("MUTATIONS", "ALL DETECTED, control M6 clean" if bad == 0 else "PROBLEM: %d" % bad)
sys.exit(0 if bad == 0 else 1)
