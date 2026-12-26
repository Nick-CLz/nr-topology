#!/usr/bin/env python3
"""Referee F1-core, script 5a: Theorem 7.1 for integer p = m = n-1, in exact rational arithmetic.

  For rational E1 = e^{y1}, E2 = e^{y2} the numbers h_k(y) = sum_l C(m,l) C(m,l+k) E^(m-k-2l) are rational,
  hence so are phi(k^2) = cosh L_k - 1 and a_j = (-1)^j phi[nu_0..nu_j] (nodes nu_i = (m-i)^2).
  Checked: a_0 >= 0 and a_1, ..., a_m > 0 if y1 != y2 (so that (eq:core) follows from Q_j >= 0, and strictly);
  all a_j = 0 if y1 = y2.  The value E = 1 is y = 0.
  Range: 2 <= n <= 36, E in {1, 101/100, 3/2, 2, 7/2, 10, 1000}, all ordered pairs.
Run time: about 20 seconds.
"""
import sys
from fractions import Fraction as Fr
from math import comb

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


# ---------------------------------------------------------------- A (exact, p = m)
def h_exact(m, k, E):
    """h_k(y) for p = m, E = e^y rational:  sum_l C(m,l) C(m,l+k) E^(m-k-2l)."""
    return sum(Fr(comb(m, l) * comb(m, l + k)) * E ** (m - k - 2 * l) for l in range(0, m - k + 1))


def part_A():
    ok = True
    ncases = 0
    Es = [Fr(1), Fr(101, 100), Fr(3, 2), Fr(2), Fr(7, 2), Fr(10), Fr(1000)]
    for n in range(2, 37):
        m = n - 1
        nodes = [Fr((m - i) ** 2) for i in range(0, m + 1)]
        hs = {E: [h_exact(m, k, E) for k in range(0, m + 1)] for E in Es}
        for i1 in range(len(Es)):
            for i2 in range(len(Es)):
                E1, E2 = Es[i1], Es[i2]
                ncases += 1
                vals = []
                for i in range(0, m + 1):
                    k = m - i
                    X = hs[E1][k] / hs[E2][k]            # e^{L_k}
                    vals.append((X + 1 / X) / 2 - 1)     # cosh L_k - 1
                dd = divided_differences(nodes, vals)
                a = [(-1) ** j * dd[j] for j in range(0, m + 1)]
                if E1 == E2:
                    ok = ok and all(x == 0 for x in a)
                else:
                    ok = ok and (a[0] >= 0) and all(x > 0 for x in a[1:])
    report("A  EXACT  p = m: a_0 >= 0, a_1..a_m > 0 (y1 != y2); all a_j = 0 (y1 = y2); 2 <= n <= 36, "
           "e^y in {1, 1.01, 3/2, 2, 7/2, 10, 1000}", ok, "%d cases" % ncases)


if __name__ == "__main__":
    part_A()
    print("ALL PASS" if OK else "SOME FAILED")
    sys.exit(0 if OK else 1)
