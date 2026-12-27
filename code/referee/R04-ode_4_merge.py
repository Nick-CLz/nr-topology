#!/usr/bin/env python3
"""R04-ode, part 4: merge the outputs of several runs of R04-ode_3_grid.py (or R04-ode_5_dense.py).

usage:  python3 code/referee/R04-ode_4_merge.py FILE [FILE ...]      (or the concatenated outputs on stdin)

Prints, for every tested quantity, the smallest and the largest value over all runs, with the place
(m, nu, C) where it occurs, the total number of points and all violations.
"""
import sys
from fractions import Fraction
from mpmath import mp, mpf
mp.dps = 60

def main():
    lines = []
    if len(sys.argv) > 1:
        for fn in sys.argv[1:]:
            with open(fn) as f:
                lines += f.read().splitlines()
    else:
        lines = sys.stdin.read().splitlines()
    ext = {}
    viol = []
    npts = 0
    secs = 0.0
    runs = 0
    for ln in lines:
        p = ln.split('|')
        if p[0] == 'EXT':
            _, eng, name, kind, val, m, nu, C = p
            val = mpf(val)
            key = (name, kind)
            cur = ext.get(key)
            better = cur is None or (val < cur[0] if kind == 'min' else val > cur[0])
            if better:
                ext[key] = (val, eng, int(m), Fraction(nu), Fraction(C))
        elif p[0] == 'VIOLATION':
            viol.append(ln)
        elif p[0] == 'SUMMARY':
            runs += 1
            for item in p:
                if item.startswith('points '):
                    npts += int(item.split()[1])
                if item.startswith('seconds '):
                    secs += float(item.split()[1])
    names = sorted(set(k[0] for k in ext))
    print("%d runs, %d points, %d violations, %.0f s" % (runs, npts, len(viol), secs))
    print("%-19s %-4s %-28s %s" % ("quantity", "", "value", "at (engine; m, nu, C)"))
    for name in names:
        for kind in ('min', 'max'):
            if (name, kind) in ext:
                val, eng, m, nu, C = ext[(name, kind)]
                nus = ("%s" % nu) if nu.denominator == 1 else ("%.12g" % float(nu))
                extra = ""
                if kind == 'max' and mpf('0.9') < val < 1:
                    extra = "   1-max = %s" % mp.nstr(1 - val, 6)
                if kind == 'min' and 1 < val < mpf('1.1'):
                    extra = "   min-1 = %s" % mp.nstr(val - 1, 6)
                print("%-19s %-4s %-28s %s; m=%d, nu=%s (v=%.6g), C=%s%s"
                      % (name, kind, mp.nstr(val, 20), eng, m, nus, float(m*m - nu), float(C), extra))
    for ln in viol:
        print(ln)

if __name__ == "__main__":
    main()
