#!/usr/bin/env python3
"""R04-ode, part 5: dense scan in C (NUMERICAL, engine B, 150 digits) to locate the extreme values of the
ratios in Lemmas lem:exponent and lem:bobe, and their behaviour at the ends C -> 0, C -> 2, nu -> m^2, nu -> -infinity.

usage:  python3 code/referee/R04-ode_5_dense.py M [M ...]        (one or two values of m per call: < 1 minute)

For each m: nu runs over the 28 values of nu_grid(m) (from -5 m^2 to m^2(1-1e-8); engine B) and, beyond the range
that was asked for, over -50 m^2 and -500 m^2 (engine A, C <= 1.99; reported separately with the suffix @far);
C runs over 144 values: 101 log-spaced values from 0.001 to 1.999, 0.05, 0.10, ..., 1.95, and 1.99, 1.995, 1.9995, 1.9999.
Output: "EXT|..." lines as in R04-ode_3_grid.py (merge with R04-ode_4_merge.py) and one "PERM|..." line per m and quantity.
"""
import importlib.util, os, sys, time
from fractions import Fraction
from mpmath import mp, mpf

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r04lib", os.path.join(here, "R04-ode_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)
F = Fraction

UPPER1 = ['i_upper', 'varpi2', 'sigma', 'iii_ratio', 'iv_ratio', 'rb2_ratio', 'f2_ratio', 'eps_over_varpi', 'd']   # claimed < 1
LOWER0 = ['b_over_vz', 'eta_over_z', 'iv_ratio', 'f1_norm', 'f3_norm', 'd']                                       # claimed > 0
NAMES = sorted(set(UPPER1 + LOWER0 + ['eps']))

def c_dense():
    Cs = set()
    for j in range(101):
        x = 0.001*(1999.0**(j/100.0))
        Cs.add(F(round(x*10**7), 10**7))
    Cs.add(F('0.001')); Cs.add(F('1.999'))
    for j in range(1, 40):
        Cs.add(F(5*j, 100))
    for s in ('1.99', '1.995', '1.9995', '1.9999'):
        Cs.add(F(s))
    return sorted(c for c in Cs if 0 < c < 2)

def main():
    ms = [int(a) for a in sys.argv[1:]]
    Cs = c_dense()
    t0 = time.time()
    ext = {}
    viol = []
    npts = 0
    for m in ms:
        perm = {}
        nus = lib.nu_grid(m) + [F(-50*m*m), F(-500*m*m)]
        for nu in nus:
            inrange = nu >= -5*m*m
            for C in Cs:
                if inrange:
                    ev = lib.eval_B(m, nu, C, 3)
                elif C <= F('1.99'):
                    ev = lib.eval_A(m, nu, C, 3)      # far range: all terms of the series are positive; hyp2f1 is unreliable there
                else:
                    continue
                q = lib.derived(m, nu, C, ev)
                loc = (m, nu, C)
                npts += 1
                for n in NAMES:
                    val = q[n]
                    key = n if inrange else n + '@far'       # nu < -5 m^2 reported separately
                    for dct in (ext, perm):
                        e = dct.get(key)
                        if e is None:
                            dct[key] = [val, loc, val, loc]
                        else:
                            if val < e[0]:
                                e[0], e[1] = val, loc
                            if val > e[2]:
                                e[2], e[3] = val, loc
                    if (n in UPPER1 and not val < 1) or (n in LOWER0 and not val > 0) or (n == 'sigma' and not val > mpf(1)/2):
                        viol.append((n, val, loc))
        for key in sorted(perm):
            e = perm[key]
            print("PERM|%d|%s|min|%s|nu=%.10g|C=%.7g|max|%s|nu=%.10g|C=%.7g"
                  % (m, key, mp.nstr(e[0], 12), float(e[1][1]), float(e[1][2]), mp.nstr(e[2], 12), float(e[3][1]), float(e[3][2])))
    for key in sorted(ext):
        e = ext[key]
        eng = 'A' if key.endswith('@far') else 'B'
        print("EXT|%s|%s|min|%s|%d|%s|%s" % (eng, key, mp.nstr(e[0], 45), e[1][0], e[1][1], e[1][2]))
        print("EXT|%s|%s|max|%s|%d|%s|%s" % (eng, key, mp.nstr(e[2], 45), e[3][0], e[3][1], e[3][2]))
    for n, val, loc in viol:
        print("VIOLATION|B|%s|%s|%d|%s|%s" % (n, mp.nstr(val, 45), loc[0], loc[1], loc[2]))
    print("SUMMARY|dense scan (engine B; A for nu < -5 m^2)|m %s|points %d|violations %d|seconds %.1f" % (ms, npts, len(viol), time.time() - t0))

if __name__ == "__main__":
    main()
