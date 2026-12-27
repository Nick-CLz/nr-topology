#!/usr/bin/env python3
"""R04-ode, part 3: NUMERICAL test of every inequality of Lemmas lem:even, lem:exponent, lem:bobe on a grid.

usage:  python3 code/referee/R04-ode_3_grid.py ENGINE MMIN MMAX [CSET]

  ENGINE  A = power series of Lemma lem:even(i) in fixed point with exact nu-jets,
          B = mpmath hyp2f1 + central differences in nu          (see R04-ode_lib.py)
  m runs over MMIN..MMAX (integers >= 2)
  CSET    all  : the 27 values of C from 0.001 to 1.999 (default)
          low  : the 26 values C <= 1.99
          top  : C = 1.999 only
          few  : C in {0.001, 0.1, 0.5, 1, 1.5, 1.9, 1.99, 1.999}
          sq   : the values of 'few', and nu runs over the squares k^2, 0 <= k <= m, instead of the grid below
                 (these are the values that enter eq:tildebeta: beta~_k = b_e(.;k^2), 0 < beta_k - beta~_k < 1)
  nu-grid: 28 values from -5 m^2 to m^2 (1 - 1e-8) for Lemma lem:exponent (see nu_grid in the library),
           and 5 values in [m^2, m(m+1)) for Lemma lem:even(iii) and (nu = m^2) Lemma lem:bobe.

Working precision 150 digits; the two engines agree to 54 digits or more in the quantities of the lemmas
(R04-ode_2_crosscheck.py).
Output: one line "EXT|engine|quantity|min or max|value|m|nu|C" per extreme value, to be merged by
R04-ode_4_merge.py, and a list of violations (there should be none).
Each call with a range of a few m takes less than a minute.
"""
import importlib.util, os, sys, time
from fractions import Fraction
from mpmath import mp, mpf

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r04lib", os.path.join(here, "R04-ode_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)

# claimed inequalities:  name -> (lower bound, strict?, upper bound, strict?)   (None = no bound claimed)
CLAIMS_EXPONENT = {
    'b_over_vz':      (0, True, None, None),      # (i)   b > 0
    'i_upper':        (None, None, 1, True),      # (i)   b < v/(rho+(2m+1)/3)
    'varpi2':         (None, None, 1, True),      # (i)   rho b^2 < v
    'eta_over_z':     (0, True, None, None),      # (ii)  d b/d nu < 0
    'sigma':          (mpf(1)/2, True, 1, True),  # (ii)  1/2 < sigma < 1
    'iii_ratio':      (None, None, 1, True),      # (iii) 1/sigma - 1 < 3(m^2-nu)/(8m+4)
    'iv_ratio':       (0, True, 1, True),         # (iv)  0 < d sigma/d nu < sigma(1-sigma)/(m^2-nu)
    'rb2_ratio':      (None, None, 1, True),      # eq:rb2
    'f2_ratio':       (None, None, 1, True),      # Step 7
    'eps_over_varpi': (None, None, 1, True),      # Step 8
    'f1_norm':        (0, True, None, None),      # Step 4 (normalised by v^2 z^2/3)
    'f3_norm':        (0, True, None, None),      # Step 9 (normalised by 2 v z^2/45)
}
CLAIMS_BOBE = {'d': (0, True, 1, True)}           # Lemma lem:bobe, nu <= m^2
CLAIMS_EVEN = {
    'ge_over_bound':  (1, False, None, None),     # lem:even(iii): g_e >= (1-C^2/4)^(m/2), nu < m(m+1)
    'go_over_2s_cos': (1, False, None, None),     # proof of (iii): Psi_1(s) >= 2s
    'go_over_C':      (0, True, None, None),      # lem:even(iii): g_o > 0
}
TRACK_ONLY = ['wronskian_err', 'd_direct_abserr', 'dsigma_dnu', 'eps']

def main():
    engine = sys.argv[1]
    mmin, mmax = int(sys.argv[2]), int(sys.argv[3])
    cset = sys.argv[4] if len(sys.argv) > 4 else 'all'
    Cs = lib.C_GRID
    if cset == 'low':
        Cs = [c for c in Cs if c <= Fraction('1.99')]
    elif cset == 'top':
        Cs = [Fraction('1.999')]
    elif cset in ('few', 'sq'):
        Cs = [Fraction(s) for s in "0.001 0.1 0.5 1 1.5 1.9 1.99 1.999".split()]
    ev_fn = lib.eval_A if engine == 'A' else lib.eval_B
    ext = {}
    viol = []
    npts = 0
    t0 = time.time()

    def track(name, val, loc):
        e = ext.get(name)
        if e is None:
            ext[name] = [val, loc, val, loc]
        else:
            if val < e[0]:
                e[0], e[1] = val, loc
            if val > e[2]:
                e[2], e[3] = val, loc

    def test(claims, q, loc):
        for name, (lo, lo_strict, hi, hi_strict) in claims.items():
            val = q[name]
            track(name, val, loc)
            bad = False
            if lo is not None:
                bad = bad or (val <= lo if lo_strict else val < lo)
            if hi is not None:
                bad = bad or (val >= hi if hi_strict else val > hi)
            if bad:
                viol.append((name, val, loc))

    for m in range(mmin, mmax + 1):
        nus_below = lib.nu_grid(m) if cset != 'sq' else [Fraction(k*k) for k in range(m)]
        nus_beyond = lib.nu_grid_beyond(m) if cset != 'sq' else [Fraction(m*m)]
        for nu in nus_below:
            for C in Cs:
                ev = ev_fn(m, nu, C, 3)
                q = lib.derived(m, nu, C, ev)
                loc = (m, nu, C)
                test(CLAIMS_EXPONENT, q, loc)
                test(CLAIMS_BOBE, q, loc)
                test(CLAIMS_EVEN, q, loc)
                for name in TRACK_ONLY:
                    track(name, q[name], loc)
                npts += 1
        for nu in nus_beyond:
            for C in Cs:
                ev = ev_fn(m, nu, C, 1)
                q = lib.derived(m, nu, C, ev)
                loc = (m, nu, C)
                test(CLAIMS_EVEN, q, loc)
                track('wronskian_err', q['wronskian_err'], loc)
                if nu == m*m:
                    test(CLAIMS_BOBE, q, loc)
                    track('be_at_m2_abs', abs(ev['be']), loc)      # b_e(C;m^2) = 0
                npts += 1

    def fmt(loc):
        m, nu, C = loc
        return "%d|%s|%s" % (m, nu, C)
    for name in sorted(ext):
        e = ext[name]
        print("EXT|%s|%s|min|%s|%s" % (engine, name, mp.nstr(e[0], 45), fmt(e[1])))
        print("EXT|%s|%s|max|%s|%s" % (engine, name, mp.nstr(e[2], 45), fmt(e[3])))
    for name, val, loc in viol:
        print("VIOLATION|%s|%s|%s|%s" % (engine, name, mp.nstr(val, 45), fmt(loc)))
    print("SUMMARY|engine %s|m %d..%d|C-set %s|points %d|violations %d|seconds %.1f"
          % (engine, mmin, mmax, cset, npts, len(viol), time.time() - t0))

if __name__ == "__main__":
    main()
