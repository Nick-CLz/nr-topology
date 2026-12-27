"""R02-stieltjes, script 2.  Usage:  python3 R02-stieltjes_2_formula.py [int|real|large|extreme]

NUMERICAL test of Lemma lem:stieltjes (working precision 34 digits):

    b(y;nu) = (p^2-nu) int_0^infty rho_y(s)/(s+nu) ds,
    rho_y(s) = 4^p sqrt(s) / (pi (s+p^2) |psi(y; i sqrt s)|^2)  > 0,

for nu in {0, tiny, small, squares of integers, close to p^2, beyond p^2}, and of
    int_0^infty rho_y(s) ds/s = b(y;0)/p^2.
Left side: logarithmic derivative of the series (eq:u) at real kappa = sqrt(nu).
Right side: double-exponential quadrature in t = sqrt(s) (own code); the quadrature error
is estimated by halving the step.  Also printed: sup of D(t) = 4^p/|psi(y;it)|^2
(= Im X(i t)/t, so that Im X(i sqrt s) <= c sqrt s), its limits at 0 and infinity, and the
tail constants  rho_y(s) sqrt(s) pi -> 1 (s->infty),  rho_y(s)/sqrt(s) -> 4^p/(pi p^2 psi(y;0)^2) (s->0).
"""
import os, sys, importlib.util, time
from mpmath import mp, mpf, mpc, sqrt, pi, floor

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r02lib", os.path.join(here, "R02-stieltjes_lib.py"))
L = importlib.util.module_from_spec(spec); spec.loader.exec_module(L)

mode = sys.argv[1] if len(sys.argv) > 1 else "int"
mp.dps = 34
t0 = time.time()

if mode == "int":
    ps = [mpf(1), mpf(2), mpf(3), mpf(6)]
    ys = [mpf('0.1'), mpf('0.4'), mpf(1), mpf('2.5')]
elif mode == "real":
    ps = [mpf('1.5'), mpf('2.7'), +pi, mpf('7.25')]
    ys = [mpf('0.1'), mpf('0.4'), mpf(1), mpf('2.5')]
elif mode == "large":
    ps = [mpf(12), mpf('20.5')]
    ys = [mpf('0.25'), mpf('0.8'), mpf(2)]
else:   # "extreme": very small and very large y, p close to 1
    ps = None
    pairs = [(mpf(3), mpf('0.01')), (mpf(3), mpf(8)), (mpf(3), mpf(20)), (mpf('2.7'), mpf('0.04')), (mpf('2.7'), mpf(8)),
             (mpf('1.0001'), mpf('0.3')), (mpf('1.0001'), mpf(2))]
if ps is not None:
    pairs = [(p, y) for p in ps for y in ys]

# large p and small y: the zeros of psi(y; .) come closer to the imaginary axis (in angle), and the
# double-exponential rule needs a smaller step
hinv = 256 if mode == "large" else 64
h = mpf(1) / hinv
overall = 0
overall_q = 0
overall_far = 0
# independent cross-check of the two library routines used below against mpmath.hyp2f1 / mp.diff
from mpmath import hyp2f1, diff, exp, sinh, log
_w = 0
for _p, _y, _nu in [(mpf('2.7'), mpf('0.4'), mpf(2)), (mpf(3), mpf(1), mpf('0.01')), (mpf('7.25'), mpf('0.1'), mpf(30)), (mpf('1.5'), mpf('2.5'), mpf(0))]:
    _k = sqrt(_nu)
    _ref = diff(lambda v: log(exp((_p - _k) * v) * hyp2f1(-_p, _k - _p, _k + 1, exp(-2 * v))), _y)
    _w = max(_w, abs(L.b_of(_p, _y, _nu) - _ref) / abs(_ref))
    for _t in (mpf('0.3'), mpf(5)):
        _r2 = abs(exp((_p - 1j * _t) * _y) * hyp2f1(-_p, 1j * _t - _p, 1j * _t + 1, exp(-2 * _y)) / sinh(_y) ** _p) ** 2
        _w = max(_w, abs(L.psi_abs2(_p, _y, _t) - _r2) / _r2)
print("cross-check of b(y;nu) and |psi(y;it)|^2 (own series) against mpmath.hyp2f1 and mp.diff: max rel. diff %s" % mp.nstr(_w, 3))
print("mode %s, dps %d, DE step h = 1/%d (error estimate from the doubled step)" % (mode, mp.dps, hinv))
for (p, y) in pairs:
    if True:
        tab = L.density_table(p, y, h)
        # coarse table: every second node with doubled weight (nodes are j*h, j=-n..n)
        n = (len(tab) - 1) // 2
        coarse = [(t, 2 * w, D) for i, (t, w, D) in enumerate(tab) if (i - n) % 2 == 0]
        Ds = [D for (_, _, D) in tab]
        assert min(Ds) > 0
        psi0 = L.psi_all(p, y, mpf(0))[0]
        D0 = mpf(4) ** p / psi0 ** 2
        nus = [mpf(0), mpf('1e-8'), mpf('1e-4'), mpf('0.01'), mpf('0.5')]
        nus += [mpf(k * k) for k in range(1, int(floor(p)) + 1)]
        nus += [p * p - mpf('1e-6'), p * p * (1 - mpf('1e-12')), p * p + 1, 4 * p * p]
        worst = 0; worstq = 0; where = None; worst_far = 0
        for nu in nus:
            lhs = L.b_of(p, y, nu)
            rhs = L.stieltjes_rhs(p, tab, nu)
            rhs_c = L.stieltjes_rhs(p, coarse, nu)
            if nu == p * p:
                # both sides vanish identically (u(y;p) = 1)
                assert abs(lhs) < mpf(10) ** (-mp.dps + 6) and rhs == 0
                continue
            scale = abs(lhs)
            err = abs(lhs - rhs) / scale
            qerr = abs(rhs - rhs_c) / scale
            if err > worst:
                worst = err; where = nu
            if abs(nu - p * p) > mpf('1e-9') * p * p:
                worst_far = max(worst_far, err)
            worstq = max(worstq, qerr)
            # sign of b
            if nu < p * p:
                assert lhs > 0 and rhs > 0
            elif nu > p * p:
                assert lhs < 0 and rhs < 0
        # the "in particular": int rho ds/s = b(y;0)/p^2
        tot = sum(w * 2 / pi * D / (t * t + p * p) for (t, w, D) in tab)
        ip = abs(tot - L.b_of(p, y, 0) / (p * p)) / tot
        # tails
        t_big = tab[-1][0]; t_small = tab[0][0]
        Dinf = tab[-1][2]; Dzero = tab[0][2]
        print("p=%-8s y=%-5s nodes=%d: max rel.err %s (at nu=%s); without nu=p^2(1-1e-12): %s; quad.est %s | int rho/s vs b(y;0)/p^2: %s | sup D=%s, D(0+)/[4^p/psi(y;0)^2]-1=%s, D(inf)-1=%s"
              % (mp.nstr(p, 6), mp.nstr(y, 4), len(tab), mp.nstr(worst, 3), mp.nstr(where, 14), mp.nstr(worst_far, 3), mp.nstr(worstq, 3),
                 mp.nstr(ip, 3), mp.nstr(max(Ds), 8), mp.nstr(Dzero / D0 - 1, 3), mp.nstr(Dinf - 1, 3)))
        overall = max(overall, worst, ip); overall_q = max(overall_q, worstq); overall_far = max(overall_far, worst_far, ip)
print("OVERALL max rel. error %s (without the point nu = p^2(1-1e-12), where 12 digits of b are lost by cancellation: %s); estimate of the quadrature error at the doubled step %s"
      % (mp.nstr(overall, 3), mp.nstr(overall_far, 3), mp.nstr(overall_q, 3)))
print("density positive at all nodes; b > 0 for nu < p^2 and b < 0 for nu > p^2 on both sides of the identity")
print("time %.1f s" % (time.time() - t0))
