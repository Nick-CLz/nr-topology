"""R02-stieltjes, script 1.
Checks for Lemma lem:stieltjes, parts (a),(b) (NUMERICAL, 40 to 60 digits):
 1. own series for psi agrees with mpmath.hyp2f1 (complex kappa);
 2. psi'' = (kappa^2 + p(p+1)/sinh^2 y) psi and u'' - 2p coth(y) u' + (p^2-kappa^2) u = 0
    for COMPLEX kappa with Re kappa > -1 (derivatives of the hyp2f1 expression by mp.diff,
    i.e. independent of the series algebra);
 3. psi(y; conj kappa) = conj psi(y; kappa);
 4. the Wronskian identity eq:wronski  psi conj(psi') - psi' conj(psi) = 2 i sqrt(s) 4^p;
 5. Im X(i sqrt s) = 4^p sqrt(s)/|psi|^2 > 0;
 6. the energy identity of part (a) for complex kappa with Re kappa > 0, and the sign
    Im X(kappa) * Im(kappa^2) > 0 (half-plane property).
"""
import os, sys, importlib.util, time
from mpmath import mp, mpf, mpc, exp, sinh, cosh, coth, sqrt, pi, hyp2f1, diff, quad, conj, im, re, inf

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r02lib", os.path.join(here, "R02-stieltjes_lib.py"))
L = importlib.util.module_from_spec(spec); spec.loader.exec_module(L)

mp.dps = 40
t0 = time.time()

def u_ref(p, y, kappa):
    return exp((p - kappa) * y) * hyp2f1(-p, kappa - p, kappa + 1, exp(-2 * y))

def psi_ref(p, y, kappa):
    return u_ref(p, y, kappa) / sinh(y) ** p

ps = [mpf(1), mpf('1.5'), mpf(2), mpf('2.7'), pi, mpf(5), mpf('7.25')]
ys = [mpf('0.1'), mpf('0.5'), mpf('1.3'), mpf(3)]
kappas = [mpc('0.3', '0.7'), mpc(0, 2), mpc('-0.5', 3), mpc(4, -1), mpc(0, '0.001'), mpc(10, 10), mpc(0, 50),
          mpc('-0.9', '0.2'), mpf('0.75'), mpf(0)]

# 1. series vs hyp2f1
worst = 0
for p in ps:
    for y in ys:
        for k in kappas:
            a = L.psi_all(p, y, k)[0]
            b = psi_ref(p, y, k)
            worst = max(worst, abs(a - b) / abs(b))
print("1. own series vs mpmath.hyp2f1, max rel. diff of psi over %d points: %s" % (len(ps)*len(ys)*len(kappas), mp.nstr(worst, 3)))

# 2. ODEs for complex kappa (derivatives of hyp2f1 expression via mp.diff at 60 digits)
mp.dps = 60
worst_psi = 0; worst_u = 0; worst_d = 0
for p in [mpf(1), mpf('1.5'), mpf('2.7'), pi, mpf(5)]:
    for y in [mpf('0.5'), mpf('1.3')]:
        for k in [mpc('0.3', '0.7'), mpc(0, 2), mpc('-0.5', 3), mpc(4, -1), mpc(0, '0.001'), mpc('-0.9', '0.2')]:
            f = lambda v: psi_ref(p, v, k)
            p0 = f(y); p1 = diff(f, y, 1); p2 = diff(f, y, 2)
            res = p2 - (k * k + p * (p + 1) / sinh(y) ** 2) * p0
            worst_psi = max(worst_psi, abs(res) / abs(p2))
            g = lambda v: u_ref(p, v, k)
            u0 = g(y); u1 = diff(g, y, 1); u2 = diff(g, y, 2)
            resu = u2 - 2 * p * coth(y) * u1 + (p * p - k * k) * u0
            worst_u = max(worst_u, abs(resu) / (abs(u2) + abs(u1) + abs(u0)))
            # derivative formulas of the library against mp.diff
            q0, q1, q2 = L.psi_all(p, y, k)
            worst_d = max(worst_d, abs(q1 - p1) / abs(p1), abs(q2 - p2) / abs(p2))
print("2. ODE residuals for complex kappa (Re kappa > -1): psi-equation %s, u-equation %s; library derivatives vs mp.diff %s"
      % (mp.nstr(worst_psi, 3), mp.nstr(worst_u, 3), mp.nstr(worst_d, 3)))
mp.dps = 40

# 3. conjugation symmetry
worst = 0
for p in ps:
    for y in ys:
        for k in kappas:
            a = L.psi_all(p, y, k)[0]; b = L.psi_all(p, y, conj(k))[0]
            worst = max(worst, abs(b - conj(a)) / abs(a))
print("3. psi(y; conj kappa) = conj psi(y; kappa): max rel. diff %s" % mp.nstr(worst, 3))

# 4./5. Wronskian and Im X  (60 digits: for small s and small y the two terms of the Wronskian nearly cancel)
mp.dps = 60
worst = 0; worstX = 0; minImX = None; npts = 0
for p in ps:
    for y in ys:
        for s in [mpf('1e-8'), mpf('1e-4'), mpf('0.1'), mpf(1), mpf('7.3'), mpf(100), mpf('1e4'), mpf('1e8')]:
            k = mpc(0, sqrt(s))
            q0, q1, _ = L.psi_all(p, y, k)
            Wr = q0 * conj(q1) - q1 * conj(q0)
            target = 2j * sqrt(s) * mpf(4) ** p
            worst = max(worst, abs(Wr - target) / abs(target))
            X = L.X_of(p, y, k)
            t = mpf(4) ** p * sqrt(s) / abs(q0) ** 2
            worstX = max(worstX, abs(im(X) - t) / t)
            minImX = im(X) / sqrt(s) if minImX is None else min(minImX, im(X) / sqrt(s))
            npts += 1
print("4. Wronskian eq:wronski, max rel. error over %d points: %s" % (npts, mp.nstr(worst, 3)))
print("5. Im X(i sqrt s) = 4^p sqrt(s)/|psi|^2: max rel. error %s; min of Im X/sqrt(s) = %s (>0)" % (mp.nstr(worstX, 3), mp.nstr(minImX, 6)))
mp.dps = 40

# 6. energy identity for complex kappa, Re kappa > 0
mp.dps = 25
worst = 0; signs_ok = True; npts = 0
for p in [mpf(1), mpf('2.7'), mpf(4)]:
    for y in [mpf('0.4'), mpf('1.5')]:
        for k in [mpc('0.6', '1.1'), mpc(1, -3), mpc(2, '0.2'), mpc('0.5', 6)]:
            nu = k * k
            q0, q1, _ = L.psi_all(p, y, k)
            lhs = -q1 * conj(q0)
            def integrand_A(v):
                a0, a1, _ = L.psi_all(p, v, k)
                return abs(a1) ** 2 + p * (p + 1) / sinh(v) ** 2 * abs(a0) ** 2
            def integrand_B(v):
                a0, _, _ = L.psi_all(p, v, k)
                return abs(a0) ** 2
            A = quad(integrand_A, [y, y + 1, y + 4, inf])
            B = quad(integrand_B, [y, y + 1, y + 4, inf])
            rhs = A + nu * B
            worst = max(worst, abs(lhs - rhs) / abs(lhs))
            X = L.X_of(p, y, k)
            # Im X = Im(nu) B / |psi|^2
            signs_ok = signs_ok and (im(X) * im(nu) > 0) and abs(im(X) - im(nu) * B / abs(q0) ** 2) < mpf('1e-15') * abs(X)
            npts += 1
print("6. energy identity of part (a), complex kappa, %d points: max rel. error %s; Im X = Im(nu) int|psi|^2/|psi(y)|^2 and sign(Im X)=sign(Im nu): %s"
      % (npts, mp.nstr(worst, 3), signs_ok))
print("time %.1f s" % (time.time() - t0))
