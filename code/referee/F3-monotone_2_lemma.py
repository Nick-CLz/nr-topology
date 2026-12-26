#!/usr/bin/env python3
"""
Referee F3-monotone, script 2: NUMERICAL checks (50 digits) of Lemma 6.1 and of
the ingredients of the proof of Proposition 6.2 in paper/main.tex, for integer
and non-integer p >= 1.

  N1  three independent evaluations of u: own series (6.1), mpmath hyp2f1,
      and the Legendre function  psi = 2^p Gamma(1+kappa) P_p^{-kappa}(coth y)
  N2  the equation of Lemma 6.1(i): residual with derivatives of mpmath's hyp2f1
      taken by numerical differentiation (independent of the series argument)
  N3  integral (2.1) against series (2.2) for h_k, non-integer p, and h_k(0)
  N4  positivity of psi (i.e. of the 2F1) on a grid, including kappa > p
  N5  asymptotics (6.3) and its derivatives in y and kappa
  N6  W = psi d_nu psi' - psi' d_nu psi = -int_y^oo psi^2  and formula (6.4)
  N7  b(y;p^2)=0, monotonicity in nu, behaviour at nu=0 (sqrt-type, continuous)
"""
import sys
import time
from mpmath import mp, mpf, mpc, exp, sinh, cosh, coth, gamma, pi, sqrt, log, quad, diff, hyp2f1, legenp, cos, linspace

mp.dps = 50
T0 = time.time()
ok_all = True


def report(name, ok, extra=""):
    global ok_all
    ok_all = ok_all and bool(ok)
    print(f"[{'ok' if ok else 'FAIL'}] {name} {extra}   ({time.time() - T0:.1f}s)", flush=True)


def series_F(p, kappa, z, nder=0):
    """own summation of 2F1(-p, kappa-p; kappa+1; z) and of sum l a_l z^l,
    sum l^2 a_l z^l (for y-derivatives).  Returns (S0, S1, S2)."""
    tol = mpf(10) ** (-(mp.dps + 8))
    a = mpf(1)
    S0 = a
    S1 = mpf(0)
    S2 = mpf(0)
    l = 0
    small = 0
    while True:
        l += 1
        a = a * (l - 1 - p) * (kappa - p + l - 1) / ((kappa + l) * l) * z
        if a == 0:
            break
        S0 += a
        S1 += l * a
        S2 += l * l * a
        if abs(a) * l * l < tol * abs(S0):
            small += 1
            if small > 5:
                break
        else:
            small = 0
        if l > 200000:
            raise RuntimeError("series too slow")
    return S0, S1, S2


def u_own(p, kappa, y):
    """u, u', u'' from the expansion u = sum a_l e^{(p-kappa-2l) y}"""
    z = exp(-2 * y)
    S0, S1, S2 = series_F(p, kappa, z)
    r = p - kappa
    e = exp(r * y)
    return e * S0, e * (r * S0 - 2 * S1), e * (r * r * S0 - 4 * r * S1 + 4 * S2)


def u_mp(p, kappa, y):
    return exp((p - kappa) * y) * hyp2f1(-p, kappa - p, kappa + 1, exp(-2 * y))


def psi_own(p, kappa, y):
    u0, u1, u2 = u_own(p, kappa, y)
    s = sinh(y)
    c = cosh(y)
    ps = u0 / s ** p
    ps1 = u1 / s ** p - p * c / s * ps
    return ps, ps1


def chi_own(p, kappa, y):
    ps, ps1 = psi_own(p, kappa, y)
    return -ps1 / ps


def b_own(p, kappa, y):
    u0, u1, _ = u_own(p, kappa, y)
    return u1 / u0


P_LIST = [mpf(1), mpf('1.5'), mpf(2), mpf('2.5'), pi, mpf(4), mpf('6.3'), mpf(9)]
Y_LIST = [mpf('0.1'), mpf('0.5'), mpf(1), mpf(3)]

# ------------------------------------------------------------------ N1
worst = mpf(0)
worstL = mpf(0)
cnt = 0
for p in P_LIST:
    for kappa in [mpf(0), mpf('0.3'), mpf(1), mpf('2.5'), p, p + mpf('1.7'), mpf(11)]:
        for y in Y_LIST:
            u0 = u_own(p, kappa, y)[0]
            u1 = u_mp(p, kappa, y)
            worst = max(worst, abs(u0 / u1 - 1))
            psiL = 2 ** p * gamma(1 + kappa) * legenp(p, -kappa, coth(y), type=3)
            worstL = max(worstL, abs(psiL * sinh(y) ** p / u0 - 1))
            cnt += 1
report(f"N1 own series vs mpmath hyp2f1, {cnt} points: max rel. diff {mp.nstr(worst, 3)}", worst < mpf(10) ** (-40))
report(f"N1 psi = 2^p Gamma(1+kappa) P_p^(-kappa)(coth y) (mpmath legenp, type 3): max rel. diff {mp.nstr(worstL, 3)}",
       worstL < mpf(10) ** (-30))

# ------------------------------------------------------------------ N2
worst = mpf(0)
worst2 = mpf(0)
for p in [mpf('1.5'), pi, mpf(4), mpf('6.3')]:
    for kappa in [mpf(0), mpf('0.7'), p, p + 2]:
        for y in [mpf('0.3'), mpf(1), mpf('2.5')]:
            f = lambda t: u_mp(p, kappa, t)
            mp.dps = 80
            d0, d1, d2 = f(y), diff(f, y, 1), diff(f, y, 2)
            mp.dps = 50
            res = d2 - 2 * p * coth(y) * d1 + (p * p - kappa * kappa) * d0
            scale = abs(d2) + abs(2 * p * coth(y) * d1) + abs((p * p - kappa * kappa) * d0) + abs(d0)
            worst = max(worst, abs(res) / scale)
            # equation (ii) with own series
            u0, u1_, u2_ = u_own(p, kappa, y)
            res_i = u2_ - 2 * p * coth(y) * u1_ + (p * p - kappa * kappa) * u0
            worst2 = max(worst2, abs(res_i) / scale)
report(f"N2 Lemma 6.1(i), derivatives of mpmath hyp2f1 by numerical differentiation: max rel. residual {mp.nstr(worst, 3)}",
       worst < mpf(10) ** (-25))
report(f"N2 Lemma 6.1(i), termwise derivatives of own series: max rel. residual {mp.nstr(worst2, 3)}",
       worst2 < mpf(10) ** (-40))
# (ii): psi'' by numerical differentiation of psi
worst = mpf(0)
for p in [mpf('1.5'), pi, mpf(5)]:
    for kappa in [mpf(0), mpf('1.2'), p + 1]:
        for y in [mpf('0.4'), mpf('1.5')]:
            f = lambda t: u_mp(p, kappa, t) / sinh(t) ** p
            mp.dps = 80
            d0, d2 = f(y), diff(f, y, 2)
            mp.dps = 50
            rhs = (kappa ** 2 + p * (p + 1) / sinh(y) ** 2) * d0
            worst = max(worst, abs(d2 / rhs - 1))
report(f"N2 Lemma 6.1(ii) psi'' = (kappa^2+p(p+1)/sinh^2) psi: max rel. residual {mp.nstr(worst, 3)}", worst < mpf(10) ** (-25))

# ------------------------------------------------------------------ N3
worst = mpf(0)
signs_ok = True
mp.dps = 30
for p in [mpf('1.5'), mpf('2.7'), mpf(4)]:
    for k in range(0, int(p) + 3):   # also k > p, where the sign factor matters
        for y in [mpf('0.2'), mpf(1)]:
            integral = (-1) ** k / (2 * pi) * quad(lambda t: (2 * cosh(y) - 2 * cos(t)) ** p * cos(k * t), linspace(0, 2 * pi, 5))
            rfk = mpf(1)
            for i in range(k):
                rfk *= (-p + i)
            const = (-1) ** k * rfk / mp.factorial(k)
            ser = const * u_own(p, mpf(k), y)[0]
            worst = max(worst, abs(integral - ser) / (abs(ser) + mpf(10) ** (-10) * u_own(p, mpf(0), y)[0]))
            if k <= p and not (const > 0 and ser > 0):
                signs_ok = False
report(f"N3 integral (2.1) vs series (2.2), p in {{1.5,2.7,4}}, k=0..[p]+2 (30 digits): max rel. diff {mp.nstr(worst, 3)}",
       worst < mpf(10) ** (-20))
report("N3 constant (-1)^k(-p)_k/k! and h_k positive whenever k <= p", signs_ok)
mp.dps = 50
worst = mpf(0)
for p in [mpf('1.5'), mpf('2.7'), pi]:
    for k in range(0, int(p) + 1):
        # the integrand has an endpoint singularity |t|^(2p); tanh-sinh copes with it
        integral = (-1) ** k / (2 * pi) * quad(lambda t: (2 - 2 * cos(t)) ** p * cos(k * t), [0, pi, 2 * pi])
        val = gamma(2 * p + 1) / (gamma(p + k + 1) * gamma(p - k + 1))
        gauss = gamma(k + 1) * gamma(2 * p + 1) / (gamma(k + p + 1) * gamma(p + 1))   # 2F1 at z=1
        rfk = mpf(1)
        for i in range(k):
            rfk *= (-p + i)
        worst = max(worst, abs(integral / val - 1), abs((-1) ** k * rfk / mp.factorial(k) * gauss / val - 1))
report(f"N3 h_k(0) = Gamma(2p+1)/(Gamma(p+k+1)Gamma(p-k+1)) = const * 2F1(..;1): max rel. diff {mp.nstr(worst, 3)}",
       worst < mpf(10) ** (-20))

# ------------------------------------------------------------------ N4
mp.dps = 30
minF = mpf(10)
arg = None
npts = 0
for p in [mpf(1), mpf('1.01'), mpf('1.5'), mpf(2), mpf('3.3'), mpf(5), mpf('7.5'), mpf(12), mpf('20.7')]:
    kappas = [mpf(i) * (3 * p + 6) / 12 for i in range(0, 13)]
    for kappa in kappas:
        for iy in range(0, 16):
            y = mpf(10) ** (mpf(-2) + mpf(iy) * mpf(3) / 15)   # 0.01 .. 10
            F = series_F(p, kappa, exp(-2 * y))[0]
            npts += 1
            if F < minF:
                minF, arg = F, (p, kappa, y)
            # compare with the limit value at z=1 (Gauss): F is between it and 1?  not claimed; only positivity
report(f"N4 2F1(-p,kappa-p;kappa+1;e^(-2y)) > 0 on {npts} grid points (p up to 20.7, kappa up to 3p+6, y in [0.01,10]); "
       f"min = {mp.nstr(minF, 6)} at (p,kappa,y)=({mp.nstr(arg[0], 4)},{mp.nstr(arg[1], 4)},{mp.nstr(arg[2], 4)})", minF > 0)
mp.dps = 50

# ------------------------------------------------------------------ N5
worst = mpf(0)
worst_d = mpf(0)
for p in [mpf(1), mpf('2.7'), mpf(6)]:
    for kappa in [mpf(0), mpf('0.4'), mpf(3), p + 2]:
        c1 = p * (p + 1) / (kappa + 1)                 # predicted coefficient of e^{-2y}
        for y in [mpf(6), mpf(12), mpf(20)]:
            ps, ps1 = psi_own(p, kappa, y)
            ratio = ps * exp(kappa * y) / 2 ** p
            est = (ratio - 1) * exp(2 * y)
            worst = max(worst, abs(est - c1) * exp(2 * y) / (1 + c1 ** 2 + p ** 4))   # next term O(e^{-2y})
            # differentiated asymptotics: psi' = -kappa psi (1+O(e^{-2y})) - ...
            d_est = (ps1 * exp(kappa * y) / 2 ** p + kappa + (kappa + 2) * c1 * exp(-2 * y)) * exp(4 * y)
            worst_d = max(worst_d, abs(d_est) / (1 + (kappa + 4) * (1 + c1 ** 2 + p ** 4)))
report(f"N5 psi = 2^p e^(-kappa y)(1 + p(p+1)/(kappa+1) e^(-2y) + O(e^(-4y))): scaled remainder {mp.nstr(worst, 3)} = O(1)",
       worst < 50)
report(f"N5 psi' = 2^p e^(-kappa y)(-kappa - (kappa+2) p(p+1)/(kappa+1) e^(-2y) + O(e^(-4y))): scaled remainder {mp.nstr(worst_d, 3)}",
       worst_d < 50)
# kappa-derivative: d_kappa psi = -y psi (1 + O(e^{-2y}/y))
worst = mpf(0)
for p in [mpf('2.7'), mpf(4)]:
    for kappa in [mpf('0.4'), mpf(3)]:
        for y in [mpf(8), mpf(16)]:
            f = lambda k: psi_own(p, k, y)[0]
            mp.dps = 70
            dk = diff(f, kappa)
            mp.dps = 50
            ps = psi_own(p, kappa, y)[0]
            pred = ps * (-y) - 2 ** p * exp(-kappa * y) * p * (p + 1) / (kappa + 1) ** 2 * exp(-2 * y)
            worst = max(worst, abs(dk - pred) / abs(ps) * exp(4 * y) / (1 + y))
report(f"N5 d_kappa psi = -y psi - 2^p e^(-kappa y) p(p+1)/(kappa+1)^2 e^(-2y) + O(y e^(-(kappa+4)y)): scaled remainder {mp.nstr(worst, 3)}",
       worst < 500)

# ------------------------------------------------------------------ N6
mp.dps = 40
worstW = mpf(0)
worstQ = mpf(0)
for p in [mpf(1), mpf('2.7'), mpf(4)]:
    for kappa in [mpf('0.3'), mpf('2.2'), p + mpf('1.5')]:
        for y in [mpf('0.25'), mpf('1.5')]:
            nu0 = kappa ** 2
            fpsi = lambda nu_: psi_own(p, sqrt(nu_), y)[0]
            fpsi1 = lambda nu_: psi_own(p, sqrt(nu_), y)[1]
            mp.dps = 60
            dnu_psi = diff(fpsi, nu0)
            dnu_psi1 = diff(fpsi1, nu0)
            dnu_chi = diff(lambda nu_: chi_own(p, sqrt(nu_), y), nu0)
            mp.dps = 40
            ps, ps1 = psi_own(p, kappa, y)
            W = ps * dnu_psi1 - ps1 * dnu_psi
            I = quad(lambda v: psi_own(p, kappa, v)[0] ** 2, [y, y + 1, y + 4, y + 16, mp.inf])
            worstW = max(worstW, abs(W + I) / I)
            worstQ = max(worstQ, abs(dnu_chi - I / ps ** 2) / dnu_chi)
            if not (W < 0 and dnu_chi > 0):
                ok_all = False
report(f"N6 W(y) = -int_y^oo psi^2 dv (18 points, p in {{1,2.7,4}}): max rel. diff {mp.nstr(worstW, 3)}; W<0 everywhere",
       worstW < mpf(10) ** (-20))
report(f"N6 formula (6.4): d_nu chi = int_y^oo (psi(v)/psi(y))^2 dv > 0: max rel. diff {mp.nstr(worstQ, 3)}",
       worstQ < mpf(10) ** (-20))
mp.dps = 50

# ------------------------------------------------------------------ N7
worst = mpf(0)
mono = True
for p in [mpf(1), mpf('1.5'), mpf('2.7'), pi, mpf(4), mpf('7.3')]:
    for y in [mpf('0.05'), mpf('0.3'), mpf(1), mpf(4)]:
        worst = max(worst, abs(b_own(p, p, y)))
        nus = [mpf(i) * (2 * p * p) / 60 for i in range(0, 61)]
        vals = [b_own(p, sqrt(v), y) for v in nus]
        for i in range(60):
            if not vals[i] > vals[i + 1]:
                mono = False
        for i, v in enumerate(nus):
            if v < p * p and not vals[i] > 0:
                mono = False
            if v > p * p and not vals[i] < 0:
                mono = False
report(f"N7 b(y;p^2) = 0: max |b| = {mp.nstr(worst, 3)}", worst < mpf(10) ** (-45))
report("N7 nu -> b(y;nu) strictly decreasing on [0,2p^2] (61 nodes), positive below p^2, negative above", mono)
# behaviour at nu = 0:  chi(y;nu) = chi(y;0) + (4^p/psi(y;0)^2) sqrt(nu) + O(nu)
worst = mpf(0)
for p in [mpf(1), mpf('2.7'), mpf(4)]:
    for y in [mpf('0.3'), mpf('1.5')]:
        psi0 = psi_own(p, mpf(0), y)[0]
        slope = 4 ** p / psi0 ** 2
        b0 = b_own(p, mpf(0), y)
        prev = None
        for e in (8, 16, 24):
            nu_ = mpf(10) ** (-e)
            q = (b0 - b_own(p, sqrt(nu_), y)) / sqrt(nu_)
            worst = max(worst, abs(q / slope - 1) * mpf(10) ** (e // 2) / (1 + p ** 4))
report("N7 near nu=0: b(y;0)-b(y;nu) = (4^p/psi(y;0)^2) sqrt(nu) + O(nu)  (continuous at 0, not differentiable in nu); "
       f"scaled remainder {mp.nstr(worst, 3)}", worst < 100)

print("\nALL NUMERICAL CHECKS PASSED" if ok_all else "\nSOME CHECK FAILED")
sys.exit(0 if ok_all else 1)
