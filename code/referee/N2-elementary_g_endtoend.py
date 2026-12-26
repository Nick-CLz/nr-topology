#!/usr/bin/env python3
"""N2-elementary, parts (d) and (b) on the TRUE functions: end-to-end numerical test of steps 6-8 (mpmath, 40 digits).

b_e(C; nu) = C d/dC log g_e,  g_e = even power-series solution of (C^2-4) g'' + (1-2m) C g' + (m^2-nu) g = 0:
    g_e = sum_{k even} a_k C^k,  a_0 = 1,  a_{k+2} = (v - k(2m-k)) a_k / (4(k+1)(k+2)),  v = m^2 - nu
(own implementation; the recurrence is re-derived from the ODE, and the series is checked against the polynomial
[w^k](C + w + 1/w)^m for m-k even).  The coefficients are polynomials in v, so d/dv and d^2/dv^2 of b_e are obtained
from the differentiated recurrences (no numerical differentiation in Part 1).

Part 1 (interface of step 7 with step 8, i.e. item (d)): for random 0 < C < 2 and a grid of x (nu = m^2 x^2, t = 1-x^2,
   v = m^2 t):   sigma = v d/dv log b_e;   t sigma'(x)/(2x) = -v d sigma/dv.
   Tested: s_min(x) < sigma < 1 with s_min = max(1/2, theta_m/(theta_m+t));  0 <= -v dsigma/dv <= sigma(1-sigma);
           sigma <= mu_j <= sigma(1+t-sigma)/(1-x^2 sigma)  with mu_j built from sigma(C;0).
   This only tests that the normalisations used in step 8 (v = m^2 t, theta_m, the closed range of sigma_j) are the
   ones of step 7; it is NOT a verification of step 7.
Part 2 (steps 6 and 8 on true factors): random families of J factors (b_e-type with random C_j, and 1-x^2);
   bracket Br of step 6 from the true sigma_j, mu_j, sigma_j';  the lower bound L of step 8;  Br >= L > 0.
Part 3 (step 6 without any formula): G(x) = -omega' - lambda x omega computed from omega by mp.diff only
   (lambda = -A''(0)/A(0)), G' by mp.diff, compared with -(2xA/t) Br.  Checks G' < 0 and G > 0.
Part 4 (systematic scan on true factors): table of (sigma, t sigma'/(2x)) on a grid of 26 values of C in (0,2) and
   44 values of x, for m = 29, 30, 31, 40, 60, 100; then ALL multisets of J = 2 and J = 3 factors from the grid (and the
   factor 1-x^2): minimum of bracket/sigma (true quantity that must be positive for G' < 0), of the step-8 expression,
   and the extreme values of sigma relative to the assumed range.
Part 5 (what steps 6 and 8 are used for; outside my part, numerical only): the conclusion of the integrating-factor
   criterion of step 5,  omega^(xi) >= omega^(0) exp(-xi^2/(2 lambda)),  lambda = 2 sigma(0),  for true factors
   (mp.quad), and the minimum over theta of P(theta) = sum_k omega(|k|/m) e^{ik theta}.
Part 6 (extreme C): C -> 0 and C -> 2 (C = 1e-6, 1e-3, 1.999, 1.99999, 2 - 1e-8), m = 29 and 30.  For C near 2 an
   independent implementation is used, b_e = z v 2F1(a+1,b+1;3/2;z)/2F1(a,b;1/2;z), z = C^2/4, a,b = -(m +- sqrt(nu))/2
   (mpmath hyp2f1, 50 digits; the derivatives in v by mp.diff); it is compared with the series implementation at
   C = 1.9.  For C < 1 the series is used at 70 digits.  Same tests as in Part 1.
Part 7: local refinement (Nelder-Mead) of the minimum of the true bracket/sigma for J = 2, C_1 = C_2, m = 29, 30, 64.
Usage: python3 N2-elementary_g_endtoend.py [part]   (part 1..7; default all;  each part under a minute)
"""
import sys
import random
import mpmath as mp

mp.mp.dps = 40
part = int(sys.argv[1]) if len(sys.argv) > 1 else 0
random.seed(2026)

def series_fixed(C, m, v):
    """sums at the current precision; returns (g, N, loss) with g = [g, g_v, g_vv], N = [Cg', (Cg')_v, (Cg')_vv] and
    loss = largest ratio (largest term)/(|sum|) over the six sums (measures the cancellation)"""
    C = mp.mpf(C); v = mp.mpf(v)
    a = [mp.mpf(1), mp.mpf(0), mp.mpf(0)]          # a_k, da_k/dv, d2a_k/dv2
    g = [mp.mpf(1), mp.mpf(0), mp.mpf(0)]
    N = [mp.mpf(0), mp.mpf(0), mp.mpf(0)]
    mg = [mp.mpf(1), mp.mpf(0), mp.mpf(0)]; mN = [mp.mpf(0), mp.mpf(0), mp.mpf(0)]
    C2 = C*C
    pw = mp.mpf(1)                                 # C^k
    k = 0
    tol = mp.mpf(10)**(-(mp.mp.dps + 5))
    small = 0
    while True:
        den = 4*(k + 1)*(k + 2)
        fac = v - k*(2*m - k)
        a2 = (2*a[1] + fac*a[2])/den
        a1 = (a[0] + fac*a[1])/den
        a0 = fac*a[0]/den
        a = [a0, a1, a2]
        k += 2
        pw *= C2
        term = [a[i]*pw for i in range(3)]
        for i in range(3):
            g[i] += term[i]
            N[i] += k*term[i]
            mg[i] = max(mg[i], abs(term[i])); mN[i] = max(mN[i], k*abs(term[i]))
        if k > 2*m + 4:
            if max(abs(term[0]), abs(term[1]), abs(term[2]))*k < tol*abs(g[0]):
                small += 1
                if small >= 3:
                    break
            else:
                small = 0
        if k > 400000:
            raise RuntimeError('series too slow')
    loss = max([mg[i]/abs(g[i]) for i in range(1, 3) if g[i] != 0] + [mN[i]/abs(N[i]) for i in range(3) if N[i] != 0]
               + [mg[0]/abs(g[0])])
    return g, N, loss

GOOD_DIGITS = 22        # digits that must survive the cancellation in the alternating part of the series

def series(C, m, v, nder=2):
    """adaptive precision: for nu close to m^2 and C close to 2 the terms of the series are as large as about 2^m
    while the sum is of size 1, so the working precision is raised until GOOD_DIGITS digits survive"""
    base = mp.mp.dps
    g, N, loss = series_fixed(C, m, v)
    lost = int(mp.ceil(mp.log10(loss))) if loss > 1 else 0
    if base - lost >= GOOD_DIGITS:
        return g, N
    with mp.workdps(min(base + lost + 10, 600)):
        g, N, loss2 = series_fixed(C, m, v)
        g = [+val for val in g]; N = [+val for val in N]
    return g, N

def b_and_sigma(C, m, v):
    """b_e, sigma = v d/dv log b_e, and  -v d sigma/dv  (= t sigma'(x)/(2x))"""
    g, N = series(C, m, v)
    b = N[0]/g[0]
    Lv = N[1]/N[0] - g[1]/g[0]
    Lvv = N[2]/N[0] - (N[1]/N[0])**2 - g[2]/g[0] + (g[1]/g[0])**2
    sigma = v*Lv
    return b, sigma, -v*(Lv + v*Lvv)

def b_only(C, m, v):
    g, N = series(C, m, v)
    return N[0]/g[0]

# --- sanity of the implementation: polynomial case and the Riccati equation
def gk_poly(C, m, k):
    return sum(mp.factorial(m)/(mp.factorial(l)*mp.factorial(l + k)*mp.factorial(m - 2*l - k))*mp.mpf(C)**(m - 2*l - k)
               for l in range((m - k)//2 + 1))
errs = []
for (m, k, C) in ((29, 5, '0.7'), (30, 0, '1.3'), (29, 27, '1.9'), (12, 4, '0.01')):
    bp = mp.mpf(C)*mp.diff(lambda c: gk_poly(c, m, k), mp.mpf(C))/gk_poly(C, m, k)
    errs.append(abs(bp - b_only(C, m, m*m - k*k))/abs(bp))
m_, C_, v_ = 29, mp.mpf('1.1'), mp.mpf('333.3')
zeta = 4/C_**2 - 1
b0 = b_only(C_, m_, v_)
dotb = C_*mp.diff(lambda c: b_only(c, m_, v_), C_)
ric = abs(zeta*dotb - (v_ - zeta*b0**2 - (2*m_ - 1 - zeta)*b0))
dnum = mp.diff(lambda vv: mp.log(b_only(C_, m_, vv)), v_)
_, sg, tsp = b_and_sigma(C_, m_, v_)
d2 = mp.diff(lambda vv: b_and_sigma(C_, m_, vv)[1], v_)
print(f'implementation checks: polynomial case rel. error {mp.nstr(max(errs), 3)}; Riccati residual {mp.nstr(ric, 3)};'
      f' sigma vs numerical derivative {mp.nstr(abs(sg - v_*dnum), 3)}; -v dsigma/dv vs numerical {mp.nstr(abs(tsp + v_*d2), 3)}')

def smin_of(m, t):
    th = mp.mpf(8*m + 4)/(3*m*m)
    return max(mp.mpf(1)/2, th/(th + t))

xs_grid = [mp.mpf(s) for s in ('0.001', '0.05', '0.15', '0.3', '0.4552', '0.6', '0.75', '0.85', '0.92', '0.95', '0.97',
                               '0.985', '0.995', '0.999', '0.99999')]

if part in (0, 1):
    print('== Part 1: range of the true sigma_j versus the range assumed in step 8 ==')
    worst = dict(lo=mp.inf, hi=mp.inf, d_lo=mp.inf, d_hi=mp.inf, mu_lo=mp.inf, mu_hi=mp.inf, ratio=mp.mpf(0), sig=mp.inf)
    where = {}
    npts = 0
    for m in (29, 30, 31, 60):
        Cs = [mp.mpf(2)*random.random() for _ in range(4)] + [mp.mpf(2)*random.random()/mp.sqrt(m) for _ in range(3)] \
             + [mp.mpf('0.02'), mp.mpf('0.2'), mp.mpf('0.745'), mp.mpf('1.5'), mp.mpf('1.9'), mp.mpf('1.97')]
        for C in Cs:
            _, sig0, _ = b_and_sigma(C, m, mp.mpf(m*m))
            for xv in xs_grid:
                t = 1 - xv*xv; v = m*m*t
                b, sig, tsp = b_and_sigma(C, m, v)
                npts += 1
                sm = smin_of(m, t)
                th = mp.mpf(8*m + 4)/(3*m*m)
                muj = sig0 + (sig - sig0)/xv**2
                up = sig*(1 + t - sig)/(1 - xv*xv*sig)
                for key, val in (('lo', sig - sm), ('hi', 1 - sig), ('d_lo', tsp), ('d_hi', sig*(1 - sig) - tsp),
                                 ('mu_lo', muj - sig), ('mu_hi', up - muj), ('sig', sig)):
                    if val < worst[key]:
                        worst[key] = val; where[key] = (m, float(C), float(xv))
                r = (1/sig - 1)/(t/th)
                if r > worst['ratio']:
                    worst['ratio'] = r; where['ratio'] = (m, float(C), float(xv))
    print(f'  {npts} points (m in 29, 30, 31, 60; 13 values of C each; 15 values of x)')
    for key, text in (('lo', 'min of sigma - s_min(x)                       (> 0 expected)'),
                      ('hi', 'min of 1 - sigma                              (> 0 expected)'),
                      ('d_lo', "min of t sigma'/(2x)                          (>= 0 expected)"),
                      ('d_hi', "min of sigma(1-sigma) - t sigma'/(2x)         (>= 0 expected)"),
                      ('mu_lo', 'min of mu_j - sigma_j                         (>= 0 expected)'),
                      ('mu_hi', 'min of sigma_j(1+t-sigma_j)/(1-x^2 sigma_j) - mu_j (>= 0 expected)'),
                      ('sig', 'smallest sigma met'),
                      ('ratio', 'max of (1/sigma - 1)/(t/theta_m)              (< 1 expected)')):
        print(f'  {text}: {mp.nstr(worst[key], 6)} at (m, C, x) = {where[key]}')

def family(m, spec):
    """spec: list of C values (None = factor 1 - x^2).  Returns function x -> (A, sigma list, tsp list) and sigma_j(0) list"""
    sig0 = []
    for C in spec:
        sig0.append(mp.mpf(1) if C is None else b_and_sigma(C, m, mp.mpf(m*m))[1])
    def at(xv):
        t = 1 - xv*xv; v = m*m*t
        A = mp.mpf(1); sig = []; tsp = []
        for C in spec:
            if C is None:
                A *= t; sig.append(mp.mpf(1)); tsp.append(mp.mpf(0))
            else:
                b, s, d = b_and_sigma(C, m, v)
                A *= b; sig.append(s); tsp.append(d)
        return A, sig, tsp
    return at, sig0

def brackets(m, xv, sig, tsp, sig0):
    a = mp.mpf(m)/(m + 1); t = 1 - xv*xv; D = (1 - a*xv)/t
    sigma = sum(sig)
    mu = sum(s0 + (s - s0)/xv**2 for s, s0 in zip(sig, sig0))
    U = 2*a*xv - 1 + 2*xv*xv*D*sigma
    Br = a*sigma + xv*mu*U - 2*xv*D*(sigma + sum(tsp))
    q = sum(s*(2 - s) for s in sig)
    mustar = sum(s*(1 + t - s)/(1 - xv*xv*s) for s in sig)
    L = a*sigma + xv*min(sigma*U, mustar*U) - 2*xv*D*q
    return Br, L, U, sigma

if part in (0, 2):
    print('== Part 2: bracket of step 6 and lower bound of step 8 on true factors ==')
    mins = dict(Br=(mp.inf, None), L=(mp.inf, None), gap=(mp.inf, None))
    nU = [0, 0]; n = 0
    for m in (29, 30, 45):
        specs = []
        for _ in range(7):
            J = random.choice([2, 2, 2, 3, 4])
            spec = [random.choice([None, mp.mpf(2)*random.random(), mp.mpf(2)*random.random()**3,
                                   mp.mpf(2)*(1 - random.random()**3*mp.mpf('0.5'))]) for _ in range(J)]
            if all(c is None for c in spec):
                spec[0] = mp.mpf('0.745')
            specs.append(spec)
        specs += [[mp.mpf('0.745'), mp.mpf('0.745')], [mp.mpf('0.2'), mp.mpf('0.2')], [mp.mpf('0.05'), mp.mpf('0.4')]]
        for spec in specs:
            at, sig0 = family(m, spec)
            for xv in xs_grid:
                A, sig, tsp = at(xv)
                Br, L, U, sigma = brackets(m, xv, sig, tsp, sig0)
                n += 1; nU[0 if U >= 0 else 1] += 1
                info = (m, [None if c is None else round(float(c), 4) for c in spec], float(xv))
                for key, val in (('Br', Br/sigma), ('L', L/sigma), ('gap', (Br - L)/sigma)):
                    if val < mins[key][0]:
                        mins[key] = (val, info)
    print(f'  {n} points; U >= 0: {nU[0]}, U < 0: {nU[1]}')
    print(f'  min of bracket/sigma          : {mp.nstr(mins["Br"][0], 8)} at (m, C_j, x) = {mins["Br"][1]}')
    print(f'  min of (step-8 expression)/sigma: {mp.nstr(mins["L"][0], 8)} at {mins["L"][1]}')
    print(f'  min of (bracket - expression)/sigma: {mp.nstr(mins["gap"][0], 8)} at {mins["gap"][1]}   (>= 0 expected)')

if part in (0, 3):
    print('== Part 3: G and G\' from omega by numerical differentiation only ==')
    mp.mp.dps = 30
    worst_rel = mp.mpf(0); maxGp = -mp.inf; minG = mp.inf; n = 0
    for (m, spec) in ((29, [mp.mpf('0.745'), mp.mpf('1.3')]), (29, [mp.mpf('0.3'), None]),
                      (30, [mp.mpf('0.745'), mp.mpf('0.745')]), (30, [mp.mpf('0.1'), mp.mpf('1.8'), None])):
        a = mp.mpf(m)/(m + 1)
        def Afun(xv, m=m, spec=spec):
            t = 1 - xv*xv; r = mp.mpf(1)
            for C in spec:
                r *= t if C is None else b_only(C, m, m*m*t)
            return r
        omega = lambda xv: (1 - a*xv)*Afun(xv)
        lam = -mp.diff(Afun, 0, 2)/Afun(mp.mpf(0))            # = 2 sigma(0), from omega alone
        at, sig0 = family(m, spec)
        lam_formula = 2*sum(sig0)
        Gf = lambda xv: -mp.diff(omega, xv) - lam*xv*omega(xv)
        for xv in (mp.mpf('0.1'), mp.mpf('0.3'), mp.mpf('0.4552'), mp.mpf('0.6'), mp.mpf('0.8'), mp.mpf('0.95'), mp.mpf('0.99')):
            Gp = -mp.diff(omega, xv, 2) - lam*mp.diff(lambda y: y*omega(y), xv)
            A, sig, tsp = at(xv)
            Br, L, U, sigma = brackets(m, xv, sig, tsp, sig0)
            pred = -(2*xv*A/(1 - xv*xv))*Br
            rel = abs(Gp - pred)/abs(pred)
            worst_rel = max(worst_rel, rel)
            maxGp = max(maxGp, Gp/A)
            minG = min(minG, Gf(xv)/A)
            n += 1
        print(f'  m = {m}, factors C_j = {[None if c is None else float(c) for c in spec]}: lambda from omega = {mp.nstr(lam, 12)},'
              f' 2 sigma(0) = {mp.nstr(lam_formula, 12)}')
    print(f'  {n} points: largest relative difference between G\' (numerical) and -(2xA/t)*bracket: {mp.nstr(worst_rel, 3)}')
    print(f'  max of G\'/A: {mp.nstr(maxGp, 6)} (negative expected);  min of G/A: {mp.nstr(minG, 6)} (positive expected)')

if part in (0, 4):
    print('== Part 4: systematic scan on true factors ==')
    import itertools
    mp.mp.dps = 25
    Cgrid = [mp.mpf(10)**(mp.mpf(-2) + mp.mpf(i)*(mp.log10(mp.mpf('1.9')) + 2)/23) for i in range(24)] + [mp.mpf('1.95'), mp.mpf('1.99')]
    xgrid = [mp.mpf(i)/20 for i in range(1, 20)] + [mp.mpf(s) for s in ('0.01', '0.42', '0.44', '0.4552', '0.47', '0.49',
             '0.52', '0.57', '0.62', '0.67', '0.72', '0.77', '0.82', '0.87', '0.91', '0.93', '0.96', '0.97', '0.98', '0.99',
             '0.995', '0.998', '0.999', '0.9999', '0.99999')]
    xgrid = sorted(set(xgrid))
    for m in (29, 30, 31, 40, 60, 100):
        a = m/(m + 1.0); th = (8*m + 4)/(3.0*m*m)
        sig0 = [float(b_and_sigma(C, m, mp.mpf(m*m))[1]) for C in Cgrid] + [1.0]
        tab = []                                             # tab[ix][ic] = (sigma, tsp)
        ext = dict(lo=(1e9, None), ratio=(0.0, None), dhi=(1e9, None), dlo=(1e9, None), muhi=(1e9, None), smallest=(1e9, None))
        for xv in xgrid:
            t = 1 - xv*xv; v = m*m*t
            row = []
            for ic, C in enumerate(Cgrid):
                b, sg, tsp = b_and_sigma(C, m, v)
                sgf, tspf, tf, xf = float(sg), float(tsp), float(t), float(xv)
                row.append((sgf, tspf))
                smin = max(0.5, th/(th + tf))
                muj = sig0[ic] + (sgf - sig0[ic])/xf**2
                up = sgf*(1 + tf - sgf)/(1 - xf*xf*sgf)
                for key, val in (('lo', float(sg - smin)), ('dhi', float(sg*(1 - sg) - tsp)), ('dlo', tspf),
                                 ('muhi', up - muj), ('smallest', sgf)):
                    if val < ext[key][0]: ext[key] = (val, (float(C), xf))
                r = (1/sgf - 1)/(tf/th)
                if r > ext['ratio'][0]: ext['ratio'] = (r, (float(C), xf))
            row.append((1.0, 0.0))                           # factor 1 - x^2
            tab.append(row)
        nfac = len(Cgrid) + 1
        best = dict(Br=(1e9, None), L=(1e9, None), gap=(1e9, None))
        cnt = 0
        for J in (2, 3):
            for combo in itertools.combinations_with_replacement(range(nfac), J):
                if all(c == nfac - 1 for c in combo):
                    continue                                 # all factors 1 - x^2: Theorem 1.2 of the paper
                for ix, xv in enumerate(xgrid):
                    xf = float(xv); tf = 1 - xf*xf; D = (1 - a*xf)/tf
                    sg = [tab[ix][c][0] for c in combo]; tsp = [tab[ix][c][1] for c in combo]
                    sigma = sum(sg)
                    mu = sum(sig0[c] + (s_ - sig0[c])/xf**2 for c, s_ in zip(combo, sg))
                    U = 2*a*xf - 1 + 2*xf*xf*D*sigma
                    Br = a*sigma + xf*mu*U - 2*xf*D*(sigma + sum(tsp))
                    q = sum(s_*(2 - s_) for s_ in sg)
                    mustar = sum(s_*(1 + tf - s_)/(1 - xf*xf*s_) for s_ in sg)
                    L = a*sigma + xf*min(sigma*U, mustar*U) - 2*xf*D*q
                    cnt += 1
                    info = ([round(float(Cgrid[c]), 4) if c < nfac - 1 else None for c in combo], xf)
                    if Br/sigma < best['Br'][0]: best['Br'] = (Br/sigma, info)
                    if L/sigma < best['L'][0]: best['L'] = (L/sigma, info)
                    g_ = (Br - L)/(sigma*(1 + abs(Br/sigma)))
                    if g_ < best['gap'][0]: best['gap'] = (g_, info)
        print(f'  m = {m}: {cnt} configurations')
        print(f'     true bracket/sigma: min {best["Br"][0]:.6f} at C_j = {best["Br"][1][0]}, x = {best["Br"][1][1]}')
        print(f'     step-8 expression/sigma: min {best["L"][0]:.6f} at C_j = {best["L"][1][0]}, x = {best["L"][1][1]};'
              f'  smallest relative (bracket - expression): {best["gap"][0]:.2e}')
        print(f'     sigma - s_min >= {ext["lo"][0]:.3e} at (C, x) = {ext["lo"][1]}; smallest sigma {ext["smallest"][0]:.5f} at {ext["smallest"][1]};'
              f' max (1/sigma-1)/(t/theta_m) = {ext["ratio"][0]:.4f} at {ext["ratio"][1]}')
        print(f'     min t sigma\'/(2x) = {ext["dlo"][0]:.2e}; min sigma(1-sigma) - t sigma\'/(2x) = {ext["dhi"][0]:.2e};'
              f' min (upper bound - mu_j) = {ext["muhi"][0]:.2e}')

if part in (0, 5):
    print('== Part 5: the conclusion fed by steps 6 and 8 (numerical, outside my part) ==')
    mp.mp.dps = 25
    for (m, spec) in ((29, [mp.mpf('0.745'), mp.mpf('0.745')]), (29, [mp.mpf('0.3'), None]), (30, [mp.mpf('0.12'), mp.mpf('0.12')]),
                      (29, [None, None])):
        a = mp.mpf(m)/(m + 1)
        def Afun(xv, m=m, spec=spec):
            t = 1 - xv*xv; r = mp.mpf(1)
            for C in spec:
                r *= t if C is None else b_only(C, m, m*m*t)
            return r
        omega = lambda xv: (1 - a*xv)*Afun(xv)
        lam = 2*sum(mp.mpf(1) if C is None else b_and_sigma(C, m, mp.mpf(m*m))[1] for C in spec)
        w0 = mp.quad(omega, [0, mp.mpf(1)/2, 1])
        worst = mp.inf
        for xi in (1, 2, 3, 5, 8, 12, 20, 35):
            wx = mp.quad(lambda xv: omega(xv)*mp.cos(xi*xv), mp.linspace(0, 1, 2 + xi//2))
            ratio = wx/(w0*mp.exp(-mp.mpf(xi)**2/(2*lam)))
            worst = min(worst, ratio)
        # P(theta) on a grid
        coef = [omega(mp.mpf(k)/m) for k in range(0, m + 1)]
        Pmin = min(coef[0] + 2*sum(coef[k]*mp.cos(k*th) for k in range(1, m + 1))
                   for th in [mp.pi*i/600 for i in range(0, 601)])
        print(f'  m = {m}, C_j = {[None if c is None else float(c) for c in spec]}: lambda = {mp.nstr(lam, 8)};'
              f' min over xi of omega^(xi)/(omega^(0) exp(-xi^2/(2 lambda))) = {mp.nstr(worst, 8)} (>= 1 expected);'
              f' min_theta P / P(0) = {mp.nstr(Pmin/(coef[0] + 2*sum(coef[1:])), 6)} (> 0 expected)')

if part in (0, 6):
    print('== Part 6: extreme C through mpmath hyp2f1 ==')
    mp.mp.dps = 50
    def b_hyp(C, m, v):
        C = mp.mpf(C); v = mp.mpf(v); nu = m*m - v
        kap = mp.sqrt(nu)
        z = C*C/4
        aa = -(m + kap)/2; bb = -(m - kap)/2
        return z*v*mp.hyp2f1(aa + 1, bb + 1, mp.mpf(3)/2, z)/mp.hyp2f1(aa, bb, mp.mpf(1)/2, z)
    def sig_hyp(C, m, v):
        f = lambda vv: mp.log(b_hyp(C, m, vv))
        Lv = mp.diff(f, v)                        # mpmath raises the working precision internally
        Lvv = mp.diff(f, v, 2)
        return v*Lv, -v*(Lv + v*Lvv)
    # agreement of the two implementations
    with mp.workdps(40):
        _, s1, d1 = b_and_sigma(mp.mpf('1.9'), 29, mp.mpf(29*29)*mp.mpf('0.36'))
    s2, d2 = sig_hyp(mp.mpf('1.9'), 29, mp.mpf(29*29)*mp.mpf('0.36'))
    print(f'  agreement series / hyp2f1 at m = 29, C = 1.9, x = 0.8: sigma {mp.nstr(abs(s1 - s2), 3)}, t sigma\'/(2x) {mp.nstr(abs(d1 - d2), 3)}')
    ext = dict(lo=(mp.inf, None), hi=(mp.inf, None), dlo=(mp.inf, None), dhi=(mp.inf, None), ratio=(mp.mpf(0), None))
    n = 0
    for m in (29, 30):
        th = mp.mpf(8*m + 4)/(3*m*m)
        for C in (mp.mpf('1e-6'), mp.mpf('1e-3'), mp.mpf('1.999'), mp.mpf('1.99999'), 2 - mp.mpf('1e-8')):
            for xv in (mp.mpf('0.01'), mp.mpf('0.3'), mp.mpf('0.6'), mp.mpf('0.9'), mp.mpf('0.97'), mp.mpf('0.999')):
                t = 1 - xv*xv; v = m*m*t
                if C < 1:
                    with mp.workdps(70):          # small C: the series converges fast and its v-derivatives are exact
                        _, sg, tsp = b_and_sigma(C, m, v)
                        sg = +sg; tsp = +tsp
                else:
                    sg, tsp = sig_hyp(C, m, v)
                sm = max(mp.mpf(1)/2, th/(th + t))
                n += 1
                with mp.workdps(70):
                    dhi = sg*(1 - sg) - tsp
                for key, val in (('lo', sg - sm), ('hi', 1 - sg), ('dlo', tsp), ('dhi', dhi)):
                    if val < ext[key][0]: ext[key] = (val, (m, mp.nstr(C, 10), float(xv)))
                r = (1/sg - 1)/(t/th)
                if r > ext['ratio'][0]: ext['ratio'] = (r, (m, mp.nstr(C, 10), float(xv)))
    print(f'  {n} points: min(sigma - s_min) = {mp.nstr(ext["lo"][0], 5)} at {ext["lo"][1]}; min(1 - sigma) = {mp.nstr(ext["hi"][0], 5)} at {ext["hi"][1]}')
    print(f'  min t sigma\'/(2x) = {mp.nstr(ext["dlo"][0], 5)} at {ext["dlo"][1]}; min sigma(1-sigma) - t sigma\'/(2x) = {mp.nstr(ext["dhi"][0], 5)} at {ext["dhi"][1]}')
    print(f'  max (1/sigma - 1)/(t/theta_m) = {mp.nstr(ext["ratio"][0], 5)} at {ext["ratio"][1]}')
    print('  (C < 1: series with exact v-derivatives at 70 digits; C near 2: hyp2f1 with mp.diff at 50 digits;'
          ' 1 - sigma -> 0 as C -> 0 or C -> 2)')

if part in (0, 7):
    print('== Part 7: refined minimum of the true bracket/sigma (J = 2, C_1 = C_2) ==')
    from scipy.optimize import minimize
    mp.mp.dps = 25
    def true_ratio(z, m):
        C, xv = float(z[0]), float(z[1])
        if not (0.001 < C < 1.99 and 0.01 < xv < 0.99):
            return 10.0
        C = mp.mpf(C); xv = mp.mpf(xv)
        a = mp.mpf(m)/(m + 1); t = 1 - xv*xv; D = (1 - a*xv)/t
        s0 = b_and_sigma(C, m, mp.mpf(m*m))[1]
        _, sg, d = b_and_sigma(C, m, m*m*t)
        sigma = 2*sg; mu = 2*(s0 + (sg - s0)/xv**2)
        U = 2*a*xv - 1 + 2*xv*xv*D*sigma
        return float((a*sigma + xv*mu*U - 2*xv*D*(sigma + 2*d))/sigma)
    for m in (29, 30, 64):
        r = minimize(lambda z: true_ratio(z, m), [3.5/m, 0.37], method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-10))
        print(f'  m = {m}: min bracket/sigma = {r.fun:.6f} at C_1 = C_2 = {r.x[0]:.5f} (m C = {m*r.x[0]:.3f}), x = {r.x[1]:.5f}')
