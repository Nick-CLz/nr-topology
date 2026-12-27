# U1 / s4: Lemmas 9.5 and 9.6 on random functions, with own test functions
import mpmath as mp, random, time
mp.mp.dps = 30; random.seed(3); t0 = time.time()
# ---- Lemma 9.5 for random polynomials omega with omega(1) = 0; hat omega in closed form through repeated integration by parts
def hat(co, xi):
    """int_0^1 p(x) cos(xi x) dx, p = sum co[i] x^i, exactly by parts: sum over derivatives"""
    if abs(xi) < mp.mpf('0.5'): return mp.quad(lambda x: mp.polyval(co[::-1], x)*mp.cos(xi*x), [0, .5, 1])
    d = list(co); tot = mp.mpf(0); j = 0
    # int p cos = [p sin/xi + p' cos/xi^2 - p'' sin/xi^3 - p''' cos/xi^4 + ...]
    while d:
        p1 = mp.fsum(d); p0 = d[0]; q = j % 4; pw = xi**(j + 1)
        if q == 0: tot += p1*mp.sin(xi)/pw
        elif q == 1: tot += (p1*mp.cos(xi) - p0)/pw
        elif q == 2: tot -= p1*mp.sin(xi)/pw
        else: tot -= (p1*mp.cos(xi) - p0)/pw
        d = [i*d[i] for i in range(1, len(d))]; j += 1
    return tot
worst = mp.mpf(0); cnt = 0
for _ in range(8):
    deg = random.randint(1, 5); co = [mp.mpf(random.uniform(-2, 2)) for _ in range(deg + 1)]; co[0] -= mp.fsum(co)          # omega(1) = 0
    # the identity xi^2 hat = omega'(1) cos xi - omega'(0) - int omega'' cos
    d1 = [i*co[i] for i in range(1, len(co))]; d2 = [i*d1[i] for i in range(1, len(d1))] or [mp.mpf(0)]
    for xi in (mp.mpf('.7'), mp.mpf(5), mp.mpf(33)):
        assert abs(xi**2*hat(co, xi) - (mp.fsum(d1)*mp.cos(xi) - d1[0] - hat(d2, xi))) < mp.mpf(10)**(-24)
    for m in (1, 2, 5, 8, 21):
        for th in (mp.mpf(0), mp.mpf('.3'), mp.pi, mp.mpf(-4)):
            left = mp.fsum(mp.polyval(co[::-1], mp.mpf(abs(k))/m)*mp.cos(k*th) for k in range(-m, m + 1))
            # sum over l: tail by Euler-Maclaurin/Richardson inside nsum
            f = lambda l: hat(co, m*(th + 2*mp.pi*l)); N = 12
            head = mp.fsum(f(l) for l in range(-N, N + 1)); tail = mp.nsum(lambda l: f(l) + f(-l), [N + 1, mp.inf], method='l')
            right = 2*m*(head + tail); worst = max(worst, abs(left - right)); cnt += 1
print('Lemma 9.5 (49): ', cnt, 'cases, largest absolute error', mp.nstr(worst, 3), f'{time.time() - t0:.0f} s', flush=True); assert worst < mp.mpf(10)**(-12)
# ---- Lemma 9.6: omega defined by  -omega' - lambda x omega = G,  omega(1) = 0, i.e. omega(x) = e^{-lambda x^2/2} int_x^1 G(u) e^{lambda u^2/2} du, with random nonincreasing G, G(1) >= 0 (or 0)
import numpy as np
gx, gw = np.polynomial.legendre.leggauss(120); gx = (gx + 1)/2; gw = gw/2
rng = np.random.default_rng(4); cnt = 0; small = 9.; viol = 0
for trial in range(400):
    lam = float(rng.choice([.05, .5, 2, 6, 20])*rng.uniform(.5, 1.5)); K = 6
    a = rng.exponential(1, K)*(rng.random(K) < .5); e = rng.integers(1, 9, K); g1 = float(rng.choice([0, 0, 1])*rng.uniform(0, 1))
    if a.sum() == 0: a[0] = 1.
    G = lambda u: g1 + sum(ai*(1 - u**ei) for ai, ei in zip(a, e))                          # G' <= 0, G(1) = g1 >= 0
    om = np.array([np.exp(-lam*x*x/2)*(1 - x)*np.sum(gw*G(x + (1 - x)*gx)*np.exp(lam*(x + (1 - x)*gx)**2/2)) for x in gx])
    prev = -np.inf; o0 = np.sum(gw*om)
    for xi in np.linspace(0, 18*min(1, np.sqrt(lam/6) + .2), 40):
        h = np.sum(gw*om*np.cos(xi*gx)); lower = o0*np.exp(-xi*xi/(2*lam)); assert h >= lower - 1e-12*o0
        v = np.exp(xi*xi/(2*lam))*h if xi*xi/(2*lam) < 20 else None
        if v is not None: assert v >= prev - 1e-6*abs(v), (trial, xi); prev = v
        cnt += 1
    # sharpness of the hypothesis G(1) >= 0: with G(1) < 0 the conclusion can fail
print('Lemma 9.6: ', cnt, 'cases passed', f'{time.time() - t0:.0f} s')
