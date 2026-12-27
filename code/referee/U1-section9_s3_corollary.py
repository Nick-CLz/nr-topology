# U1 / s3: Lemma 9.3 for large m (60 digits, recursion (47) cross-checked against the definition), and Corollary 9.4 with an independent closed form of K_k:
#   with a^2 = m^2-k^2, W^2 = k^2 + 4a^2/C^2 one has  int kappa dC/C = [ -m log(W+m) + (m-k)/2 log(W-k) + (m+k)/2 log(W+k) ]  taken from W(C_1) to W(C_2)
import mpmath as mp, random, time
from math import factorial
mp.mp.dps = 60; t0 = time.time(); random.seed(5)
def betas(m, C):
    """beta_{m,k}, k = 0..m, by (47) starting from beta_{k,k} = 0"""
    rho = 4/C**2 - 1; b = [mp.mpf(0)]
    for j in range(m): b = [((j + 1)**2 - k*k)/(2*j + 1 + rho*b[k]) for k in range(j + 1)] + [mp.mpf(0)]
    return b
def W(m, k, C): return mp.sqrt(k*k + 4/C**2*(m*m - k*k))
def kappa(m, k, C): return (m*m - k*k)/(m + W(m, k, C))
def logg(m, k, C):
    return mp.log(mp.fsum(mp.mpf(factorial(m)//(factorial(l)*factorial(l + k)*factorial(m - 2*l - k)))*C**(m - 2*l - k) for l in range((m - k)//2 + 1)))
def Kcl(m, k, C2, C1):
    if k == m: return mp.mpf(0)
    a2 = mp.mpf(m*m - k*k)
    def prim(C):
        w = W(m, k, C); wmk = 4*a2/C**2/(w + k)                        # W - k without cancellation
        return -m*mp.log(w + m) + mp.mpf(m - k)/2*mp.log(wmk) + mp.mpf(m + k)/2*mp.log(w + k)
    return prim(C2) - prim(C1)
# closed form against quadrature
w0 = mp.mpf(0)
for (m, k, a, b) in ((6, 0, .1, 3.9), (7, 3, 1e-3, 1), (12, 11, 1.5, 4), (9, 1, .5, 2)):
    a, b = mp.mpf(a), mp.mpf(b); q = mp.quad(lambda s: kappa(m, k, mp.exp(s)), mp.linspace(mp.log(a), mp.log(b), 9)); w0 = max(w0, abs(q/Kcl(m, k, a, b) - 1))
print('closed form of K_k against quadrature: relative error', mp.nstr(w0, 3)); assert w0 < mp.mpf(10)**(-30)
# large m
mn = {}
for m in (30, 77, 150, 299):
    for C in [mp.mpf(x) for x in ('1e-12', '1e-5', '1e-3', '0.02', '0.1', '0.3', '1', '1.7', '1.999', '2', '2.0001', '2.5', '3.3', '4')]:
        b = betas(m, C)
        for k in {0, 1, 2, 3, m//2, m - 3, m - 2, m - 1, m}:
            kp = kappa(m, k, C)
            if C <= 2: v = 2/(C + 2) - abs(b[k] - kp); key = '(i)'
            else: v = min(b[k] - kp, (1 + mp.mpf(1)/(2*m - 3))*kp - b[k]); key = '(ii)'
            assert v >= 0 or abs(v) < mp.mpf(10)**(-45), (m, k, C, v); mn[key] = min(mn.get(key, 9), v)
    # definition against the recursion
    C = mp.mpf('0.37'); b = betas(m, C)
    for k in (0, 1, m - 1):
        h = mp.mpf(10)**(-25); d = (logg(m, k, C*mp.exp(h)) - logg(m, k, C*mp.exp(-h)))/(2*h); assert abs(d - b[k]) < mp.mpf(10)**(-20)
print('Lemma 9.3 for m = 30, 77, 150, 299; smallest margins', {a: mp.nstr(b, 5) for a, b in mn.items()}, f'{time.time() - t0:.0f} s', flush=True)
# Corollary 9.4
lo = {'E-|L-K|': mp.mpf(9), 'K0-Kk': mp.mpf(9)}; cnt = 0; worst = mp.mpf(0); argm = None
pairs = [('1e-9', '1e-8'), ('1e-9', '4'), ('1e-3', '2'), ('1.9999', '2'), ('1.9999', '2.0001'), ('1.9999', '4'), ('1', '4'), ('0.5', '3'), ('1', '1.0001'), ('0.01', '0.0100001'), ('1.999999', '3.99'), ('1.5', '3')]
for m in (6, 7, 8, 9, 13, 20, 45):
    for a, b in [(mp.mpf(a), mp.mpf(b)) for a, b in pairs] + [(lambda u, v: (u, u + (4 - u)*v))(mp.mpf(random.uniform(.001, 1.999)), mp.mpf(random.uniform(.001, 1))) for _ in range(12)]:
        tau = mp.log(b/a); E = mp.log(b/a) - mp.log((b + 2)/(a + 2)); K0 = Kcl(m, 0, a, b); worst = max(worst, abs(K0 + m*E - m*tau)/(m*tau))
        for k in range(m + 1):
            K = Kcl(m, k, a, b); L = logg(m, k, b) - logg(m, k, a); v = (E - abs(L - K))/E; cnt += 1
            assert K >= 0 and K <= K0*(1 + mp.mpf(10)**(-40)) and v > 0, (m, k, a, b)
            if v < lo['E-|L-K|']: lo['E-|L-K|'] = v; argm = (m, k, mp.nstr(a, 6), mp.nstr(b, 6))
            if k: lo['K0-Kk'] = min(lo['K0-Kk'], (K0 - K)/K0)
print('Corollary 9.4:', cnt, 'cases; K_0+mE = m tau to', mp.nstr(worst, 3), '; smallest relative margins', {a: mp.nstr(b, 5) for a, b in lo.items()}, 'at', argm, f'{time.time() - t0:.0f} s')
# is m >= 6 needed for the proof of the corollary only, or for the statement?  smallest margin for m = 2..5
for m in (2, 3, 4, 5):
    best = mp.mpf(9); arg = None
    for a, b in [(mp.mpf('1.99999'), mp.mpf(x)/20) for x in range(42, 81, 2)] + [(mp.mpf('1.99999'), mp.mpf('2.0001')), (mp.mpf('1.99999'), mp.mpf('2.01'))]:
        E = mp.log(b/a) - mp.log((b + 2)/(a + 2))
        for k in range(m):
            v = (E - abs(logg(m, k, b) - logg(m, k, a) - Kcl(m, k, a, b)))/E
            if v < best: best = v; arg = (k, mp.nstr(b, 5))
    print('  m =', m, 'smallest (E-|L-K|)/E for C_2 = 1.99999:', mp.nstr(best, 4), 'at (k, C_1) =', arg)
