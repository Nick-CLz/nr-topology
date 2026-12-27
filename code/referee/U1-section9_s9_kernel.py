# U1 / s9: Theorem 9.1 and every inequality of Section 9.4 at random and extreme points, with 60 digits; closed form for K_k (see s3)
import mpmath as mp, random, time, sys
from math import factorial
mp.mp.dps = 60; random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 1); t0 = time.time()
GA = {}
def gam(m):
    if m not in GA: GA[m] = [[factorial(m)//(factorial(l)*factorial(l + k)*factorial(m - 2*l - k)) for l in range((m - k)//2 + 1)] for k in range(m + 1)]
    return GA[m]
def lg(m, C): return [mp.log(mp.fsum(c*C**(m - 2*l - k) for l, c in enumerate(row))) for k, row in enumerate(gam(m))]
def Kcl(m, k, C2, C1):
    if k == m: return mp.mpf(0)
    a2 = mp.mpf(m*m - k*k)
    def prim(C): w = mp.sqrt(k*k + 4*a2/C**2); return -m*mp.log(w + m) + mp.mpf(m - k)/2*mp.log(4*a2/C**2/(w + k)) + mp.mpf(m + k)/2*mp.log(w + k)
    return prim(C2) - prim(C1)
tol = mp.mpf(10)**(-40)
stat = {}
def low(key, v, where):
    if key not in stat or v < stat[key][0]: stat[key] = (v, where)
ext = ['1e-15', '1e-6', '0.01', '0.3', '1', '1.5', '1.9', '1.999999', '1.99999999999']
tops = ['2', '2.0000001', '3', '3.999999', '4', '4.0000001', '5', '100', '1e9']
def cases():
    for a in ext:
        for b in tops: yield mp.mpf(a), mp.mpf(b)
        for f in ('1e-9', '1e-3', '0.5', '3', '50'):
            yield mp.mpf(a), mp.mpf(a)*(1 + mp.mpf(f))
    for _ in range(25): a = mp.mpf(random.uniform(.0001, 1.9999)); yield a, a*mp.exp(mp.mpf(random.uniform(0, 1))**3*4)
half = mp.mpf(1)/2; cnt = 0
for m in (8, 9, 12, 21):
    n = m + 1; ck = [1 - mp.mpf(k)/n for k in range(m + 1)]; ths = [mp.pi*mp.mpf(j)/(4*n) for j in range(0, 4*n + 1)] + [2*mp.pi*j/n + e for j in (1, 2, n//2) for e in (mp.mpf('1e-6'), mp.mpf('-1e-4'))]
    cos = [[mp.cos(k*t) for k in range(m + 1)] for t in ths]
    for C2, C1 in cases():
        tau = mp.log(C1/C2); w = (m, mp.nstr(C2, 8), mp.nstr(C1, 8)); la, lb = lg(m, C1), lg(m, C2); L = [p - q for p, q in zip(la, lb)]; M = m*tau
        ch = [mp.cosh(v) for v in L]; V = min(mp.cosh(M) + 2*mp.fsum(ck[k]*ch[k]*c[k] for k in range(1, m + 1)) for c in cos); low('calV/(cosh(m tau)-1)', V/(mp.cosh(M) - 1), w); cnt += 1
        assert V > 0 and L[m] == 0 and all(-tol <= L[k] <= (m - k)*tau + tol for k in range(m + 1)) and L[0] < M
        if C1 <= 4:
            K = [Kcl(m, k, C2, C1) for k in range(m + 1)]; E = tau - mp.log((C1 + 2)/(C2 + 2)); assert abs(K[0] + m*E - M) < tol
            N = min(mp.cosh(K[0]) + 2*mp.fsum(ck[k]*mp.cosh(K[k])*c[k] for k in range(1, m + 1)) for c in cos); assert N > -tol; low('N/(cosh K_0-1)', N/(mp.cosh(K[0]) - 1), w)
            for k in range(m + 1):
                assert abs(L[k]) <= K[k] + E + tol and abs(2*K[k] - L[k]) <= K[k] + E + tol
                A = abs(ch[k] - mp.cosh(K[k])); Bq = mp.cosh(K[k] + E) - mp.cosh(K[k]); D = mp.cosh(K[0] + E) - mp.cosh(K[0]); T = (mp.cosh(M) - mp.cosh(K[0]))/m
                assert A <= Bq + tol*mp.cosh(M) and Bq <= D + tol*mp.cosh(M) and D <= T*(1 + tol)
            sl = mp.cosh(M) - mp.cosh(K[0]) - 2*mp.fsum(ck[k]*abs(ch[k] - mp.cosh(K[k])) for k in range(1, m)); low('(52), relative', sl/(mp.cosh(M) - mp.cosh(K[0])), w); assert sl > 0
        if C1 >= 4:
            assert tau > mp.log(2); rho = mp.mpf('0.774')
            for k in range(1, m + 1): assert mp.exp(L[k] - M) <= mp.mpf(2)**(-k)*(1 + tol)
            for k in (1, 2): assert mp.exp(L[k] - M) <= (half*mp.mpf(1.5)**(1 + mp.mpf(1)/(2*m - 3)))**m*(1 + tol) and mp.exp(L[k] - M) < rho**m
            br = mp.mpf(m)/2**(m + 1) + mp.mpf(2*m - 1)/(m + 1)*rho**m + mp.mpf(1)/4; S = 2*mp.fsum(ck[k]*ch[k] for k in range(1, m + 1)); mid = mp.mpf(m)/2 + mp.fsum(ck[k]*mp.exp(L[k]) for k in range(1, m + 1))
            assert S <= mid*(1 + tol) and mid <= mp.exp(M)*br and br < mp.mpf('0.481') and S < mp.exp(M)/2 and mp.exp(-M)/2 > 0; low('1/2 - S/e^{m tau}', half - S/mp.exp(M), w)
    print('  m =', m, 'done', f'{time.time() - t0:.0f} s', flush=True)
print(cnt, 'pairs (C_2, C_1);  smallest:'); [print('   ', a, mp.nstr(v, 6), 'at (m, C_2, C_1) =', w) for a, (v, w) in stat.items()]
