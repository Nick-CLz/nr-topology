import mpmath as mp
from math import factorial
src = open('code/referee/U1-section9_s9_kernel.py').read().split('tol = mp.mpf')[0].replace("random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 1)", "random.seed(1)")
exec(src)
for dps in (60, 400, 2500):
    mp.mp.dps = dps; m = 8; n = 9; tol = mp.mpf(10)**(-40); half = mp.mpf(1)/2; ck = [1 - mp.mpf(k)/n for k in range(m + 1)]
    for C2, C1 in (('1e-15', '4'), ('1e-15', '1e9'), ('1.9', '5')):
        C2, C1 = mp.mpf(C2), mp.mpf(C1); tau = mp.log(C1/C2); M = m*tau; L = [p - q for p, q in zip(lg(m, C1), lg(m, C2))]; rho = mp.mpf('0.774')
        br = mp.mpf(m)/2**(m + 1) + mp.mpf(2*m - 1)/(m + 1)*rho**m + mp.mpf(1)/4; S = 2*mp.fsum(ck[k]*mp.cosh(L[k]) for k in range(1, m + 1)); mid = mp.mpf(m)/2 + mp.fsum(ck[k]*mp.exp(L[k]) for k in range(1, m + 1))
        print(dps, mp.nstr(C2, 3), mp.nstr(C1, 3), 'M =', mp.nstr(M, 6), '| S<=mid', S <= mid*(1 + tol), '| mid<=e^M br', mid <= mp.exp(M)*br, '| br<.481', br < mp.mpf('0.481'), '| S<e^M/2', S < mp.exp(M)/2, '| e^M/2<cosh M', mp.exp(M)/2 < mp.cosh(M))
