# U1 / s2: Lemma 9.3, Step 1, and the intermediate claims of its proof in EXACT arithmetic.
# beta_{m,k}(C) is rational for rational C; kappa = D/(m+W), W^2 rational: comparisons of kappa with rational numbers are decided by squaring.
from fractions import Fraction as F
from math import factorial
import time, sys, random
t0 = time.time()
def gam(m, k, l): return factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2*l - k))
def beta(m, k, C):
    """C g'/g from the definition (no recursion)"""
    a = b = F(0); X = C * C
    # g = sum gamma C^(m-2l-k) ; factor out C^{lowest}
    e0 = (m - k) % 2; L = (m - k) // 2
    p = F(1)
    for j in range(L + 1):           # exponent e0+2j, l = L-j
        c = gam(m, k, L - j); a += (e0 + 2*j) * c * p; b += c * p; p *= X
    return a / b
def W2(m, k, C): return k*k + F(4) / (C*C) * (m*m - k*k)
def cmpW(m, k, C, q):
    """sign of W - q for rational q"""
    w2 = W2(m, k, C)
    if q < 0: return 1
    d = w2 - q*q
    return (d > 0) - (d < 0)
def kap_cmp(m, k, C, q):
    """sign of kappa_{m,k}(C) - q, q rational"""
    D = F(m*m - k*k)
    if D == 0: return (0 > q) - (0 < q)
    if q <= 0: return 1
    # kappa > q  <=>  m + W < D/q  <=>  W < D/q - m
    return -cmpW(m, k, C, D / q - m)
Cs1 = [F(1, 10**9), F(1, 10**4), F(1, 100), F(1, 10), F(1, 3), F(1, 2), F(3, 4), F(1), F(5, 4), F(3, 2), F(7, 4), F(19, 10), F(199, 100), 2 - F(1, 10**6), F(2)]
Cs2 = [F(2), 2 + F(1, 10**6), F(201, 100), F(21, 10), F(5, 2), F(3), F(7, 2), F(39, 10), 4 - F(1, 10**6), F(4)]
Cs3 = [F(5), F(10), F(100), F(10**6)]
random.seed(1)
cnt = 0; mini = 1.0; eqs = []
MM = list(range(1, 27)) + [33, 48]
for m in MM:
    for C in Cs1 + Cs2 + Cs3 + [F(random.randint(1, 4000), 1000) for _ in range(4)]:
        rho = 4/(C*C) - 1
        for k in range(m + 1):
            b = beta(m, k, C); assert 0 <= b <= m - k and (k > 0 or m < 2 or b < m)
            bp = beta(m + 1, k, C); assert abs(bp - b) <= 1, ('step1', m, k, C)
            assert (2*m + 1 + rho*b)*bp == (m + 1)**2 - k*k and 2*m + 1 + rho*b > 0
            if k < m:
                bq = beta(m - 1, k, C); dl = b - bq; assert abs(dl) <= 1
                assert (2 + rho*(1 + dl))*b >= 0 and (2 - rho*(1 - dl))*b <= 4*b <= 4*m + 2
            assert kap_cmp(m, k, C, F(m)) <= 0 and kap_cmp(m, k, C, F(0)) >= 0
            if C <= 2:
                e = 2/(C + 2)
                # kappa >= beta - e and kappa <= beta + e;   and the stronger bound kappa - beta <= 1/2 of the proof
                assert kap_cmp(m, k, C, b - e) >= 0 and kap_cmp(m, k, C, b + F(1, 2)) <= 0, ('(i)', m, k, C)
                if kap_cmp(m, k, C, b - e) == 0: eqs.append((m, k, C))
                if k < m:
                    z = C/(C + 2); d = F(m*m - k*k, m)
                    assert cmpW(m, k, C, 2*m/C) <= 0 and kap_cmp(m, k, C, z*d) >= 0                 # W <= 2m/C, kappa >= z d
                    assert 2*z*m + (1 - 2*z)*d >= d >= m - k >= b
                    # beta <= z(2m + rho kappa)   <=>  rho kappa >= beta/z - 2m
                    q = b/z - 2*m
                    assert (rho > 0 and kap_cmp(m, k, C, q/rho) >= 0) or (rho == 0 and q <= 0)
            if 2 <= C <= 4:
                assert kap_cmp(m, k, C, b) <= 0, ('(ii) lower', m, k, C)
                mu = {1: F(2), 2: F(3, 2)}.get(m) or 1 + F(1, 2*m - 3)
                assert kap_cmp(m, k, C, b/mu) >= 0, ('(ii) upper', m, k, C)                          # beta <= mu_m kappa
                if m >= 2: assert mu <= 1 + F(1, 2*m - 3)
                if k < m: assert -F(3, 4) <= rho <= 0
                # W >= 2m/C, xi = m - W <= m(1-2/C) <= m/2
                assert cmpW(m, k, C, 2*m/C) >= 0 and m*(1 - 2/C) <= F(m, 2)
                # kappa_{m+1}/(m+1) >= kappa_m/m : W_m/m decreasing in m and numerator increasing: check through W^2/m^2
                if m >= 1: assert W2(m + 1, k, C)/(m + 1)**2 <= W2(m, k, C)/F(m*m)
            cnt += 1
print('exact cases:', cnt, ' equality in (i) (beta - kappa = 2/(C+2)):', sorted(set((a, b) for a, b, _ in eqs)), f'{time.time() - t0:.0f} s')
