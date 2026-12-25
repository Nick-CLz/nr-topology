# NOTE (2026-12-25): this script checks the inequalities of the FIRST proof of Theorem thm:convex (threshold
# e^{2 y_2} >= 2 n^3; labels eq:gbound, eq:epsbound, eq:star), which was verified by referees R4 and R9 and then
# replaced in the paper by a shorter proof with the better threshold X_n < (3/4) n^3. The current proof is checked
# by check_convex.py. This file is kept because the referee reports refer to it.
"""Sanity checks for the explicit large-radius theorem (paper, Section 8).

Checks, for several n:
 (1) p_k(t) = sum_b C(m,b) C(m,b+k) t^b has m-k negative real roots; their sum is m(m-k)/(k+1);
     the root set is closed under a -> 1/a.
 (2) b_k(y) = h_k'/h_k = sum_i (1 - 2 a_i/(a_i + e^{2y})) (product formula).
 (3) the intermediate bounds  delta_k <= s1(k) Q,  delta_k >= s1(k) Q - s2(k) Q2,
     g_j >= D (1 - m^2/X),  eps_j <= A_j Q + s1(j)^2 Q2.
 (4) the conclusion: with X = e^{2 y2} = 2 n^3 all second differences D_j of
     d_0 = cosh(mD), d_k = c_k cosh(L_k), d_n = 0 are >= 0 and D_1 > 0, for a grid of D.
All in mpmath (50 digits) so that nothing depends on float cancellation.
Run:  python3 check_explicit.py
"""
import sys
import mpmath as mp

mp.mp.dps = 50


def binom(n, k):
    return mp.binomial(n, k)


def h_and_b(m, k, y):
    """h_k(y) and b_k(y) = h_k'/h_k from the defining sum."""
    h = mp.mpf(0)
    dh = mp.mpf(0)
    for b in range(0, m - k + 1):
        c = binom(m, b) * binom(m, b + k)
        e = 2 * b + k - m
        t = c * mp.exp(e * y)
        h += t
        dh += e * t
    return h, dh / h


def L_exact(m, k, y1, y2):
    h1, _ = h_and_b(m, k, y1)
    h2, _ = h_and_b(m, k, y2)
    return mp.log(h1 / h2)


def roots_pk(m, k):
    coeffs = [binom(m, b) * binom(m, b + k) for b in range(0, m - k + 1)]  # ascending
    if m - k == 0:
        return []
    rts = mp.polyroots(list(reversed(coeffs)), maxsteps=2000, extraprec=400)
    return rts


def check_roots(n):
    m = n - 1
    worst_im = mp.mpf(0)
    worst_sum = mp.mpf(0)
    worst_pal = mp.mpf(0)
    worst_b = mp.mpf(0)
    for k in range(0, m):
        rts = roots_pk(m, k)
        a = [-r for r in rts]
        for r in rts:
            worst_im = max(worst_im, abs(mp.im(r)) / (1 + abs(r)))
            assert mp.re(r) < 0, (n, k, r)
        a = sorted([mp.re(v) for v in a])
        s1 = mp.fsum(a)
        worst_sum = max(worst_sum, abs(s1 - mp.mpf(m) * (m - k) / (k + 1)) / s1)
        inv = sorted([1 / v for v in a])
        worst_pal = max(worst_pal, max(abs(u - v) / v for u, v in zip(a, inv)))
        for y in [mp.mpf('0.3'), mp.mpf(1), mp.mpf(3)]:
            _, b = h_and_b(m, k, y)
            b2 = mp.fsum(1 - 2 * v / (v + mp.exp(2 * y)) for v in a)
            worst_b = max(worst_b, abs(b - b2) / (1 + abs(b)))
    return worst_im, worst_sum, worst_pal, worst_b


def check_bounds_and_convexity(n, Dlist, C=2):
    m = n - 1
    X = mp.mpf(C) * n ** 3
    y2 = mp.log(X) / 2
    s1 = lambda k: mp.mpf(m) * (m - k) / (k + 1)
    res = {'min_D1': None, 'min_Dj': None, 'bound_viol': 0, 'min_star_slack': None}
    for D in Dlist:
        D = mp.mpf(D)
        y1 = y2 + D
        L = [L_exact(m, k, y1, y2) for k in range(0, m + 1)]
        delta = [(m - k) * D - L[k] for k in range(0, m + 1)]
        Q = (1 - mp.exp(-2 * D)) / X
        Q2 = (1 - mp.exp(-4 * D)) / (2 * X ** 2)
        tol = mp.mpf(10) ** (-35)
        for k in range(0, m + 1):
            if delta[k] > s1(k) * Q + tol or delta[k] < -tol:
                res['bound_viol'] += 1
            if delta[k] < s1(k) * Q - s1(k) ** 2 * Q2 - tol:
                res['bound_viol'] += 1
        u = [mp.cosh(v) for v in L]
        for j in range(1, m):
            g = (L[j - 1] - L[j + 1]) / 2
            eps = L[j] - (L[j - 1] + L[j + 1]) / 2
            A = mp.mpf(m) * (m + 1) / (j * (j + 1) * (j + 2))
            if g < D * (1 - mp.mpf(m) ** 2 / X) - tol:
                res['bound_viol'] += 1
            if eps > A * Q + s1(j) ** 2 * Q2 + tol:
                res['bound_viol'] += 1
            slack = mp.log(mp.cosh(g)) - max(eps, 0) * mp.tanh(L[j])
            rel = slack / mp.log(mp.cosh(g))
            if res['min_star_slack'] is None or rel < res['min_star_slack']:
                res['min_star_slack'] = rel
            d2u = u[j - 1] - 2 * u[j] + u[j + 1]
            if d2u < -tol:
                res['bound_viol'] += 1
        c = [1 - mp.mpf(k) / n for k in range(0, n + 1)]
        d = [mp.cosh(m * D)] + [c[k] * u[k] for k in range(1, m + 1)] + [mp.mpf(0), mp.mpf(0)]
        Dj = [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, n + 1)]
        scale = mp.cosh(m * D)
        mn = min(Dj) / scale
        if res['min_Dj'] is None or mn < res['min_Dj']:
            res['min_Dj'] = mn
        r1 = Dj[0] / (mp.cosh(m * D) - 1)
        if res['min_D1'] is None or r1 < res['min_D1']:
            res['min_D1'] = r1
    return res


def threshold_scan(n, Dlist):
    """Smallest C on a grid such that all D_j >= 0 for X = C n^3 (numerical truth, for comparison)."""
    m = n - 1
    for C in [mp.mpf(x) for x in ['0.02', '0.03', '0.05', '0.07', '0.1', '0.15', '0.2', '0.3', '0.5', '1', '2']]:
        X = C * n ** 3
        if X <= 1:
            continue
        y2 = mp.log(X) / 2
        ok = True
        for D in Dlist:
            D = mp.mpf(D)
            y1 = y2 + D
            L = [L_exact(m, k, y1, y2) for k in range(0, m + 1)]
            u = [mp.cosh(v) for v in L]
            c = [1 - mp.mpf(k) / n for k in range(0, n + 1)]
            d = [mp.cosh(m * D)] + [c[k] * u[k] for k in range(1, m + 1)] + [mp.mpf(0), mp.mpf(0)]
            Dj = [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, n + 1)]
            if min(Dj) < 0:
                ok = False
                break
        if ok:
            return C
    return None


if __name__ == '__main__':
    print('(1)-(2) roots of p_k and product formula')
    for n in [3, 4, 5, 8, 13, 19, 30]:
        wi, ws, wp, wb = check_roots(n)
        print(f'  n={n:3d}  max|Im root|/(1+|root|)={mp.nstr(wi, 3)}  max rel err sum of roots={mp.nstr(ws, 3)}'
              f'  palindromy err={mp.nstr(wp, 3)}  b_k formula err={mp.nstr(wb, 3)}')
    Dlist = ['1e-6', '1e-4', '1e-3', '0.01', '0.03', '0.1', '0.3', '0.7', '1', '1.5', '3', '8']
    print('(3)-(4) bounds and convexity at X = e^{2 y2} = 2 n^3')
    for n in [3, 4, 5, 8, 13, 19, 30, 60, 120]:
        r = check_bounds_and_convexity(n, Dlist)
        print(f'  n={n:4d}  violations={r["bound_viol"]}  min_j D_j/cosh(mD)={mp.nstr(r["min_Dj"], 4)}'
              f'  min D_1/(cosh(mD)-1)={mp.nstr(r["min_D1"], 4)}  min rel slack in (*)={mp.nstr(r["min_star_slack"], 4)}')
    print('(5) numerical convexity threshold: smallest grid C with all D_j >= 0 at X = C n^3')
    for n in [3, 5, 8, 19, 40, 80]:
        print(f'  n={n:3d}  C_num={threshold_scan(n, Dlist)}')
