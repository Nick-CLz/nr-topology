"""A05_verify_chain.py -- mpmath (34 digits) validation of EVERY step of the proof of Theorem 1 of attempt A05.

For each (n, y2, tau) the script evaluates psi_k, b_k straight from the defining sums and checks:
 (1) N_k = m-k-b_k is strictly decreasing in k and  N_k <= 2 e^{-2y} m(m-k)/(k+1)            [Lemma 3]
 (2) the Riccati-route bound  N_k <= 2m(m-k) sum_{j>=1} e^{-2jy}/(j+k)                        [Lemma 3, second proof]
 (3) 0 <= delta_k <= A_k,  delta_k decreasing in k,  delta_k <= m(m-k)/(k+1) (e^{-2y2}-e^{-2y1})
 (4) e'_k = cosh(A_k) - cosh(L_k) is nonincreasing in k                                         [Lemma 4]
 (5) T_p (definition) = Tinf_p - R_p,  Tinf_p = sinh(m tau) sinh(tau)/(cosh tau - cos(pi p/m))  [Lemma 1]
 (6) Vtilde(th) (definition, Fejer weights) = (1/2m) sum_p T_p F_n(th - pi p/m)                 [Lemma 1]
 (7) Abel bound R_p <= e'_1 (1/s_p - 1) and triangle bound R_p <= 2 sum e'_k                    [Lemma 5]
 (8) final:  T_p >= (1 - kappa x (2-x)) Tinf_p  for all p,   kappa = m(m-1)/(2 e^{2 y2}), x = e^{-tau}   [Theorem 1]
Printed numbers are the worst slack found (all slacks must be >= 0 up to rounding).
"""
import sys, time
import os
import mpmath as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import A05_tools as T

mp.mp.dps = 34
TOL = mp.mpf(10) ** (-24)

def check(n, y2, tau, lb, nth=4):
    m = n - 1
    y2 = mp.mpf(y2); tau = mp.mpf(tau); y1 = y2 + tau
    psi1, b1 = T.mp_psi_b(n, y1, lb)
    psi2, b2 = T.mp_psi_b(n, y2, lb)
    res = {}
    # (1),(2)
    s1 = mp.inf; s1b = mp.inf; s2 = mp.inf
    for (y, b) in ((y1, b1), (y2, b2)):
        N = [m - k - b[k] for k in range(m + 1)]
        pw = None
        if y >= mp.mpf('0.3'):                       # truncated series; the neglected tail is positive, so the check is conservative
            J = int(40 * mp.log(10) / (2 * y)) + 2
            q2 = mp.exp(-2 * y); pw = [mp.mpf(1)]
            for j in range(1, J): pw.append(pw[-1] * q2)
        for k in range(m):
            s1 = min(s1, N[k] - N[k + 1])
            s1b = min(s1b, 2 * mp.exp(-2 * y) * m * (m - k) / mp.mpf(k + 1) - N[k])
            if pw is not None:
                ric = 2 * m * (m - k) * mp.fsum(pw[j] / (j + k) for j in range(1, len(pw)))
                s2 = min(s2, ric - N[k])
    res['N_k-N_{k+1}'] = s1; res['rootbound-N_k'] = s1b; res['riccatibound-N_k'] = s2
    # (3),(4)
    A = [(m - k) * tau for k in range(m + 1)]
    L = [psi1[k] - psi2[k] for k in range(m + 1)]
    dl = [A[k] - L[k] for k in range(m + 1)]
    Q = mp.exp(-2 * y2) - mp.exp(-2 * y1)
    res['delta_k>=0'] = min(dl[k] for k in range(m))            # delta_m = 0
    res['A_k-delta_k'] = min(L[k] for k in range(m + 1))
    res['delta_k-delta_{k+1}'] = min(dl[k] - dl[k + 1] for k in range(m))
    res['Qbound-delta_k'] = min(m * (m - k) / mp.mpf(k + 1) * Q - dl[k] for k in range(m))
    e = [mp.cosh(A[k]) - mp.cosh(L[k]) for k in range(m + 1)]
    res["e'_k-e'_{k+1}"] = min(e[k] - e[k + 1] for k in range(1, m))
    # (5)
    ct = [mp.cos(mp.pi * j / m) for j in range(2 * m)]
    t = [mp.cosh(m * tau)] + [mp.cosh(L[k]) for k in range(1, m + 1)]
    Tp = [t[0] + 2 * mp.fsum(t[k] * ct[(p * k) % (2 * m)] for k in range(1, m)) + (-1) ** p for p in range(2 * m)]
    Tinf = [mp.sinh(m * tau) * mp.sinh(tau) / (mp.cosh(tau) - ct[p]) for p in range(2 * m)]
    R = [2 * mp.fsum(e[k] * ct[(p * k) % (2 * m)] for k in range(1, m)) for p in range(2 * m)]
    res['|T-(Tinf-R)|/Tinf'] = max(abs(Tp[p] - (Tinf[p] - R[p])) / Tinf[p] for p in range(2 * m))
    # closed form of Tinf against its definition
    Tinf_def = [mp.cosh(m * tau) + 2 * mp.fsum(mp.cosh((m - k) * tau) * ct[(p * k) % (2 * m)] for k in range(1, m)) + (-1) ** p
                for p in range(0, 2 * m, max(1, m // 3))]
    res['|Tinf closed-def|/Tinf'] = max(abs(Tinf_def[i] - Tinf[p]) / Tinf[p] for i, p in enumerate(range(0, 2 * m, max(1, m // 3))))
    # (6)
    worst6 = mp.mpf(0)
    for j in range(nth):
        th = mp.mpf('0.37') + j * mp.mpf('1.2345')
        V = t[0] + 2 * mp.fsum((1 - mp.mpf(k) / n) * t[k] * mp.cos(k * th) for k in range(1, m + 1))
        V2 = mp.fsum(Tp[p] * T.mp_fejer(n, th - mp.pi * p / m) for p in range(2 * m)) / (2 * m)
        worst6 = max(worst6, abs(V - V2) / t[0])
    res['|V-(1/2m)sum T_p F_n|/cosh(m tau)'] = worst6
    # (7)
    s7a = mp.inf; s7b = mp.inf
    sum_e = mp.fsum(e[1:m])
    for p in range(1, 2 * m):
        sp_ = mp.sin(mp.pi * p / (2 * m))
        s7a = min(s7a, (e[1] * (1 / sp_ - 1) - R[p]) / Tinf[p])
        s7b = min(s7b, (2 * sum_e - R[p]) / Tinf[p])
    res['(Abel-R_p)/Tinf'] = s7a; res['(triangle-R_p)/Tinf'] = s7b
    # (8)
    kappa = m * (m - 1) / (2 * mp.exp(2 * y2)); x = mp.exp(-tau)
    fac = 1 - kappa * x * (2 - x)
    res['min T/Tinf'] = min(Tp[p] / Tinf[p] for p in range(2 * m))
    res['T/Tinf-(1-kappa x(2-x))'] = min(Tp[p] / Tinf[p] for p in range(2 * m)) - fac
    res['kappa'] = kappa
    return res

if __name__ == '__main__':
    t0 = time.time()
    keys_ge0 = ['N_k-N_{k+1}', 'rootbound-N_k', 'riccatibound-N_k', 'delta_k>=0', 'A_k-delta_k', 'delta_k-delta_{k+1}',
                'Qbound-delta_k', "e'_k-e'_{k+1}", '(Abel-R_p)/Tinf', '(triangle-R_p)/Tinf', 'T/Tinf-(1-kappa x(2-x))']
    keys_eq0 = ['|T-(Tinf-R)|/Tinf', '|Tinf closed-def|/Tinf', '|V-(1/2m)sum T_p F_n|/cosh(m tau)']
    glob_min = {k: mp.inf for k in keys_ge0}; glob_max = {k: mp.mpf(0) for k in keys_eq0}
    ncase = 0; all_ok = True
    for n in (3, 4, 5, 7, 12, 19, 40, 80):
        m = n - 1
        lb = T.mp_logbinom_table(m)
        ystar = mp.log(mp.mpf(m * (m - 1)) / 2) / 2          # kappa = 1
        worstT = (mp.inf, None)
        for y2 in (ystar, ystar + mp.mpf('0.5'), ystar + 2, max(ystar - mp.mpf('0.8'), mp.mpf(0)), mp.mpf('0.05')):
            for tau in ('1e-5', '0.003', '0.05', '0.3', '0.8', '2', '7'):
                r = check(n, y2, tau, lb)
                ncase += 1
                for k in keys_ge0:
                    glob_min[k] = min(glob_min[k], r[k])
                    if r[k] < -TOL: all_ok = False; print("   VIOLATION", n, mp.nstr(y2, 6), tau, k, mp.nstr(r[k], 8))
                for k in keys_eq0:
                    glob_max[k] = max(glob_max[k], r[k])
                    if r[k] > mp.mpf(10) ** (-22): all_ok = False; print("   MISMATCH", n, mp.nstr(y2, 6), tau, k, mp.nstr(r[k], 8))
                if abs(y2 - ystar) < mp.mpf(10) ** (-30) and r['min T/Tinf'] < worstT[0]:
                    worstT = (r['min T/Tinf'], tau)
        print(f"n={n:3d}: e^y* = {mp.nstr(mp.exp(ystar), 8)};  at y2 = y* (kappa = 1): min over tau-list and all p of T_p/Tinf_p = {mp.nstr(worstT[0], 8)} (tau={worstT[1]})   [{time.time()-t0:.0f}s]", flush=True)
    print(f"cases: {ncase} (n, y2, tau) triples, each with all k and all p")
    print("worst slack of each inequality (must be >= 0):")
    for k in keys_ge0: print(f"   {k:28s} {mp.nstr(glob_min[k], 6)}")
    print("largest discrepancy of each identity (must be at rounding level, ~1e-30):")
    for k in keys_eq0: print(f"   {k:36s} {mp.nstr(glob_max[k], 6)}")
    print("ALL CHECKS PASSED:", all_ok)
