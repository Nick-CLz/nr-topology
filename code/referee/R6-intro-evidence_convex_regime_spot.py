"""R6-intro-evidence: independent spot check (mpmath, 50 digits) related to the sentence of Section 10
"A separate check with 50-digit arithmetic at e^{2 y2} = 2 n^3 (n <= 120, D in [1e-6, 8]) confirmed every inequality
in the proof of Theorem 8.2", and to Conjecture 10.1.

(1) For values of n NOT in the list of code/check_explicit.py (which has n in {3,4,5,8,13,19,30,60,120}) and for
    X = e^{2 y2} in {2 n^3, 3 n^3, 20 n^3}:  all second differences D_j >= 0, D_1 > 0  (conclusion of Theorem 8.2).
(2) Observation: in Lemma 4.1 the term j = n is D_n S_n = (1/n) S_n = F_n.  Hence, whenever (d_k) is convex,
        Omega = V_0 - F_n = sum_{j<n} D_j S_j >= D_1 > 0,
    i.e. Conjecture 10.1 HOLDS in the regime of Theorem 8.2 (e^{2 y2} >= 2 n^3).  Checked numerically here:
    min over a theta grid of (Omega - D_1)/D_1 >= 0.
h_k via the backward recurrence (verified in R6-intro-evidence_mp_checks.py).  Run: python3 R6-intro-evidence_convex_regime_spot.py
"""
import mpmath as mp

mp.mp.dps = 50


def logh(n, y):
    m = n - 1
    ch = mp.cosh(y)
    inv_next = mp.mpf(0)
    out = [mp.mpf(0)] * (m + 1)
    for k in range(m, 0, -1):
        rho = ((m + k + 1) * inv_next + 2 * k * ch) / (m - k + 1)
        out[k - 1] = out[k] + mp.log(rho)
        inv_next = 1 / rho
    return out


if __name__ == '__main__':
    Dlist = ['1e-6', '1e-4', '1e-2', '0.1', '0.4', '1', '1.01', '2.5', '8', '20']
    for n in (3, 6, 7, 11, 25, 47, 101, 250):
        m = n - 1
        nviol = 0; minD1 = mp.inf; minOm = mp.inf; minrel = mp.inf
        for C in (2, 3, 20):
            y2 = mp.log(mp.mpf(C) * n ** 3) / 2
            l2 = logh(n, y2)
            for Ds in Dlist:
                D = mp.mpf(Ds)
                l1 = logh(n, y2 + D)
                L = [l1[k] - l2[k] for k in range(m + 1)]
                den = mp.cosh(m * D) - 1
                # e_k = d_k - c_k (same second differences as d_k for j < n)
                e = [den] + [(1 - mp.mpf(k) / n) * (mp.cosh(L[k]) - 1) for k in range(1, m + 1)] + [mp.mpf(0)]
                Dj = [e[j - 1] - 2 * e[j] + e[j + 1] for j in range(1, m + 1)]       # j = 1..m ; D_n = 1/n
                if min(Dj) < 0 or Dj[0] <= 0:
                    nviol += 1
                minD1 = min(minD1, Dj[0] / den)
                minrel = min(minrel, min(Dj) / den)
                if n <= 101:
                    for i in range(0, 25):
                        th = mp.pi * i / 24
                        Om = e[0] + 2 * mp.fsum(e[k] * mp.cos(k * th) for k in range(1, m + 1))
                        minOm = min(minOm, (Om - Dj[0]) / Dj[0])
        print(f"   n={n:4d}: (C,D) cases with a negative D_j or D_1 <= 0: {nviol}/30;  min D_1/(cosh mD - 1) = {mp.nstr(minD1, 5)};"
              f"  min_j D_j/(cosh mD - 1) = {mp.nstr(minrel, 3)};  min over theta grid of (Omega - D_1)/D_1 = "
              f"{mp.nstr(minOm, 4) if n <= 101 else 'not computed'}")
