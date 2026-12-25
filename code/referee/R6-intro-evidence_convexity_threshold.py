"""R6-intro-evidence: where is the sequence (d_k) of Theorem 8.2 (thm:convex) convex?  Tests of
  - the paragraph "Convexity threshold" of Section 10 ("... convex for all tested pairs with y2 >= y_n^* and not
    convex for some pair below, where e^{y_n^*}/n^{3/2} in [0.11, 0.32]"),
  - Remark 8.6 (rem:sharpconvex: "for 3 <= n <= 1200 the sequence fails to be convex for some pairs as soon as
    e^{2 y2} drops below a threshold which lies between 10^-2 n^3 and 10^-1 n^3"),
  - the sentence of Section 1.3 "In this range the coefficient sequence is not convex".

d_0 = cosh(mD), d_k = c_k cosh L_k (1 <= k <= m), d_k = 0 (k >= n);  D_j = d_{j-1} - 2 d_j + d_{j+1}.
Part 1 (mpmath, 30 digits): n = 3..9, fine grid of (y2, D) including y2 = 0: minimum of D_j/(cosh mD - 1).
Part 2 (float64): infinitesimal condition.  D_j = (D^2/2) kappa_j(y) + O(D^3) for 1 <= j <= m, with
        kappa_1 = m^2 - 2 c_1 b_1^2 + c_2 b_2^2,  kappa_j = c_{j-1} b_{j-1}^2 - 2 c_j b_j^2 + c_{j+1} b_{j+1}^2 (j >= 2),
        b_k = h_k'/h_k.  Largest y with min_j kappa_j(y) < 0, for many n.
Part 3 (float64): threshold over finite separations: for each mD on a grid, the largest y2 at which some D_j < 0.
Part 4 (float64 + mpmath spot checks): for y2 below the threshold, WHICH separations D give a non-convex sequence?
        (tests whether 'not convex' in Section 1.3 / 10.3 is a small-separation phenomenon: it is not; the failing set
        is an interval 0 < D <= D_c(y2) with D_c of order 1 .. log n.)
Part 5 (exact integer arithmetic + mpmath 60 digits): at the unit circle, y2 = 0, y1 = D -> 0:
        L_k = (m^2-k^2) D^2/(2(2m-1)) + O(D^4)  (from the ODE h_k'' - 2m coth(y) h_k' + (m^2-k^2) h_k = 0), hence
        D_2 = d_1 - 2 d_2 + d_3 = P(m) D^4 / (8 n (2m-1)^2) + O(D^6),   P(m) = -4 m^3 + 20 m^2 + 50 m - 130,
        and P(m) > 0 for 2 <= m <= 6, P(m) < 0 for m >= 7: (d_k) is NOT convex near the unit circle iff n >= 8.
h_k and b_k are computed with backward recurrences (all terms positive); see R6-intro-evidence_mp_checks.py for
their verification against the defining sums.   Run: python3 R6-intro-evidence_convexity_threshold.py
"""
import sys, time
import numpy as np
import mpmath as mp


# ---------------------------------------------------------------- float core (vectorised over radii)
def tables(n, ys):
    m = n - 1
    ys = np.atleast_1d(np.asarray(ys, float))
    ch, sh = np.cosh(ys), np.sinh(ys)
    logh = np.zeros((len(ys), m + 1)); b = np.zeros((len(ys), m + 2))
    inv_next = np.zeros(len(ys))
    for k in range(m, 0, -1):
        rho = ((m + k + 1) * inv_next + 2 * k * ch) / (m - k + 1)
        logh[:, k - 1] = logh[:, k] + np.log(rho)
        b[:, k - 1] = (b[:, k + 1] * inv_next + 2 * k * sh) / rho
        inv_next = 1 / rho
    return logh, b[:, :m + 1]


def logsinh_half(x):
    """log(sinh(x/2)) for x > 0 without overflow."""
    x = np.asarray(x, float)
    return x / 2 + np.log(-np.expm1(-x)) - np.log(2.0)


def second_diffs_norm(n, L, mD):
    """D_j/(cosh mD - 1), j = 1..m, from L[k] = L_k (k = 0..m) -- uses cosh L - 1 = 2 sinh^2(L/2) (no cancellation
    in the individual terms).  (D_n = 1/n > 0 and D_j = 0 for j > n are not returned.)"""
    m = n - 1
    k = np.arange(m + 1); c = 1 - k / n
    with np.errstate(divide='ignore'):
        v = np.where(L > 0, np.exp(2 * (logsinh_half(np.maximum(L, 1e-300)) - logsinh_half(mD))), 0.0)   # (cosh L_k - 1)/(cosh mD - 1)
    e = c * v
    e[0] = 1.0                                    # d_0 - 1 = cosh mD - 1
    e = np.r_[e, 0.0]                             # index m+1
    return e[:-2] - 2 * e[1:-1] + e[2:]           # j = 1..m   (the constants c_k cancel: c_{j-1} - 2c_j + c_{j+1} = 0)


def kappa(n, b):
    """kappa_j, j = 1..m, from b[k] (k = 0..m)."""
    m = n - 1
    k = np.arange(m + 1); c = 1 - k / n
    e = c * b ** 2
    e[0] = m * m
    e = np.r_[e, 0.0]
    return e[:-2] - 2 * e[1:-1] + e[2:]


# ---------------------------------------------------------------- mpmath core
def logh_mp(n, y):
    m = n - 1
    ch = mp.cosh(y)
    inv_next = mp.mpf(0)
    logh = [mp.mpf(0)] * (m + 1)
    for k in range(m, 0, -1):
        rho = ((m + k + 1) * inv_next + 2 * k * ch) / (m - k + 1)
        logh[k - 1] = logh[k] + mp.log(rho)
        inv_next = 1 / rho
    return logh


def part1():
    mp.mp.dps = 30
    print("Part 1 (mpmath 30 digits): min over (y2, mD, j) of D_j/(cosh mD - 1);  y2 in {0} + 160-pt geometric grid in"
          " [1e-3, 40], mD in 60-pt geometric grid in [1e-4, 300]")
    ygrid = [mp.mpf(0)] + [mp.mpf(10) ** (-3 + (mp.log10(40) + 3) * i / 159) for i in range(160)]
    for n in range(3, 10):
        m = n - 1
        sgrid = [mp.mpf(10) ** (-4 + (mp.log10(300) + 4) * i / 59) for i in range(60)]
        worst = (mp.inf, None); nneg = 0; tot = 0
        base = {y: logh_mp(n, y) for y in ygrid}
        for y2 in ygrid:
            lh2 = base[y2]
            for s in sgrid:
                D = s / m
                lh1 = logh_mp(n, y2 + D)
                den = mp.cosh(m * D) - 1
                e = [den] + [(1 - mp.mpf(k) / n) * (mp.cosh(lh1[k] - lh2[k]) - 1) for k in range(1, m + 1)] + [mp.mpf(0)]
                Dj = [(e[j - 1] - 2 * e[j] + e[j + 1]) / den for j in range(1, m + 1)]
                mn = min(Dj); tot += 1
                if mn < 0: nneg += 1
                if mn < worst[0]:
                    worst = (mn, (mp.nstr(y2, 4), mp.nstr(s, 4), Dj.index(mn) + 1))
        print(f"   n={n}: non-convex pairs {nneg}/{tot};  min_j D_j/(cosh mD - 1) = {mp.nstr(worst[0], 5)} at (y2, mD, j) = {worst[1]}")


def part2():
    print("Part 2 (float): infinitesimal convexity, kappa_j(y);  y_inf(n) := sup{y >= 0 : min_j kappa_j(y) < 0}")
    for n in (3, 4, 5, 6, 7, 8, 9, 10, 12, 19, 50, 100, 300, 607, 1200, 5000, 20000):
        ys = np.linspace(0.0, 0.5 * np.log(2.0 * n ** 3) + 0.2, 1500)
        _, b = tables(n, ys)
        mins = np.array([kappa(n, b[i]).min() for i in range(len(ys))]) / (n - 1) ** 2
        neg = np.where(mins < -1e-13)[0]
        if len(neg) == 0:
            print(f"   n={n:6d}: min_j kappa_j(y) >= 0 on the whole grid y in [0, {ys[-1]:.2f}] (min kappa/m^2 = {mins.min():.3e})")
            continue
        lo, hi = ys[neg.max()], ys[neg.max() + 1]
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            _, bm = tables(n, [mid])
            if kappa(n, bm[0]).min() < 0: lo = mid
            else: hi = mid
        _, bm = tables(n, [lo])
        jbad = int(np.argmin(kappa(n, bm[0]))) + 1
        first = ys[neg.min()]
        print(f"   n={n:6d}: negative for y in [{first:.3f}, {lo:.4f});  e^(2 y_inf)/n^3 = {np.exp(2 * lo) / n ** 3:.5f},"
              f"  e^(y_inf)/n^1.5 = {np.exp(lo) / n ** 1.5:.4f};  critical index j = {jbad};  18*e^(2y_inf)/((m+1)^2 m) = {18 * np.exp(2 * lo) / (n * n * (n - 1)):.4f}")


def fails_at(n, y2, sgrid):
    """True if some D_j < 0 for some separation mD in sgrid.  Float; the test is on the RELATIVE second difference
    (e_{j-1} - 2 e_j + e_{j+1})/(e_{j-1} + 2 e_j + e_{j+1}) < -1e-9, which has the sign of D_j and does not become
    invisibly small near the unit circle (an absolute tolerance on D_j/(cosh mD - 1) misses the failures at y2 = 0)."""
    m = n - 1
    ys = np.r_[y2, y2 + sgrid / m]
    logh, _ = tables(n, ys)
    for i, s in enumerate(sgrid):
        L = logh[i + 1] - logh[0]
        if rel_second_diffs(n, L, s).min() < -1e-9:
            return True, s
    return False, None


def part3():
    print("Part 3 (float): threshold for finite separations: y*(n) := sup{y2 : some D_j < 0 for some mD in the grid}")
    print("        mD in 40-pt geometric grid in [0.01, 300];  bisection in y2")
    for n in (8, 19, 50, 100, 300, 607, 1200):
        t0 = time.time()
        m = n - 1
        sgrid = np.geomspace(0.01, 300.0, 40)
        ytop = 0.5 * np.log(2.0 * n ** 3)
        ycoarse = np.linspace(0.0, ytop, 80)
        flags = [fails_at(n, y, sgrid)[0] for y in ycoarse]
        if not any(flags):
            print(f"   n={n}: no failure found"); continue
        i = max(j for j, f in enumerate(flags) if f)
        if i == len(ycoarse) - 1:
            print(f"   n={n}: FAILS at e^(2y2) = 2 n^3 (!!)"); continue
        lo, hi = ycoarse[i], ycoarse[i + 1]
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            if fails_at(n, mid, sgrid)[0]: lo = mid
            else: hi = mid
        _, s_bad = fails_at(n, lo, sgrid[::-1])
        allfail_below = all(flags[:i + 1])
        print(f"   n={n:5d}: y* = {lo:.4f};  e^(2y*)/n^3 = {np.exp(2 * lo) / n ** 3:.4f};  e^(y*)/n^1.5 = {np.exp(lo) / n ** 1.5:.4f};"
              f"  a failing separation at y*: mD = {s_bad:.3g};  every coarse y2 below y* fails: {allfail_below}   [{time.time() - t0:.0f}s]")


def rel_second_diffs(n, L, mD):
    """(e_{j-1} - 2 e_j + e_{j+1}) / (e_{j-1} + 2 e_j + e_{j+1}), j = 1..m, with e_0 = 1,
    e_k = c_k (cosh L_k - 1)/(cosh mD - 1) (1 <= k <= m), e_{m+1} = 0.  Its sign is the sign of D_j.
    Computed from log e_k with a common shift for each j, so that nothing underflows for large separations."""
    m = n - 1
    k = np.arange(m + 1); c = 1 - k / n
    with np.errstate(divide='ignore'):
        g = np.where(L > 0, np.log(c) + 2 * (logsinh_half(np.maximum(L, 1e-300)) - logsinh_half(mD)), -np.inf)
    g[0] = 0.0
    g = np.r_[g, -np.inf]
    gmax = np.maximum(np.maximum(g[:-2], g[1:-1]), g[2:])
    E0, E1, E2 = np.exp(g[:-2] - gmax), np.exp(g[1:-1] - gmax), np.exp(g[2:] - gmax)
    return (E0 - 2 * E1 + E2) / (E0 + 2 * E1 + E2)


def part4():
    print("Part 4 (float): separations D = y1 - y2 at which (d_k) is NOT convex, for y2 below the threshold")
    print("        D in 181-pt geometric grid in [1e-3, 30];  'non-convex' := min_j relative second difference < -1e-6")
    for n in (7, 8, 19, 100, 607):
        m = n - 1
        Ds = np.geomspace(1e-3, 30.0, 181)
        ytop = 0.5 * np.log(2.0 * n ** 3)
        for y2 in np.r_[0.0, 0.25, 1.0, ytop * np.array([0.25, 0.4, 0.55, 0.7, 0.85, 1.0])]:
            logh, _ = tables(n, np.r_[y2, y2 + Ds])
            rel = np.array([rel_second_diffs(n, logh[i + 1] - logh[0], m * Ds[i]).min() for i in range(len(Ds))])
            bad = np.where(rel < -1e-6)[0]
            head = f"   n={n:4d}, y2={y2:6.3f} (e^(2y2)/n^3 = {np.exp(2 * y2) / n ** 3:9.3e}): "
            if len(bad) == 0:
                print(head + f"convex for all 181 separations (min rel. second difference {rel.min():+.2e})")
            else:
                initial = bool(np.array_equal(bad, np.arange(len(bad))))
                print(head + f"non-convex for {len(bad)}/181 separations, D from {Ds[bad.min()]:.3g} to {Ds[bad.max()]:.3g}"
                      f" (r/s up to {np.exp(Ds[bad.max()]):.3g});  failing set is an initial interval of the grid: {initial};"
                      f"  most negative rel. second difference {rel.min():.2e}")
    print("   mpmath (30 digits) spot checks of the sign of min_j D_j:")
    mp.mp.dps = 30
    for (n, y2, D) in ((19, 0, 1.0), (19, 0, 1.8), (19, 0, 2.2), (19, 2.0, 0.3), (19, 2.0, 0.5), (100, 0, 3.0), (100, 0, 4.2),
                       (100, 3.0, 0.9), (100, 3.0, 1.2), (8, 0, 0.7), (8, 0, 1.0), (7, 0, 0.5), (7, 0.25, 0.01)):
        m = n - 1
        l1 = logh_mp(n, mp.mpf(y2) + mp.mpf(D)); l2 = logh_mp(n, mp.mpf(y2))
        d = [mp.cosh(m * mp.mpf(D))] + [(1 - mp.mpf(k) / n) * mp.cosh(l1[k] - l2[k]) for k in range(1, m + 1)] + [mp.mpf(0)]
        Dj = [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, m + 1)]
        mn = min(Dj)
        lf, _ = tables(n, np.r_[float(y2), float(y2) + float(D)])
        relf = rel_second_diffs(n, lf[1] - lf[0], m * float(D)).min()
        print(f"      n={n}, y2={y2}, D={D}: min_j D_j = {mp.nstr(mn, 4)} at j={Dj.index(mn) + 1} -> {'NOT convex' if mn < 0 else 'convex'};"
              f"  float rel. second difference {relf:+.3e}")


def part5():
    print("Part 5: unit circle, y2 = 0, y1 = D -> 0:  D_2 * 8 n (2m-1)^2 / D^4  ->  P(m) = -4m^3 + 20m^2 + 50m - 130")
    P = lambda m: -4 * m ** 3 + 20 * m ** 2 + 50 * m - 130
    # exact: P(m) equals m (m^2-1)^2 - 2 (m-1) (m^2-4)^2 + (m-2) (m^2-9)^2  (= n * second difference of c_k (m^2-k^2)^2 at k = 2)
    ok = all(P(m) == m * (m * m - 1) ** 2 - 2 * (m - 1) * (m * m - 4) ** 2 + (m - 2) * (m * m - 9) ** 2 for m in range(2, 5001))
    signs = [m for m in range(2, 5001) if P(m) > 0]
    print(f"   exact identity for 2 <= m <= 5000: {ok};  P(m) > 0 exactly for m in {signs}  (i.e. n = m+1 <= 7);  P(6) = {P(6)}, P(7) = {P(7)}")
    mp.mp.dps = 60
    for n in (3, 4, 7, 8, 12, 40):
        m = n - 1
        vals = []
        for D in (mp.mpf('1e-2'), mp.mpf('1e-3'), mp.mpf('1e-4')):
            l1 = logh_mp(n, D); l0 = logh_mp(n, mp.mpf(0))
            d = [mp.cosh(m * D)] + [(1 - mp.mpf(k) / n) * mp.cosh(l1[k] - l0[k]) for k in range(1, m + 1)] + [mp.mpf(0)]
            D2 = d[1] - 2 * d[2] + d[3]
            vals.append(mp.nstr(D2 * 8 * n * (2 * m - 1) ** 2 / D ** 4, 8))
        print(f"   n={n:3d}: D_2 * 8n(2m-1)^2/D^4 at D = 1e-2, 1e-3, 1e-4: {vals};  P(m) = {P(m)}")


if __name__ == '__main__':
    part1()
    part2()
    part3()
    part4()
    part5()
