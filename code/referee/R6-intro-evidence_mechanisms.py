"""R6-intro-evidence: tests of heuristic statements in Section 10.3 ("Why the intermediate range is different")
and Section 1.3 of paper/main.tex.   Part (b): FLOAT64 (recurrence implementation as in R6-intro-evidence_fine_scan.py);
part (b'): EXACT rational arithmetic; part (n=3): mpmath, 90 digits; part (d): mpmath, 40 digits.

(b) "trivially V_0 >= cosh(mD) - 2 sum_{k=1}^m c_k cosh L_k; this is positive when the separation is large compared
    with the radii."   We compute, for several y2, the threshold D_b(y2) := sup{ D > 0 : cosh(mD) <= 2 sum c_k cosh L_k }
    and print it together with (r-s)/s = e^{D_b} - 1 and with m D_b e^{-y2}/log n.
    At infinity (y2 -> oo) the condition is  1 > 2 sum_k c_k cosh((m-k)D)/cosh(mD), i.e. D > D_inf(n) ~ log 3.
(b') A precise sufficient condition that could replace the vague sentence: since 0 <= L_k <= (m-k) D,
        cosh(mD) - 2 sum c_k cosh L_k  >=  cosh(mD) - 2 sum_{k=1}^m c_k cosh((m-k) D)  =: G_n(D),
    and G_n(D) > 0 for all D >= log 3 and n >= 2 (i.e. V_0 > 0 whenever the mapped radii satisfy r >= 3 s).
    Proof sketch (referee): with q = e^{-D} <= 1/3,  2 sum c_k cosh((m-k)D) <= e^{mD} (q/(1-q) - q/n) + (9/4)/n
    <= e^{mD}/2 - (3^{m-1} - 9/4)/n < cosh(mD) for m >= 2.   Checked here EXACTLY for q in {1/3, 3/10, 1/4, 1/10}, 2 <= n <= 400.
(n=3) The sequence (d_k) for n = 3 is convex for ALL y1 > y2 >= 0 (elementary: h_1 = 4 cosh y, so L_1 = log(cosh y1 /
    cosh y2) < D and D_1 > (2/3)(3 cosh D + 1)(cosh D - 1) > 0, D_2 = (2/3)(cosh L_1 - 1) >= 0, D_3 = 1/3); checked here on a grid with mpmath (90 digits, because
    D - L_1 = log((1+e^{-2 y2})/(1+e^{-2 y2-2D})) is as small as 1e-31 on the grid).
(d) Section 10.3: "... k -> L_k is concave and flat near k = 0, whereas convexity of (d_k) needs L_k to decrease at least
    linearly from k = 0."   Test (mpmath, 40 digits): for n^2 << e^{2 y2} < n^3/18 the slopes (L_{k-1} - L_k)/D all lie in
    [0.95, 1] (L_k decreases linearly from k = 0, it is NOT flat; this also follows rigorously from (eq:deltabounds):
    L_{k-1} - L_k >= D (1 - 2 m^2/X)), and nevertheless D_2 < 0 for small separations.  So flatness of L_k near k = 0
    is not what destroys convexity in that zone.
Run: python3 R6-intro-evidence_mechanisms.py
"""
import numpy as np


def rho_table(n, ys):
    m = n - 1
    ys = np.atleast_1d(np.asarray(ys, float))
    ch = np.cosh(ys)
    rho = np.ones((len(ys), m + 1))
    inv_next = np.zeros(len(ys))
    for k in range(m, 0, -1):
        r = ((m + k + 1) * inv_next + 2 * k * ch) / (m - k + 1)
        rho[:, k] = r
        inv_next = 1 / r
    return rho


def L_from_rho(rho1, rho2):
    d = np.log(rho1[1:] / rho2[1:])
    out = np.zeros(len(rho1))
    out[:-1] = np.cumsum(d[::-1])[::-1]
    return out


def logcosh(x):
    x = np.abs(x)
    return x + np.log1p(np.exp(-2 * x)) - np.log(2.0)


def ratio_b(n, y2, Ds):
    """R(D) = 2 sum_{k>=1} c_k cosh(L_k)/cosh(mD) for each D in Ds  (mechanism (b) works iff R < 1)."""
    m = n - 1
    k = np.arange(m + 1); c = 1 - k / n
    rho = rho_table(n, np.r_[y2, y2 + Ds])
    out = []
    for i, D in enumerate(Ds):
        L = L_from_rho(rho[i + 1], rho[0])
        out.append(2 * (c[1:] * np.exp(logcosh(L[1:]) - logcosh(m * D))).sum())
    return np.array(out)


if __name__ == '__main__':
    print("(b) threshold separation D_b(y2) beyond which cosh(mD) > 2 sum c_k cosh L_k")
    for n in (19, 100, 607):
        m = n - 1
        # limit at infinity
        Ds = np.geomspace(1e-4, 12.0, 4000)
        k = np.arange(1, m + 1)
        Rinf = np.array([2 * ((1 - k / n) * np.exp(logcosh((m - k) * D) - logcosh(m * D))).sum() for D in Ds])
        Dinf = Ds[np.where(Rinf >= 1)[0].max()]
        print(f"   n={n}: at infinity D_inf = {Dinf:.4f}  (log 3 = {np.log(3):.4f}), i.e. r/s > {np.exp(Dinf):.3f}")
        for y2 in (0.0, 0.25, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 9.0, 14.0):
            R = ratio_b(n, y2, Ds)
            bad = np.where(R >= 1)[0]
            if len(bad) == 0:
                print(f"      y2={y2:5.2f}: R(D) < 1 on the whole D grid"); continue
            Db = Ds[bad.max()]
            interval = (bad.max() - bad.min() + 1 == len(bad)) and bad.min() == 0
            print(f"      y2={y2:5.2f} (s={np.exp(y2):9.3g}): D_b = {Db:.5f}, m*D_b = {m * Db:8.3f}, (r-s)/s = {np.expm1(Db):.4g},"
                  f"  m D_b e^(-y2)/log n = {m * Db * np.exp(-y2) / np.log(n):.3f};  failure set is an interval (0, D_b]: {interval}")

    print("(b') exact check of G_n(D) = cosh(mD) - 2 sum_{k=1}^m c_k cosh((m-k)D) > 0 for e^{-D} = q <= 1/3")
    from fractions import Fraction as Fr
    bad = []; mins = {}
    for q in (Fr(1, 3), Fr(3, 10), Fr(1, 4), Fr(1, 10)):
        mn = None
        for n in range(2, 401):
            m = n - 1
            # multiply by 2 q^m:  2 q^m cosh(jD) = q^(m-j) + q^(m+j)
            G = (1 + q ** (2 * m)) - 2 * sum((1 - Fr(k, n)) * (q ** k + q ** (2 * m - k)) for k in range(1, m + 1))
            if G <= 0: bad.append((q, n))
            mn = G if mn is None or G < mn else mn
        mins[str(q)] = float(mn)
    print(f"   n = 2..400: non-positive cases: {bad};  min over n of 2 q^m G_n for each q: {mins}")
    for q in (Fr(34, 100), Fr(35, 100), Fr(2, 5)):
        fail = [n for n in range(2, 401) if (1 + q ** (2 * (n - 1))) - 2 * sum((1 - Fr(k, n)) * (q ** k + q ** (2 * (n - 1) - k)) for k in range(1, n)) <= 0]
        print(f"   for comparison q = {q} (r/s = {float(1 / q):.3f}): G_n <= 0 for {len(fail)} values of n in 2..400" + (f", first n = {fail[0]}" if fail else ""))
    print("(n=3) convexity of (d_k) for all y1 > y2 >= 0   (mpmath, 90 digits)")
    import mpmath as mp
    mp.mp.dps = 90
    worst = mp.inf; worst2 = mp.inf; cnt = 0
    ygrid = [mp.mpf(0)] + [mp.mpf(10) ** (-4 + (mp.log10(30) + 4) * i / 119) for i in range(120)]
    Dgrid = [mp.mpf(10) ** (-5 + (mp.log10(40) + 5) * i / 119) for i in range(120)]
    for y2 in ygrid:
        for D in Dgrid:
            L1 = mp.log(mp.cosh(y2 + D) / mp.cosh(y2))          # h_1 = 4 cosh y for n = 3
            c = mp.cosh(D)
            D1 = mp.cosh(2 * D) - mp.mpf(4) / 3 * mp.cosh(L1) + mp.mpf(1) / 3
            D2 = mp.mpf(2) / 3 * (mp.cosh(L1) - 1)
            lower = mp.mpf(2) / 3 * (3 * c + 1) * (c - 1)
            worst = min(worst, (D1 - lower) / lower)
            worst2 = min(worst2, D2, D - L1)
            cnt += 1
    print(f"   {cnt} pairs: min of (D_1 - lower)/lower with lower = (2/3)(3 cosh D + 1)(cosh D - 1) > 0: {mp.nstr(worst, 5)}  (>= 0 expected);"
          f"  min of D_2 and of D - L_1: {mp.nstr(worst2, 5)} (>= 0 expected)")

    print("(d) slopes of k -> L_k versus convexity of (d_k), zone n^2 << e^(2 y2) < n^3/18   (mpmath, 40 digits)")
    mp.mp.dps = 40

    def logh_mp(n, y):
        m = n - 1
        ch = mp.cosh(y); inv_next = mp.mpf(0); lh = [mp.mpf(0)] * (m + 1)
        for k in range(m, 0, -1):
            rho = ((m + k + 1) * inv_next + 2 * k * ch) / (m - k + 1)
            lh[k - 1] = lh[k] + mp.log(rho); inv_next = 1 / rho
        return lh

    for n, X in ((607, mp.mpf(9) * 10 ** 6), (2000, mp.mpf(8) * 10 ** 7), (2000, mp.mpf(2) * 10 ** 8)):
        m = n - 1
        y2 = mp.log(X) / 2
        for D in (mp.mpf('0.001'), mp.mpf('0.05')):
            l1 = logh_mp(n, y2 + D); l2 = logh_mp(n, y2)
            L = [l1[k] - l2[k] for k in range(m + 1)]
            slopes = [(L[k - 1] - L[k]) / D for k in range(1, m + 1)]
            d = [mp.cosh(m * D)] + [(1 - mp.mpf(k) / n) * mp.cosh(L[k]) for k in range(1, m + 1)] + [mp.mpf(0)]
            Dj = [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, m + 1)]
            mn = min(Dj); j = Dj.index(mn) + 1
            print(f"   n={n}, e^(2y2)={mp.nstr(X, 3)} (= {mp.nstr(X / n ** 2, 3)} n^2 = {mp.nstr(X / n ** 3, 3)} n^3), D={mp.nstr(D, 3)}:"
                  f"  (L_(k-1)-L_k)/D in [{mp.nstr(min(slopes), 5)}, {mp.nstr(max(slopes), 5)}], rigorous lower bound 1-2m^2/X = {mp.nstr(1 - 2 * mp.mpf(m) ** 2 / X, 4)};"
                  f"  min_j D_j = {mp.nstr(mn, 4)} at j={j} -> {'NOT convex' if mn < 0 else 'convex'}")
