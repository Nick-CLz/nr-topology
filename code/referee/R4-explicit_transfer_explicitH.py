"""R4-explicit: checks for Theorem thm:explicitH, Corollary cor:pairsfar and Corollary cor:annulus.

High precision (mpmath, 60 digits; NOT interval arithmetic, but every reported slack is many orders of
magnitude above the working precision).  V_H is evaluated DIRECTLY from the definitions (eq:fk), (eq:K), (eq:V):
    f_k(r)  = sum_b m!/(b!(b+k)!(m-2b-k)!) r^(2b+k) (H+1+r^2)^(m-2b-k)          (multinomial sum, no h_k)
    K(r,R,th) = 1 + 2 sum_k c_k f_k(r)/f_k(R) cos k th
    V_H(r,s,th) = [s^(2m) K(r,s,th) + r^(2m) K(s,r,th)] / (2 (rs)^m)
and compared with the right-hand side of (eq:transfer), which is built from h_k and Y_H.

 T1  f_k(r) = r^m h_k(Y_H(r))                                              (Lemma lem:reduction)
 T2  V_H(r,s,th) = V_0(e^Y(r), e^Y(s), th) + [cosh(m log r/s) - cosh(m (Y(r)-Y(s)))]      (eq:transfer)
 T3  bracket >= 0, and > 0 when H > 0, r != s;   |Y(r)-Y(s)| <= |log r/s|
 T4  cosh Y_H(r) >= sqrt(H+1),  e^{Y_H(r)} >= sqrt(H+1)+sqrt(H) >= 2 sqrt(H),  e^{2 Y_H(r)} >= 4H   (thm:explicitH)
     and the minimum of e^{2Y_H(r)} over r is (sqrt(H+1)+sqrt(H))^2, attained at r = sqrt(H+1)
 T5  for H >= n^3/2 (H = n^3/2 exactly and larger):  min over a theta grid of V_H(r,s,th) >= D_1 + bracket > 0,
     where D_1 is the first second difference of Theorem thm:convex at (y1,y2) = (max Y, min Y);
     pairs (r,s) include r near sqrt(H+1) (where Y_H is smallest), s = (H+1)/r (equal mapped radii, r != s),
     nearly equal radii, and very small / very large radii.
 T6  cor:pairsfar at H = 0: r, s on different sides of the unit circle, and s = 1/r.
 T7  cor:annulus, converse direction check of the bookkeeping: for H = 0 the condition e^{2 Y_0(r)} < 2n^3
     is exactly (2n^3)^(-1/2) < r < (2n^3)^(1/2).

Run:  python3 R4-explicit_transfer_explicitH.py
"""
import random
import sys
import time

import mpmath as mp

mp.mp.dps = 60


def f_direct(m, k, r, H):
    s = mp.mpf(0)
    A = H + 1 + r * r
    for b in range((m - k) // 2 + 1):
        s += mp.factorial(m) / (mp.factorial(b) * mp.factorial(b + k) * mp.factorial(m - 2 * b - k)) \
            * r ** (2 * b + k) * A ** (m - 2 * b - k)
    return s


def h(m, k, y):
    return mp.fsum(mp.binomial(m, b) * mp.binomial(m, b + k) * mp.exp((2 * b + k - m) * y) for b in range(m - k + 1))


def Ymap(H, r):
    return mp.acosh((H + 1 + r * r) / (2 * r))


def V_def(n, r, s, ths, H):
    m = n - 1
    fr = [f_direct(m, k, r, H) for k in range(m + 1)]
    fs = [f_direct(m, k, s, H) for k in range(m + 1)]
    out = []
    for th in ths:
        Krs = 1 + 2 * mp.fsum((1 - mp.mpf(k) / n) * fr[k] / fs[k] * mp.cos(k * th) for k in range(1, m + 1))
        Ksr = 1 + 2 * mp.fsum((1 - mp.mpf(k) / n) * fs[k] / fr[k] * mp.cos(k * th) for k in range(1, m + 1))
        out.append((s ** (2 * m) * Krs + r ** (2 * m) * Ksr) / (2 * (r * s) ** m))
    return out, fr, fs


def V0_and_D1(n, y1, y2, ths):
    """V_0(e^y1, e^y2, th) from h_k, and the second differences of (d_k) (y1, y2 >= 0 in any order)."""
    m = n - 1
    L = [mp.log(h(m, k, y1) / h(m, k, y2)) for k in range(m + 1)]
    d = [mp.cosh(m * (y1 - y2))] + [(1 - mp.mpf(k) / n) * mp.cosh(L[k]) for k in range(1, m + 1)] + [mp.mpf(0)] * 2
    Dj = [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, n + 1)]
    V = [d[0] + 2 * mp.fsum(d[k] * mp.cos(k * th) for k in range(1, m + 1)) for th in ths]
    return V, Dj


def theta_grid(n):
    ths = [2 * mp.pi * l / n for l in range(0, n)]                 # Fejer zeros (and 0)
    ths += [mp.pi * (2 * q + 1) / (4 * n) for q in range(0, 4 * n)]  # a generic grid
    return ths


if __name__ == '__main__':
    t0 = time.time()
    rng = random.Random(4)
    bad = 0
    worst = {'T1': mp.mpf(0), 'T2': mp.mpf(0)}
    minslack = {}
    cnt = 0
    for n in (3, 4, 5, 6, 8, 11, 16, 24):
        m = n - 1
        Hlist = [mp.mpf(n) ** 3 / 2, mp.mpf(n) ** 3 / 2 * mp.mpf('1.000001'), mp.mpf(n) ** 3, 5 * mp.mpf(n) ** 3,
                 mp.mpf(10) ** 6 * n ** 3]
        ths = theta_grid(n)
        for H in Hlist:
            rc = mp.sqrt(H + 1)
            # T4
            emin = (mp.sqrt(H + 1) + mp.sqrt(H)) ** 2
            for rr in [rc, rc * mp.mpf('0.999'), rc * mp.mpf('1.001'), rc / 7, rc * 7, mp.mpf('1e-6'), mp.mpf(1),
                       mp.mpf('1e9')]:
                Y = Ymap(H, rr)
                ok = (mp.cosh(Y) >= mp.sqrt(H + 1) * (1 - mp.mpf(10) ** -50)) and \
                     (mp.exp(2 * Y) >= emin * (1 - mp.mpf(10) ** -50)) and emin >= 4 * H and emin >= 2 * n ** 3
                if not ok:
                    bad += 1
                    print('  FAIL T4', n, H, rr)
            if abs(mp.exp(2 * Ymap(H, rc)) / emin - 1) > mp.mpf(10) ** -50:
                bad += 1
                print('  FAIL T4 (minimum not attained at sqrt(H+1))', n, H)
            pairs = []
            for _ in range(6):
                pairs.append((rc * mp.exp(rng.uniform(-3, 3)), rc * mp.exp(rng.uniform(-3, 3))))
            pairs += [(rc, rc * mp.mpf('1.0001')), (rc * mp.mpf('0.9999'), rc * mp.mpf('1.0001')),
                      (rc * 3, (H + 1) / (rc * 3)),            # equal mapped radii, r != s
                      (rc * mp.mpf('1.37'), rc * mp.mpf('1.37') * (1 + mp.mpf(10) ** -7)),
                      (mp.mpf('1e-4'), rc), (rc, mp.mpf('1e7') * rc), (mp.mpf('1e-3'), mp.mpf('2e-3')), (mp.mpf(1), rc)]
            for (r, s) in pairs:
                cnt += 1
                Vd, fr, fs = V_def(n, r, s, ths, H)
                Yr, Ys = Ymap(H, r), Ymap(H, s)
                # T1
                for k in range(m + 1):
                    e = abs(fr[k] / (r ** m * h(m, k, Yr)) - 1)
                    worst['T1'] = max(worst['T1'], e)
                V0, Dj = V0_and_D1(n, Yr, Ys, ths)
                br = mp.cosh(m * mp.log(r / s)) - mp.cosh(m * (Yr - Ys))
                # T2
                sc = mp.cosh(m * mp.log(r / s))
                e2 = max(abs(a - (b + br)) for a, b in zip(Vd, V0)) / sc
                worst['T2'] = max(worst['T2'], e2)
                # T3
                if not (br > 0 and abs(Yr - Ys) < abs(mp.log(r / s))):
                    bad += 1
                    print('  FAIL T3', n, H, r, s, br)
                # T5
                if abs(Yr - Ys) > mp.mpf(10) ** -45:
                    if not (min(Dj) >= 0 and Dj[0] > 0):
                        bad += 1
                        print('  FAIL T5 (second differences)', n, H, r, s)
                    lowb = Dj[0] + br
                else:
                    lowb = br           # V_0 = F_n >= 0
                vmin = min(Vd)
                if not (vmin > 0 and vmin >= lowb * (1 - mp.mpf(10) ** -30)):
                    bad += 1
                    print('  FAIL T5', n, H, r, s, vmin, lowb)
                key = n
                rel = vmin / sc
                if key not in minslack or rel < minslack[key][0]:
                    minslack[key] = (rel, float(H), float(r / rc), float(s / rc))
        print(f'  n={n:2d}: min over pairs/thetas of V_H/cosh(m log r/s) = {mp.nstr(minslack[n][0], 4)} '
              f'(H={minslack[n][1]:.4g}, r/sqrt(H+1)={minslack[n][2]:.4g}, s/sqrt(H+1)={minslack[n][3]:.4g})   '
              f'[{time.time() - t0:.0f} s]')
    print(f'T1 max rel. error f_k = r^m h_k(Y_H): {mp.nstr(worst["T1"], 3)};  T2 max rel. error in (eq:transfer): {mp.nstr(worst["T2"], 3)}'
          f'   ({cnt} pairs)')

    # T6: cor:pairsfar at H = 0
    for n in (3, 5, 9, 14):
        m = n - 1
        ths = theta_grid(n)
        R0 = mp.sqrt(2 * mp.mpf(n) ** 3)
        for (r, s) in [(R0, 1 / R0), (R0 * 2, 1 / R0), (R0, 1 / (3 * R0)), (R0, R0 * mp.mpf('1.01')),
                       (1 / R0, 1 / (R0 * mp.mpf('1.01'))), (R0 * 5, 1 / (R0 * 5)), (R0, R0 * (1 + mp.mpf(10) ** -9))]:
            Vd, fr, fs = V_def(n, r, s, ths, mp.mpf(0))
            if not min(Vd) > 0:
                bad += 1
                print('  FAIL T6', n, r, s, min(Vd))
            # the reduction step of the corollary
            a, b = abs(mp.log(r)), abs(mp.log(s))
            V0, Dj = V0_and_D1(n, a, b, ths)
            sc = mp.cosh(m * mp.log(r / s))
            diff = sc - mp.cosh(m * (a - b))
            e = max(abs(x - (y + diff)) for x, y in zip(Vd, V0)) / sc
            # diff is exactly 0 when r, s lie on the same side of the unit circle: allow rounding at 1e-45
            if not (diff >= -sc * mp.mpf(10) ** -45 and e < mp.mpf(10) ** -40):
                bad += 1
                print('  FAIL T6 reduction', n, r, s, e)
    print('T6 cor:pairsfar (H = 0, both sides of the unit circle, s = 1/r, near-equal radii): done')

    # T7
    for n in (3, 10, 40):
        R0 = mp.sqrt(2 * mp.mpf(n) ** 3)
        for r in [R0 * mp.mpf('0.999999'), R0, R0 * mp.mpf('1.000001'), 1 / R0 * mp.mpf('0.999999'), 1 / R0,
                  1 / R0 * mp.mpf('1.000001'), mp.mpf(1)]:
            inside = (1 / R0 < r < R0)
            cond = mp.exp(2 * abs(mp.log(r))) < 2 * mp.mpf(n) ** 3 * (1 - mp.mpf(10) ** -50) if r not in (R0, 1 / R0) else False
            if inside != cond:
                bad += 1
                print('  FAIL T7', n, r)
    print('T7 annulus bookkeeping: done')
    print(f'TOTAL failures = {bad}   (elapsed {time.time() - t0:.1f} s)')
    sys.exit(1 if bad else 0)
