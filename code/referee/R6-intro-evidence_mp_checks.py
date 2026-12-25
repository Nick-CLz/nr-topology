"""R6-intro-evidence: high-precision (mpmath, 40 digits) checks for Section 10 of paper/main.tex.

Independent implementation of h_k: backward three-term recurrences (all terms positive, hence stable)
    rho_k := h_{k-1}/h_k = [ (m+k+1)/rho_{k+1} + 2k cosh y ] / (m-k+1),      1/rho_{m+1} := 0,
    b_{k-1} = [ b_{k+1}/rho_{k+1} + 2k sinh y ] / rho_k,   b_m = b_{m+1} = 0,   b_k := h_k'/h_k,
which follow from  (m+k+1) h_{k+1} + 2k cosh(y) h_k - (m-k+1) h_{k-1} = 0  and  h'_{k-1} - h'_{k+1} = 2k sinh(y) h_k.
(A) the recurrences, the ODE h'' - 2m coth(y) h' + (m^2-k^2) h = 0 and the Riccati equation are verified against
    the defining sums (eq:hk) for several n (the paper uses "the Riccati equation" in Section 10.3 without stating it).
(B) Omega/(cosh mD - 1) at the points where scout_regimes.py reports its minima (y2 = 10, mD = 0.01, theta = pi),
    compared with T_n/(n-1)^2:  the paper says the two "coincide to the displayed precision".
(C) the minima of V_0/(cosh mD - 1) reported by scout_global.py (y2 = 12, mD = 0.003, Fejer zero next to pi).
(D) the expansion V_0 = F_n + (D^2/2) W + O(D^3): remainder/D^3 for D -> 0, compared with (1/4) dW/dy.
(E) accuracy of the 'leading order' formula b_k ~ m coth y - sqrt(k^2 + m^2/sinh^2 y) quoted in Section 10.3.
(F) abstract / Theorem 6.1: "the shifted problem reduces exactly to the unshifted one at the level of the pair kernel":
    V_H(r,s,th) computed from the definition (eq:V) with the multinomial sums (eq:fk), against
    V_0(e^{Y_H(r)}, e^{Y_H(s)}, th) + [cosh(m log(r/s)) - cosh(m (Y_H(r) - Y_H(s)))], for random (n, H, r, s, th).
Everything here is mpmath with mp.dps = 40 (no float).   Run: python3 R6-intro-evidence_mp_checks.py
"""
import mpmath as mp

mp.mp.dps = 40


def h_direct(m, k, y):
    """h_k, h_k', h_k'' from the defining sum."""
    h = dh = ddh = mp.mpf(0)
    for b in range(0, m - k + 1):
        e = 2 * b + k - m
        t = mp.binomial(m, b) * mp.binomial(m, b + k) * mp.exp(e * y)
        h += t; dh += e * t; ddh += e * e * t
    return h, dh, ddh


def logh_and_b(n, y):
    """lists logh[k], b[k] (k = 0..m) by the backward recurrences."""
    m = n - 1
    y = mp.mpf(y)
    ch, sh = mp.cosh(y), mp.sinh(y)
    inv_rho_next = mp.mpf(0)          # 1/rho_{k+1}
    logh = [mp.mpf(0)] * (m + 1)
    b = [mp.mpf(0)] * (m + 2)
    for k in range(m, 0, -1):
        rho = ((m + k + 1) * inv_rho_next + 2 * k * ch) / (m - k + 1)
        logh[k - 1] = logh[k] + mp.log(rho)
        b[k - 1] = (b[k + 1] * inv_rho_next + 2 * k * sh) / rho
        inv_rho_next = 1 / rho
    return logh, b[:m + 1]


def fejer(n, th):
    s = mp.sin(th / 2)
    return mp.mpf(n) if abs(s) < mp.mpf(10) ** (-30) else (mp.sin(n * th / 2) / s) ** 2 / n


def V0(n, y1, y2, th, lh1=None, lh2=None):
    m = n - 1
    lh1 = lh1 or logh_and_b(n, y1)[0]
    lh2 = lh2 or logh_and_b(n, y2)[0]
    D = mp.mpf(y1) - mp.mpf(y2)
    return mp.cosh(m * D) + 2 * mp.fsum((1 - mp.mpf(k) / n) * mp.cosh(lh1[k] - lh2[k]) * mp.cos(k * th) for k in range(1, m + 1))


def Omega_ratio(n, y1, y2, th):
    """Omega/(cosh mD - 1) with Omega = (cosh mD - 1) + 2 sum_{k<m} c_k (cosh L_k - 1) cos k th."""
    m = n - 1
    lh1 = logh_and_b(n, y1)[0]; lh2 = logh_and_b(n, y2)[0]
    D = mp.mpf(y1) - mp.mpf(y2)
    den = mp.cosh(m * D) - 1
    num = den + 2 * mp.fsum((1 - mp.mpf(k) / n) * (mp.cosh(lh1[k] - lh2[k]) - 1) * mp.cos(k * th) for k in range(1, m))
    return num / den


if __name__ == '__main__':
    print("(A) recurrences / ODE / Riccati against the defining sums")
    w_rec = w_b = w_ode = w_ric = mp.mpf(0)
    for n in (2, 3, 4, 5, 9, 20, 41):
        m = n - 1
        for y in (mp.mpf('0.01'), mp.mpf('0.3'), mp.mpf(1), mp.mpf('2.5'), mp.mpf(6)):
            lh, b = logh_and_b(n, y)
            for k in range(0, m + 1):
                h, dh, ddh = h_direct(m, k, y)
                w_rec = max(w_rec, abs(lh[k] - mp.log(h)) / (1 + abs(mp.log(h))))
                w_b = max(w_b, abs(b[k] - dh / h) / (1 + abs(dh / h)))
                w_ode = max(w_ode, abs(ddh - 2 * m * mp.coth(y) * dh + (m * m - k * k) * h) / (abs(ddh) + h))
                bk = dh / h
                bprime = ddh / h - bk ** 2
                root = mp.sqrt(k * k + m * m / mp.sinh(y) ** 2)
                bm, bp = m * mp.coth(y) - root, m * mp.coth(y) + root
                w_ric = max(w_ric, abs(bprime - (bk - bm) * (bp - bk)) / (1 + abs(bprime)))
                assert bm - mp.mpf(10) ** (-30) <= bk <= m - k + mp.mpf(10) ** (-30), (n, k, y)
    print(f"   max rel err: log h_k (recurrence) {mp.nstr(w_rec, 3)};  b_k (recurrence) {mp.nstr(w_b, 3)};"
          f"  ODE residual {mp.nstr(w_ode, 3)};  Riccati residual {mp.nstr(w_ric, 3)};  b_- <= b_k <= m-k held everywhere")

    print("(B) Omega/(cosh mD - 1) at y2 = 10, mD = 0.01, theta = pi  versus  T_n/(n-1)^2")
    for n in (4, 19, 100, 607):
        m = n - 1
        T = mp.mpf(3 * n - 4) / 2 + (mp.mpf(1) / (2 * n) if n % 2 else 0)
        lim = T / m ** 2
        val = Omega_ratio(n, mp.mpf(10) + mp.mpf('0.01') / m, mp.mpf(10), mp.pi)
        val_far = Omega_ratio(n, mp.mpf(40) + mp.mpf('0.01') / m, mp.mpf(40), mp.pi)
        print(f"   n={n:4d}: grid minimum (y2=10) = {mp.nstr(val, 9)};  limit T_n/m^2 = {mp.nstr(lim, 9)};  rel. diff = {mp.nstr((val - lim) / lim, 3)};"
              f"  rounded to 3 s.f.: {mp.nstr(val, 3)} vs {mp.nstr(lim, 3)};  same point at y2=40: {mp.nstr(val_far, 9)}")

    print("(C) V_0/(cosh mD - 1) at y2 = 12, mD = 0.003, theta = 2 pi l/n (Fejer zero next to pi)")
    for n, l in ((19, 9), (100, 50), (606, 303), (607, 303), (608, 304)):
        m = n - 1
        D = mp.mpf('0.003') / m
        th = 2 * mp.pi * l / n
        v = V0(n, mp.mpf(12) + D, mp.mpf(12), th) / (mp.cosh(m * D) - 1)
        lim = (2 * m - mp.mpf(n) / 2) / (m ** 2 * mp.sin(mp.pi * l / n) ** 2)
        print(f"   n={n:4d}, l={l}: V_0/(cosh mD - 1) = {mp.nstr(v, 8)};  limit at infinity (2m - n/2)/(m^2 sin^2(pi l/n)) = {mp.nstr(lim, 8)}")

    print("(D) expansion V_0(e^(y+D), e^y, th) = F_n + (D^2/2) W + R,  R/D^3 -> (1/4) dW/dy ?")
    for n, y, th in ((7, mp.mpf('0.8'), mp.mpf('1.1')), (19, mp.mpf('1.5'), 2 * mp.pi * 4 / 19), (40, mp.mpf('0.3'), mp.mpf('2.9'))):
        m = n - 1
        lh0, b0 = logh_and_b(n, y)
        W = lambda yy: m * m + 2 * mp.fsum((1 - mp.mpf(k) / n) * logh_and_b(n, yy)[1][k] ** 2 * mp.cos(k * th) for k in range(1, m + 1))
        W0 = W(y)
        dW = mp.diff(W, y)
        out = []
        for D in (mp.mpf('1e-2'), mp.mpf('1e-3'), mp.mpf('1e-4')):
            R = V0(n, y + D, y, th, lh2=lh0) - fejer(n, th) - D ** 2 / 2 * W0
            out.append(mp.nstr(R / D ** 3, 8))
        print(f"   n={n}, y={mp.nstr(y, 3)}, theta={mp.nstr(th, 5)}: W = {mp.nstr(W0, 8)};  R/D^3 at D=1e-2,1e-3,1e-4: {out};  (1/4) dW/dy = {mp.nstr(dW / 4, 8)}")

    print("(E) 'leading order' formula of Section 10.3:  b_k  vs  b_- = m coth y - sqrt(k^2 + m^2/sinh^2 y)")
    for n in (100, 607):
        m = n - 1
        for ey in (mp.mpf(2), mp.mpf(n) ** mp.mpf('0.5'), mp.mpf(n), mp.mpf(n) ** mp.mpf('1.25'), mp.mpf(n) ** mp.mpf('1.5')):
            y = mp.log(ey)
            _, b = logh_and_b(n, y)
            row = []
            for k in (0, 1, 2, 5, m // 4, m // 2):
                bm = m * mp.coth(y) - mp.sqrt(k * k + m * m / mp.sinh(y) ** 2)
                beta, beta_approx = (m - k) - b[k], (m - k) - bm
                row.append(f"k={k}: {mp.nstr(beta_approx / beta, 4)}")
            print(f"   n={n}, e^y={mp.nstr(ey, 5)}: ratio (m-k-b_-)/(m-k-b_k):  " + ";  ".join(row))

    print("(F) transfer identity (eq:transfer) from the definitions, random samples")
    import random
    random.seed(12345)

    def f_direct(m, k, r, H):
        return mp.fsum(mp.factorial(m) / (mp.factorial(b) * mp.factorial(b + k) * mp.factorial(m - 2 * b - k))
                       * r ** (2 * b + k) * (H + 1 + r * r) ** (m - 2 * b - k) for b in range(0, (m - k) // 2 + 1))

    worst = mp.mpf(0); worst_red = mp.mpf(0); minbr = mp.inf
    for trial in range(300):
        n = random.choice([2, 3, 4, 5, 6, 9, 14])
        m = n - 1
        H = mp.mpf(random.choice([0, 0, 0.01, 0.5, 3, 40, 1000]))
        r = mp.e ** mp.mpf(random.uniform(-4, 4)); s_ = mp.e ** mp.mpf(random.uniform(-4, 4))
        if trial % 5 == 0: s_ = 1 / r if H == 0 else (H + 1) / r          # same mapped radius, different radii
        th = mp.mpf(random.uniform(0, 3.2))
        fr = [f_direct(m, k, r, H) for k in range(m + 1)]; fs_ = [f_direct(m, k, s_, H) for k in range(m + 1)]
        # definition (eq:K), (eq:V) with phi = f
        K = lambda a, bb: 1 + 2 * mp.fsum((1 - mp.mpf(k) / n) * a[k] / bb[k] * mp.cos(k * th) for k in range(1, m + 1))
        VH = (fs_[m] ** 2 * K(fr, fs_) + fr[m] ** 2 * K(fs_, fr)) / (2 * fr[m] * fs_[m])
        Yr = mp.acosh((H + 1 + r * r) / (2 * r)); Ys = mp.acosh((H + 1 + s_ * s_) / (2 * s_))
        lr, _ = logh_and_b(n, Yr); ls, _ = logh_and_b(n, Ys)
        worst_red = max(worst_red, max(abs(mp.log(fr[k]) - m * mp.log(r) - lr[k]) / (1 + abs(lr[k])) for k in range(m + 1)))
        V0m = mp.cosh(m * (Yr - Ys)) + 2 * mp.fsum((1 - mp.mpf(k) / n) * mp.cosh(lr[k] - ls[k]) * mp.cos(k * th) for k in range(1, m + 1))
        br = mp.cosh(m * mp.log(r / s_)) - mp.cosh(m * (Yr - Ys))
        worst = max(worst, abs(VH - V0m - br) / (1 + abs(VH)))
        minbr = min(minbr, br / mp.cosh(m * mp.log(r / s_)))
    print(f"   300 samples: max rel. error of f_k(r) = r^m h_k(Y_H(r)): {mp.nstr(worst_red, 3)};  of (eq:transfer): {mp.nstr(worst, 3)};"
          f"  min bracket/cosh(m log(r/s)) = {mp.nstr(minbr, 3)} (>= 0 expected, up to rounding)")
