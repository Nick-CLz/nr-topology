"""R6-intro-evidence: adversarial re-scan of the quantities of Section 10 ("Experiments") with an independent
implementation and finer grids.  FLOAT64 ONLY -- numerical evidence, no rigour.

Implementation (independent of code/nrcore.py and of the scout_*.py scripts): backward recurrences
    rho_k = h_{k-1}/h_k = [(m+k+1)/rho_{k+1} + 2k cosh y]/(m-k+1),   b_{k-1} = [b_{k+1}/rho_{k+1} + 2k sinh y]/rho_k,
L_k(y1,y2) = sum_{i>k} log(rho_i(y1)/rho_i(y2))  (differences accumulated, so small separations are accurate).
Verified against the defining sums in R6-intro-evidence_mp_checks.py (mpmath) and below against nrcore.log_h.

Scan A: W(y,theta) = m^2 + 2 sum c_k b_k(y)^2 cos(k theta) on 16n angles (not only at the Fejer zeros) and many radii:
        positivity (needed by Conjecture 10.1 at ALL angles, by PC(n) at the Fejer zeros) and location of the minimum.
Scan B: V_0 and Omega = V_0 - F_n on 201 x (about 50) pairs (y2, mD), separations up to D = 1.2, and 16n angles: sign, minimum of the ratios to
        cosh(mD) - 1, location; compared with the limit values at infinity.  The minima are also reported
        separately for the range e^(2 y2) < 2 n^3 that Theorem 8.2 leaves open, with the profile in y2.
Usage: python3 R6-intro-evidence_fine_scan.py            (default n list)
       python3 R6-intro-evidence_fine_scan.py A 32769    (scan A only for the given n)
       python3 R6-intro-evidence_fine_scan.py B 607
"""
import os, sys, time
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))


def tables(n, ys, want_rho=True):
    m = n - 1
    ys = np.atleast_1d(np.asarray(ys, float))
    ch, sh = np.cosh(ys), np.sinh(ys)
    rho = np.ones((len(ys), m + 1)) if want_rho else None      # rho[:, k], k = 1..m  (rho[:, 0] unused)
    b = np.zeros((len(ys), m + 2))
    inv_next = np.zeros(len(ys))
    for k in range(m, 0, -1):
        r = ((m + k + 1) * inv_next + 2 * k * ch) / (m - k + 1)
        if want_rho: rho[:, k] = r
        b[:, k - 1] = (b[:, k + 1] * inv_next + 2 * k * sh) / r
        inv_next = 1 / r
    return rho, b[:, :m + 1]


def L_from_rho(rho1, rho2):
    """L_k = log h_k(y1) - log h_k(y2), k = 0..m."""
    d = np.log(rho1[1:] / rho2[1:])                # terms i = 1..m
    out = np.zeros(len(rho1))
    out[:-1] = np.cumsum(d[::-1])[::-1]            # L_k = sum_{i>k} d_i
    return out


def limit_at_infinity(n):
    """inf over theta of W_inf/m^2 at theta = pi (T_n/m^2) and at the Fejer zero next to pi."""
    m = n - 1
    T = (3 * n - 4) / 2 + (1 / (2 * n) if n % 2 else 0.0)
    l = n // 2
    return T / m**2, (2 * m - n / 2) / (m**2 * np.sin(np.pi * l / n) ** 2)


def selftest():
    import nrcore as nc
    worst = 0.0
    for n in (5, 19, 100):
        ys = np.array([0.0, 0.01, 0.5, 2.0, 7.0])
        rho, b = tables(n, ys)
        psi, bk = nc.log_h(n, ys, want_b=True)
        for i in range(1, len(ys)):
            L = L_from_rho(rho[i], rho[0])
            worst = max(worst, np.abs(L - (psi[i] - psi[0])).max() / (1 + np.abs(psi[i] - psi[0]).max()))
            worst = max(worst, np.abs(b[i] - bk[i]).max() / (1 + np.abs(bk[i]).max()))
    print(f"self-test against nrcore.log_h (float): max relative discrepancy {worst:.2e}")


def scanA(n, ny=400, over=16):
    t0 = time.time()
    m = n - 1
    ytop = 1.6 * np.log(n) + 4.0
    ys = np.unique(np.r_[np.geomspace(1e-3, 0.3, 40), np.linspace(0.3, ytop, ny)])
    _, b = tables(n, ys, want_rho=False)
    k = np.arange(m + 1); c = 1 - k / n
    N = over * n
    best = (np.inf, None); bestF = (np.inf, None); nneg = 0
    prof = []
    for i, y in enumerate(ys):
        a = np.zeros(N); a[:m + 1] = c * (b[i] / m) ** 2; a[0] = 1.0
        W = 2 * np.fft.rfft(a).real - 1.0          # W/m^2 at theta = 2 pi p/N, p = 0..N/2
        p = int(np.argmin(W))
        if W[p] < 0: nneg += 1
        if W[p] < best[0]: best = (W[p], (float(y), p * n / N))
        WF = W[over::over]                          # Fejer zeros l = 1..n/2
        l = 1 + int(np.argmin(WF))
        if WF[l - 1] < bestF[0]: bestF = (WF[l - 1], (float(y), l))
        prof.append((y, W[p] * n, p * n / N))
    Tlim, Flim = limit_at_infinity(n)
    print(f"A n={n}: {len(ys)} radii y in [1e-3, {ytop:.2f}], {N} angles;  radii with min_theta W < 0: {nneg}")
    print(f"     min W/m^2 over all angles = {best[0]:.6e} at (y, l=theta n/2pi) = {best[1]};  limit at infinity T_n/m^2 = {Tlim:.6e};  ratio {best[0] / Tlim:.6f}")
    print(f"     min W/m^2 over Fejer zeros = {bestF[0]:.6e} at (y, l) = {bestF[1]};  limit at infinity = {Flim:.6e};  ratio {bestF[0] / Flim:.6f}")
    sel = [prof[j] for j in np.linspace(0, len(prof) - 1, 9).astype(int)]
    print("     profile  y: n*min_theta W/m^2 [l]  ->  " + ";  ".join(f"{y:.2f}: {v:.4f} [{l:.1f}]" for (y, v, l) in sel) + f"   [{time.time() - t0:.0f}s]")


def scanB(n, over=16):
    t0 = time.time()
    m = n - 1
    ytop = max(12.0, 0.5 * np.log(2.0 * n**3) + 2.0)
    base = np.r_[0.0, np.geomspace(1e-3, ytop, 200)]
    # separations mD: 41-pt geometric grid in [1e-3, 100], then 200, 400, 700, and D = 0.3, 0.5, 0.8, 1.0, 1.1, 1.2
    # (for D >= log 3 = 1.0986 positivity is elementary, see R6-intro-evidence_mechanisms.py (b'))
    offs = np.unique(np.r_[np.geomspace(1e-3, 100.0, 41), 200.0, 400.0, 700.0, m * np.array([0.3, 0.5, 0.8, 1.0, 1.1, 1.2])]) / m
    k = np.arange(m + 1); c = 1 - k / n
    N = over * n
    th = 2 * np.pi * np.arange(N // 2 + 1) / N
    with np.errstate(divide='ignore', invalid='ignore'):
        F = np.where(np.sin(th / 2) == 0, float(n), (np.sin(n * th / 2) / np.sin(th / 2)) ** 2 / n)
    rho0, _ = tables(n, base)
    bestV = (np.inf, None); bestO = (np.inf, None); negV = negO = 0; tot = 0
    ythr = 0.5 * np.log(2.0 * n**3)                 # Theorem 8.2 covers y2 >= ythr
    openV = (np.inf, None); openO = (np.inf, None); prof = {}
    for o in offs:
        rho1, _ = tables(n, base + o)
        mD = m * o
        den = 2 * np.sinh(mD / 2) ** 2 if mD < 600 else np.inf           # cosh(mD) - 1
        for i in range(len(base)):
            L = L_from_rho(rho1[i], rho0[i])
            a = np.zeros(N)
            if mD < 600:
                a[:m + 1] = c * (np.sinh(L / 2) / np.sinh(mD / 2)) ** 2
            else:
                a[:m + 1] = c * np.exp(L - mD)
            a[0] = 1.0
            Om = 2 * np.fft.rfft(a).real - 1.0                             # Omega/(cosh mD - 1)
            V = Om + (F / den if np.isfinite(den) else 0.0)                # V_0/(cosh mD - 1)
            tot += 1
            p = int(np.argmin(Om)); q = int(np.argmin(V))
            if Om[p] < 0: negO += 1
            if V[q] < 0: negV += 1
            if Om[p] < bestO[0]: bestO = (Om[p], (float(base[i]), float(mD), p * n / N))
            if V[q] < bestV[0]: bestV = (V[q], (float(base[i]), float(mD), q * n / N))
            if base[i] < ythr:
                if Om[p] < openO[0]: openO = (Om[p], (float(base[i]), float(mD), p * n / N))
                if V[q] < openV[0]: openV = (V[q], (float(base[i]), float(mD), q * n / N))
            prof[i] = min(prof.get(i, np.inf), V[q])
    Tlim, Flim = limit_at_infinity(n)
    print(f"B n={n}: {tot} pairs (y2 in {{0}} + 200-pt geometric grid in [1e-3, {ytop:.2f}], {len(offs)} separations, mD from 1e-3 to {m * offs.max():.0f}), {N} angles")
    print(f"     pairs with min Omega < 0: {negO};  pairs with min V_0 < 0: {negV}")
    print(f"     min Omega/(cosh mD - 1) = {bestO[0]:.6e} at (y2, mD, l) = {bestO[1]};  T_n/m^2 = {Tlim:.6e}  (ratio {bestO[0] / Tlim:.6f})")
    print(f"     min V_0/(cosh mD - 1)   = {bestV[0]:.6e} at (y2, mD, l) = {bestV[1]};  limit at Fejer zero next to pi = {Flim:.6e}  (ratio {bestV[0] / Flim:.6f})")
    print(f"     restricted to the OPEN range e^(2 y2) < 2 n^3 (y2 < {ythr:.3f}):  min Omega/(cosh mD - 1) = {openO[0]:.6e} at {openO[1]};"
          f"  min V_0/(cosh mD - 1) = {openV[0]:.6e} at {openV[1]}")
    idx = sorted(prof)
    vals = np.array([prof[i] for i in idx])
    mono = bool(np.all(np.diff(vals[1:]) <= 1e-9 * vals[1:-1]))
    sel = [idx[j] for j in np.linspace(1, len(idx) - 1, 8).astype(int)]
    print("     profile  y2: n * min_(D,theta) V_0/(cosh mD - 1)  ->  " + ";  ".join(f"{base[i]:.3g}: {n * prof[i]:.4f}" for i in sel)
          + f";  non-increasing in y2 on the grid (y2 > 0): {mono}   [{time.time() - t0:.0f}s]")


if __name__ == '__main__':
    args = sys.argv[1:]
    selftest()
    if not args:
        for n in (3, 4, 5, 8, 19, 100, 607, 2000):
            scanA(n)
        for n in (3, 4, 8, 19, 100, 607, 608):
            scanB(n)
    else:
        which = args[0]
        for a in args[1:]:
            (scanA if which == 'A' else scanB)(int(a))
