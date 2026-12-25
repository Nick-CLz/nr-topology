"""R6-intro-evidence: sweep over ALL n in a range (the paper tests only n in {4,19,100,607} for Omega and
{19,100,606,607,608} for V_0 and W).  FLOAT64, numerical evidence only.

For every n in 3..NMAX_W:   min over y (240 radii in [1e-3, 1.6 log n + 4]) and over 16n angles of W(y,theta)/m^2,
    compared with the limit at infinity T_n/m^2 (theta = pi), T_n = (3n-4)/2 + [n odd]/(2n).
For every n in 3..NMAX_B:   min over 81 x 30 pairs (y2, mD) and 16n angles of Omega/(cosh mD - 1) and V_0/(cosh mD - 1).
Only anomalies are printed in full: a negative value, or a minimum that is smaller than the limit at infinity
(by more than 1e-7 relative), which would contradict "the infimum is attained at infinity".
Run: python3 R6-intro-evidence_sweep_all_n.py
"""
import importlib.util, os, sys, time
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r6scan", os.path.join(here, "R6-intro-evidence_fine_scan.py"))
fs = importlib.util.module_from_spec(spec)
sys.path.insert(0, os.path.join(here, '..'))
spec.loader.exec_module(fs)

NMAX_W, NMAX_B = 400, 80


def sweepW():
    t0 = time.time()
    anomalies = []; worst_ratio = (np.inf, None); nneg = 0
    for n in range(3, NMAX_W + 1):
        m = n - 1
        ytop = 1.6 * np.log(n) + 4.0
        ys = np.unique(np.r_[np.geomspace(1e-3, 0.3, 40), np.linspace(0.3, ytop, 200)])
        _, b = fs.tables(n, ys, want_rho=False)
        k = np.arange(m + 1); c = 1 - k / n; N = 16 * n
        a = np.zeros((len(ys), N)); a[:, :m + 1] = c[None, :] * (b / m) ** 2; a[:, 0] = 1.0
        W = 2 * np.fft.rfft(a, axis=1).real - 1.0
        mn = W.min(axis=1)
        Tlim, _ = fs.limit_at_infinity(n)
        if (mn < 0).any():
            nneg += 1; anomalies.append((n, 'NEGATIVE W', float(mn.min())))
        r = mn.min() / Tlim
        if r < worst_ratio[0]: worst_ratio = (r, n)
        if r < 1 - 1e-7:
            anomalies.append((n, 'min below limit at infinity', float(r), float(ys[int(np.argmin(mn))])))
        # monotone profile in y?
        if not np.all(np.diff(mn) <= 1e-9 * np.abs(mn[:-1])):
            anomalies.append((n, 'profile min_theta W(y) not non-increasing in y', float(ys[int(np.argmax(np.diff(mn)))])))
    print(f"W sweep, n = 3..{NMAX_W}: values of n with a negative W: {nneg};  smallest (min W/m^2)/(T_n/m^2) = {worst_ratio[0]:.9f} at n = {worst_ratio[1]};"
          f"  anomalies: {anomalies if anomalies else 'none'}   [{time.time() - t0:.0f}s]")


def sweepB():
    t0 = time.time()
    anomalies = []; worstO = (np.inf, None); worstV = (np.inf, None)
    for n in range(3, NMAX_B + 1):
        m = n - 1
        ytop = 0.5 * np.log(2.0 * n**3) + 3.0
        base = np.r_[0.0, np.geomspace(1e-3, ytop, 80)]
        offs = np.geomspace(1e-2, 300.0, 30) / m
        k = np.arange(m + 1); c = 1 - k / n; N = 16 * n
        th = 2 * np.pi * np.arange(N // 2 + 1) / N
        with np.errstate(divide='ignore', invalid='ignore'):
            F = np.where(np.sin(th / 2) == 0, float(n), (np.sin(n * th / 2) / np.sin(th / 2)) ** 2 / n)
        rho0, _ = fs.tables(n, base)
        Tlim, Flim = fs.limit_at_infinity(n)
        mO = mV = np.inf
        for o in offs:
            rho1, _ = fs.tables(n, base + o)
            mD = m * o
            for i in range(len(base)):
                L = fs.L_from_rho(rho1[i], rho0[i])
                a = np.zeros(N); a[:m + 1] = c * (np.sinh(L / 2) / np.sinh(mD / 2)) ** 2; a[0] = 1.0
                Om = 2 * np.fft.rfft(a).real - 1.0
                V = Om + F / (2 * np.sinh(mD / 2) ** 2)
                mO = min(mO, Om.min()); mV = min(mV, V.min())
        if mO < 0 or mV < 0: anomalies.append((n, 'NEGATIVE', mO, mV))
        if mO / Tlim < 1 - 1e-7: anomalies.append((n, 'Omega ratio below T_n/m^2', mO / Tlim))
        if mO / Tlim < worstO[0]: worstO = (mO / Tlim, n)
        if mV / Tlim < worstV[0]: worstV = (mV / Tlim, n)
    print(f"Omega/V_0 sweep, n = 3..{NMAX_B}: smallest [min Omega/(cosh mD-1)]/(T_n/m^2) = {worstO[0]:.9f} at n = {worstO[1]};"
          f"  smallest [min V_0/(cosh mD-1)]/(T_n/m^2) = {worstV[0]:.9f} at n = {worstV[1]};  anomalies: {anomalies if anomalies else 'none'}   [{time.time() - t0:.0f}s]")


if __name__ == '__main__':
    sweepW()
    sweepB()
