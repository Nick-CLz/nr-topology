#!/usr/bin/env python3
"""A6-falsify, item (4): control experiments.  Every control is a statement that OUGHT to fail; the same code that finds no
violation of the theorem must detect the failure.

A  directed (unpaired) kernel K(r,R,theta) = 1 + 2 sum c_k f_k(r)/f_k(R) cos k theta, r < R, H = 0: reported in the literature to be
   nonnegative for n <= 18 and to fail for n >= 19.
B  statement (1) outside its domain: X_2 = 2 cosh y_2 < 2 (y_2 imaginary).
C  statement (1) with h_k replaced by h_k * (cosh y)^{eps (-1)^k}: critical |eps|.
D  statement (3) for lambda = 1 - delta: exact negative values of T_N and negative kappa_i.
E  statement (2) with the b = 1 coefficient of u multiplied by 1+eps, and with d/dkappa instead of d/d(kappa^2).
usage: python3 A6-falsify_controls.py [A|B|C|D|E|all]
"""
import sys, os, math, importlib.util
from fractions import Fraction as Fr
import numpy as np
from mpmath import mp, mpf, cosh, log, exp

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name):
    spec = importlib.util.spec_from_file_location(name.replace('-', '_'), os.path.join(HERE, name + '.py'))
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod); return mod


# ----------------------------------------------------------------------------- A
def control_A():
    def loghk(m, y):
        X = 2 * np.cosh(y); L = np.zeros((m + 1,) + y.shape); inv = np.zeros_like(y)
        for k in range(m, 0, -1):
            rk = ((m + k + 1) * inv + k * X) / (m - k + 1); inv = 1 / rk; L[k - 1] = L[k] + np.log(rk)
        return L
    Rs = np.exp(np.linspace(-3, 6, 181)); rat = np.concatenate([np.linspace(0.02, 0.98, 97), 1 - np.geomspace(1e-4, 1e-2, 15)])
    for n in (5, 10, 15, 17, 18, 19, 20, 25, 40):
        m = n - 1; best = (9.0,)
        for R in Rs:
            d = np.exp(loghk(m, np.abs(np.log(R * rat))) - loghk(m, np.array([abs(math.log(R))])) + m * np.log(rat)) * (1 - np.arange(n) / n)[:, None]
            N = 32 * n; arr = np.zeros((N, len(rat))); arr[0] = 1.0; arr[1:n] = d[1:]; arr[N - m:] = d[m:0:-1]
            K = np.fft.rfft(arr, axis=0).real
            i = np.unravel_index(np.argmin(K), K.shape)
            if K[i] < best[0]: best = (K[i], R, rat[i[1]], 2 * i[0] / N)
        print('A  n=%2d  min directed kernel = %+.3e  (R=%.3g, r/R=%.4g, theta/pi=%.3f)  -> %s' % ((n,) + best + ('FAILS' if best[0] < -1e-9 else 'no failure',)))


# ----------------------------------------------------------------------------- B, C
def hX(m, X):
    h = [mpf(0)] * (m + 2); h[m] = mpf(1)
    for k in range(m, 0, -1): h[k - 1] = ((m + k + 1) * h[k + 1] + k * X * h[k]) / (m - k + 1)
    return h[:m + 1]


def minR(n, X1, X2, pert=None):
    m = n - 1; q = [a / b for a, b in zip(hX(m, mpf(X1)), hX(m, mpf(X2)))]
    if pert: q = [x * mp.e ** pert(k) for k, x in enumerate(q)]
    w = [(x - 1) ** 2 / (2 * x) for x in q]
    d = np.array([float(v / w[0]) for v in w]) * (1 - np.arange(n) / n)
    N = 64 * n; arr = np.zeros(N); arr[:n] = d; arr[N - m:] = d[m:0:-1]
    R = np.fft.rfft(arr).real; i = int(np.argmin(R)); return R[i], 2 * i / N


def control_B():
    mp.dps = 80
    for n in (3, 4, 5, 6, 7, 8, 9, 10, 15, 20, 40):
        first = None
        for i in range(400):
            X2 = 2 - 0.005 * i
            if X2 <= 0: break
            r = minR(n, mpf(X2) + mpf(10) ** -20, X2)
            if r[0] < 0: first = (X2, r); break
        print('B  n=%2d  D->0: first failure when X_2 decreases from 2: %s' % (n, 'X_2 = %.3f (%.4f, theta/pi=%.3f), i.e. y_2 = %.3f i' %
              (first[0], first[1][0], first[1][1], math.acos(first[0] / 2)) if first else 'none found down to X_2 = 0.005'))


def control_C():
    mp.dps = 60
    for n in (5, 10, 20, 40, 100):
        y2s = [mpf('1e-3'), mpf('0.3'), mpf(1), mpf(math.log(n))]; Ds = [mpf('1e-6'), mpf('0.3'), mpf(1)]

        def worst(eps):
            return min(minR(n, 2 * cosh(y2 + D), 2 * cosh(y2),
                            pert=lambda k: 0 if k == n - 1 else eps * (-1) ** k * log(cosh(y2 + D) / cosh(y2)))[0] for y2 in y2s for D in Ds)
        lo, hi = 0.0, 1.0
        for _ in range(12):
            mid = (lo + hi) / 2
            if worst(-mid) < 0: hi = mid
            else: lo = mid
        print('C  n=%3d  h_k -> h_k (cosh y)^{-eps(-1)^k} breaks (1) for eps >= %.5f  (n*eps = %.3f)' % (n, hi, n * hi))


# ----------------------------------------------------------------------------- D
def control_D():
    S = load('A6-falsify_sos_exact')
    for N in (1, 2, 3, 5, 10, 20, 40):
        out = []
        for d in (Fr(1, 100), Fr(1, 10 ** 6), Fr(1, 10 ** 9)):
            lam = 1 - d; kap, _ = S.kappa_stated(lam, N, Fr(1)); neg = sum(1 for k in kap if k < 0); T0 = S.T_direct(lam, N, Fr(1), Fr(1)); best = None
            for l in range(1, (N + 1) // 2 + 1):
                x = Fr(math.cos(math.pi * l / (N + 1))).limit_denominator(10 ** 9); t = S.T_direct(lam, N, x, Fr(1)) / T0
                if best is None or t < best: best = t
            out.append('1-lambda=%.0e: %d negative kappa_i, min T_N/T_N(0) = %.2e' % (float(d), neg, float(best)))
        print('D  N=%2d  ' % N + ' | '.join(out))


# ----------------------------------------------------------------------------- E
def control_E():
    C = load('A6-falsify_cm')

    def table(F, m, k_series, ys, eps):
        s = k_series; A = [[F.ONE] + [0] * (F.J - 1)]
        for b in range(1, m + 1):
            fac = [(b - 1 - m) * v for v in s]; fac[0] += (b - 1 - m) * (b - 1 - m) * F.ONE
            den = [b * v for v in s]; den[0] += b * b * F.ONE
            A.append(F.div(F.mul(A[-1], fac), den))
        if eps: A[1] = [v + v * eps.numerator // eps.denominator for v in A[1]]
        T = []
        for y in ys:
            x = F.fx(exp(-2 * y)); p = F.ONE; U = [0] * F.J
            for b in range(m + 1):
                for j in range(F.J): U[j] += A[b][j] * p
                p = (p * x) >> F.B
            l = F.log([v >> F.B for v in U]); Y = F.fx(y)
            l = [li - ((si * Y) >> F.B) for li, si in zip(l, s)]; l[0] += m * Y; T.append(l)
        return T
    ys = [mpf(v) for v in ('0.05', '0.2', '0.5', '1', '2', '4')]
    for m in (5, 12, 39):
        F = C.FP(2500, 41)
        for eps in (Fr(0), Fr(1, 100), Fr(-1, 100), Fr(1, 10 ** 4), Fr(-1, 10 ** 4), Fr(1, 10 ** 8), Fr(-1, 10 ** 8)):
            viol = []
            for fr in ('0.05', '0.3', '0.7', '0.95'):
                T = table(F, m, F.kappa(mpf(fr) * m * m), ys, eps)
                for i in range(len(ys) - 1):
                    for j in range(F.J):
                        v = (-1) ** j * (T[i + 1][j] - T[i][j])
                        if v < -(F.ONE >> 2000): viol.append(j)
            print('E  m=%2d  b=1 coefficient times 1%+.0e: %4d wrong signs (of %d), first at order j=%s' % (m, float(eps), len(viol), 4 * 5 * F.J, min(viol) if viol else None))
        viol = []
        for fr in ('0.05', '0.3', '0.7', '0.95'):      # derivative with respect to kappa: kappa = k0 (1+tau)
            k0 = mpf(fr) ** 0.5 * m
            T = table(F, m, [F.fx(k0), F.fx(k0)] + [0] * (F.J - 2), ys, None)
            for i in range(len(ys) - 1):
                for j in range(F.J):
                    if (-1) ** j * (T[i + 1][j] - T[i][j]) < -(F.ONE >> 2000): viol.append(j)
        print('E  m=%2d  variable kappa instead of kappa^2: %d wrong signs, first at order j=%s' % (m, len(viol), min(viol) if viol else None))


if __name__ == '__main__':
    which = sys.argv[1] if len(sys.argv) > 1 else 'all'
    for c, f in (('A', control_A), ('B', control_B), ('C', control_C), ('D', control_D), ('E', control_E)):
        if which in (c, 'all'): f()
