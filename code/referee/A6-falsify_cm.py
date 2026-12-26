#!/usr/bin/env python3
"""A6-falsify, statement (2): (-1)^j d^j/dnu^j log( u(y_1; sqrt nu) / u(y_2; sqrt nu) ) >= 0 on (0, m^2], all j >= 0,
   u(y;kappa) = e^{(m-kappa) y} sum_{b=0}^m (-m)_b (kappa-m)_b / ((kappa+1)_b b!) e^{-2by}.

mode 'series':  nu = nu0 (1+tau); truncated power series in tau of ell(y;tau) = log u(y; sqrt nu), straight from the definition,
   in fixed point with `bits` fractional bits.  (2) holds for ALL pairs of the y-grid iff  (-1)^j [tau^j] ell(y;.) is
   non-decreasing along the y-grid; consecutive grid points are compared.  A difference smaller in modulus than
   10^20 * 2^-bits * (1+|size of the terms|) is called UNDECIDED (rounding noise) and the case is repeated with doubled precision
   (true values are O(y^{2j}) for small y, e.g. 1e-360 for y = 1e-9, j = 20, so 50 digits are useless here).
mode 'exact':   kappa0 and x_i = e^{-2 y_i} rational; the derivatives of log(P_{x1}/P_{x2}), P_x(kappa) = (kappa+1)_m * sum, are
   exact rationals, the remaining term -(y_1-y_2) sqrt(nu) enters with a rational lower bound of y_1 - y_2 (its contribution is
   >= 0 for j >= 1 and is bounded below).  A printed success is a rigorous sign for that sample.
mode 'high':    j up to 200 at nu0 = m^2 and nu0 = 0.5 m^2 (a complex singularity of L closer to nu0 than nu = 0 would force sign
   changes for large j).
usage: python3 A6-falsify_cm.py series m1,m2,... [J] [bits] | exact m_lo m_hi samples seed | high m1,m2,... [J]
"""
import sys, math, time, random
from fractions import Fraction as Fr
from operator import mul
from mpmath import mp, mpf, sqrt, exp, log


class FP:
    """truncated power series in fixed point"""

    def __init__(self, bits, J):
        self.B = bits; self.J = J; mp.prec = bits + 64; self.ONE = 1 << bits

    def fx(self, v):
        return int(mp.nint(mpf(v) * self.ONE))

    def fl(self, i):
        return mpf(i) / self.ONE

    def mul(self, a, b):
        J = self.J; rb = b[::-1]
        return [sum(map(mul, a[:j + 1], rb[J - 1 - j:])) >> self.B for j in range(J)]

    def div(self, p, q):
        J = self.J; out = []; rq = q[::-1]; q0 = q[0]
        for j in range(J):
            out.append(((p[j] << self.B) - sum(map(mul, out, rq[J - 1 - j:J - 1]))) // q0)
        return out

    def log(self, u):
        l = [self.fx(log(self.fl(u[0])))]; w = [0]; ru = u[::-1]; J = self.J; u0 = u[0]
        for j in range(1, J):
            s = (j * u[j] << self.B) - sum(map(mul, w, ru[J - 1 - j:J - 1]))       # w_i u_{j-i}, i = 0..j-1
            wj = s // u0; w.append(wj); l.append(wj // j)
        return l

    def kappa(self, nu0):
        k0 = sqrt(mpf(nu0)); c = mpf(1); out = []
        for j in range(self.J):
            out.append(self.fx(k0 * c)); c = c * (mpf(1) / 2 - j) / (j + 1)
        return out


def ell_table(F, m, nu0, ys):
    s = F.kappa(nu0); A = [[F.ONE] + [0] * (F.J - 1)]
    for b in range(1, m + 1):                       # A_b = A_{b-1} (b-1-m)(kappa-m+b-1)/((kappa+b) b)
        fac = [(b - 1 - m) * v for v in s]; fac[0] += (b - 1 - m) * (b - 1 - m) * F.ONE
        den = [b * v for v in s]; den[0] += b * b * F.ONE
        A.append(F.div(F.mul(A[-1], fac), den))
    T = []
    for y in ys:
        x = F.fx(exp(-2 * y)); p = F.ONE; U = [0] * F.J
        for b in range(m + 1):
            Ab = A[b]
            for j in range(F.J):
                U[j] += Ab[j] * p
            p = (p * x) >> F.B
        l = F.log([v >> F.B for v in U]); Y = F.fx(y)
        l = [li - ((si * Y) >> F.B) for li, si in zip(l, s)]; l[0] += m * Y
        T.append(l)
    size = max(max(abs(v) for v in a) for a in A)
    return T, max(1, size >> F.B)


def grid_y(m):
    n = m + 1; ln = math.log(n)
    ys = ['0', '1e-9', '1e-3', '0.01', '0.03', '0.1', '0.2', '0.3', '0.5', '0.7', '1', '1.3', '1.7', '2', '2.5', '3', '4', '5', '7', '10', '15']
    ys = [mpf(v) for v in ys] + [mpf(ln), mpf(ln) * mpf('0.99'), mpf(ln) * mpf('1.5'), mpf(ln) * mpf('1.501')]
    return sorted(ys)


def check_case(m, fr, J, bits, verbose=True):
    """returns (#decided >0, #violations, #undecided at the last precision, bits used, smallest decided ratio)"""
    while True:
        F = FP(bits, J); ys = grid_y(m); nu0 = mpf(fr) * m * m
        T, size = ell_table(F, m, nu0, ys)
        thr = 10 ** 20 * size
        good = bad = und = 0; viol = []
        for i in range(len(ys) - 1):
            for j in range(J):
                v = (T[i + 1][j] - T[i][j]) * (-1) ** j
                if fr == '1' and j == 0:
                    continue                          # L(m^2) = 0 exactly
                if abs(v) <= thr:
                    und += 1
                elif v > 0:
                    good += 1
                else:
                    bad += 1; viol.append((m, fr, j, mp.nstr(ys[i], 4), mp.nstr(ys[i + 1], 4), mp.nstr(F.fl(v), 5)))
        if und == 0 or bits >= 12000:
            return good, bad, und, bits, viol
        bits = int(bits * 1.8)


FRS = ['1e-10', '1e-4', '0.01', '0.05', '0.1', '0.2', '0.35', '0.5', '0.65', '0.8', '0.9', '0.97', '0.999', '1']


def mode_series(ms, J, bits):
    t0 = time.time(); tg = tb = tu = 0
    for m in ms:
        g = b = u = 0; mb = 0
        for fr in FRS:
            r = check_case(m, fr, J, bits); g += r[0]; b += r[1]; u += r[2]; mb = max(mb, r[3])
            for v in r[4][:5]:
                print('  VIOLATION', v)
        tg += g; tb += b; tu += u
        print('m=%3d  J=%d  nu0/m^2 in %d values, %d y-values: decided positive %d, violations %d, undecided %d (max bits %d)  %.1fs'
              % (m, J, len(FRS), len(grid_y(m)), g, b, u, mb, time.time() - t0), flush=True)
    print('TOTAL series: decided positive %d, violations %d, undecided %d, %.1fs' % (tg, tb, tu, time.time() - t0))


# ------------------------------------------------------------------------------------------------ exact mode
def poly_Px(m, x):
    """coefficients in kappa (ascending) of P_x(kappa) = sum_b (-m)_b/b! (kappa-m)_b (kappa+b+1)_{m-b} x^b"""
    def pmul(p, a):                                   # times (kappa + a)
        q = [Fr(0)] * (len(p) + 1)
        for i, v in enumerate(p):
            q[i] += a * v; q[i + 1] += v
        return q
    tot = [Fr(0)] * (m + 1); c = Fr(1); xb = Fr(1)
    for b in range(m + 1):
        p = [Fr(1)]
        for i in range(b):
            p = pmul(p, Fr(i - m))
        for i in range(b + 1, m + 1):
            p = pmul(p, Fr(i))
        for i, v in enumerate(p):
            tot[i] += c * xb * v
        c = c * (b - m) / (b + 1); xb *= x
    return tot


def taylor_shift(p, a, J):
    """series in s of p(a+s) up to s^(J-1)"""
    out = [Fr(0)]
    for v in reversed(p):                              # Horner with series
        new = [a * o for o in out] + [Fr(0)]
        for i, o in enumerate(out):
            new[i + 1] += o
        new[0] += v
        out = new[:J]
    return out + [Fr(0)] * (J - len(out))


def series_log_noconst(u):
    J = len(u); w = [Fr(0)]; l = [Fr(0)]
    for j in range(1, J):
        s = j * u[j] - sum((w[i] * u[j - i] for i in range(1, j)), Fr(0))
        w.append(s / u[0]); l.append(w[j] / j)
    return l


def compose(l, s):
    """l(s(tau)) with s(0) = 0, both truncated"""
    J = len(l); res = [Fr(0)] * J
    for v in reversed(l):
        new = [Fr(0)] * J
        for i, a in enumerate(res):
            if a:
                for k in range(1, J - i):
                    new[i + k] += a * s[k]
        new[0] += v
        res = new
    return res


def mode_exact(mlo, mhi, samples, seed):
    rng = random.Random(seed); t0 = time.time(); ok = bad = 0; done = 0
    # exact cross-check of u against h_k at integers: P_x(k)/(k+1)_m * e^{(m-k)y} = h_k / binom(m,k)
    for m in (2, 5):
        for x in (Fr(1, 3), Fr(1)):
            for k in range(m + 1):
                P = sum(c * Fr(k) ** i for i, c in enumerate(poly_Px(m, x)))
                for i in range(1, m + 1):
                    P /= (k + i)
                hk = sum(math.comb(m, b) * math.comb(m, b + k) * x ** (m - k - b) for b in range(m - k + 1))   # e^{-(m-k)y} h_k
                assert P * math.comb(m, k) == hk
    print('exact check u(y;k) = h_k/binom(m,k): ok')
    for m in range(mlo, mhi + 1):
        J = min(2 * m + 6, 22); vmin = None
        for _ in range(samples):
            kap = Fr(rng.randint(1, 60 * m), 60)
            x2 = rng.choice([Fr(1), 1 - Fr(1, 10 ** 4), Fr(rng.randint(1, 99), 100), Fr(1, (m + 1) ** 2)])     # x = e^{-2y}
            x1 = x2 * rng.choice([1 - Fr(1, 10 ** 5), Fr(9, 10), Fr(1, 2), Fr(1, 50)])
            a = series_log_noconst(taylor_shift(poly_Px(m, x1), kap, J)); b = series_log_noconst(taylor_shift(poly_Px(m, x2), kap, J))
            l = [p - q for p, q in zip(a, b)]
            # kappa = kap (1+tau)^{1/2}, s = kappa - kap
            s = [Fr(0)]; c = Fr(1)
            for j in range(1, J):
                c = c * (Fr(1, 2) - (j - 1)) / j; s.append(kap * c)
            L = compose(l, s)
            r = x2 / x1                                # D = (1/2) log r >= (r-1)/(r+1) (lower bound), rational
            Dlow = (r - 1) / (r + 1)
            for j in range(1, J):
                v = (-1) ** j * (L[j] - Dlow * s[j])   # true value has D >= Dlow and (-1)^j(-s_j) > 0
                done += 1
                if v > 0:
                    ok += 1
                else:
                    # sharpen the bound of D before calling it a violation
                    z = (r - 1) / (r + 1); D = sum(z ** (2 * i + 1) / (2 * i + 1) for i in range(60))
                    v = (-1) ** j * (L[j] - D * s[j])
                    if v > 0:
                        ok += 1
                    else:
                        bad += 1; print('  EXACT NON-POSITIVE: m', m, 'kappa', kap, 'x1', x1, 'x2', x2, 'j', j, float(v))
        print('m=%d J=%d: running total %d signs, %d positive, %d not, %.1fs' % (m, J, done, ok, bad, time.time() - t0), flush=True)
    print('TOTAL exact: %d signs decided rigorously, positive %d, not positive %d' % (done, ok, bad))


def mode_high(ms, J):
    t0 = time.time()
    for m in ms:
        for fr in ('1', '0.5'):
            bits = 3000
            F = FP(bits, J); ys = [mpf(v) for v in ('0.2', '0.6', '1.2', '2.5', '5')]
            T, size = ell_table(F, m, mpf(fr) * m * m, ys)
            thr = 10 ** 20 * size; bad = und = good = 0; rt = []
            for i in range(len(ys) - 1):
                d = [(T[i + 1][j] - T[i][j]) * (-1) ** j for j in range(J)]
                for j in range(1, J):
                    if abs(d[j]) <= thr: und += 1
                    elif d[j] > 0: good += 1
                    else: bad += 1
                rt.append(float(F.fl(d[J - 1]) / F.fl(d[J - 2])))
            print('m=%d nu0=%s m^2: orders 1..%d, decided positive %d, violations %d, undecided %d; last coefficient ratios %s (-> 1 means nearest singularity nu=0)  %.1fs'
                  % (m, fr, J - 1, good, bad, und, ['%.4f' % r for r in rt], time.time() - t0), flush=True)


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'series'
    if mode == 'series':
        ms = [int(v) for v in sys.argv[2].split(',')] if len(sys.argv) > 2 else [1, 2, 3, 4, 5, 7, 10]
        mode_series(ms, int(sys.argv[3]) if len(sys.argv) > 3 else 41, int(sys.argv[4]) if len(sys.argv) > 4 else 1500)
    elif mode == 'exact':
        a = [int(v) for v in sys.argv[2:]] + [1, 6, 12, 1][len(sys.argv) - 2:]
        mode_exact(*a[:4])
    else:
        ms = [int(v) for v in sys.argv[2].split(',')] if len(sys.argv) > 2 else [1, 5, 20]
        mode_high(ms, int(sys.argv[3]) if len(sys.argv) > 3 else 201)
