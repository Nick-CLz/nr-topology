#!/usr/bin/env python3
"""A6-falsify, statement (1): high-precision OPTIMISATION over (y_1, y_2, theta), n = 2..40.

Minimise  R(y_2, D, theta) = G/(cosh L_0 - 1),  G = sum_{|k|<=m} c_|k| (cosh L_|k| - 1) e^{ik theta}
(statement (1) is G >= 0).  All arithmetic in 420-bit fixed point (about 126 digits); h_k by the positive downward
recurrence (m-k+1)h_{k-1} = (m+k+1)h_{k+1} + 2k cosh(y) h_k; cosh L_k - 1 = (h_k(y1)-h_k(y2))^2/(2 h_k(y1)h_k(y2)).
 inner problem: global minimum over theta in [0,pi] (grid of 8n+1 points, then golden-section on the 3 best cells);
 outer problem: Nelder-Mead in (log y_2, log D) from many starts, in four boxes:
   'all'      : 1e-7 <= y_2 <= 3 log n + 3,        1e-7 <= D <= 12
   'logn'     : 0.5 log n <= y_2 <= 1.5 log n + 1,  same D            (y_2 near log n)
   'moderate' : y_2 in the 'all' box,               0.3 <= D <= 3      (D moderate)
   'far'      : y_2 >= 1.5 log n
Reference value: the corner y_2 -> 0, D -> 0, where L_k/L_0 -> (m^2-k^2)/m^2, i.e.
   R_corner(theta) = sum c_|k| (1-k^2/m^2)^2 e^{ik theta}   (minimum over theta printed as 'corner').

usage: python3 A6-falsify_ineq_opt.py [n_lo n_hi [starts]]
"""
import sys, math, random, time
import numpy as np
from mpmath import mp, mpf, cosh, cos, pi

BITS = 420
mp.prec = BITS + 40
ONE = 1 << BITS


def fx(v):
    return int(mp.nint(mpf(v) * ONE))


class Problem:
    def __init__(self, n):
        self.n = n; self.m = n - 1
        self.G = 8 * n
        rows = []
        for g in range(self.G + 1):
            rows.append(self.cosrow(pi * g / self.G))
        self.C = np.array(rows, dtype=object)
        self.cache = {}

    def cosrow(self, th):
        c2 = fx(2 * cos(th)); row = [ONE, c2 >> 1]
        for k in range(2, self.m + 1):
            row.append(((c2 * row[-1]) >> BITS) - row[-2])
        return row[:self.m + 1]

    def h(self, y):
        X = fx(2 * cosh(y)); m = self.m
        h = [0] * (m + 2); h[m] = ONE
        for k in range(m, 0, -1):
            h[k - 1] = ((m + k + 1) * h[k + 1] + ((k * X * h[k]) >> BITS)) // (m - k + 1)
        return h[:m + 1]

    def coef(self, y2, D):
        n, m = self.n, self.m
        A = self.h(mpf(y2) + mpf(D)); B = self.h(mpf(y2))
        w = [((a - b) ** 2 << BITS) // (2 * a * b) for a, b in zip(A, B)]
        w0 = w[0]
        return np.array([((2 if k else 1) * (n - k) * w[k] << BITS) // (n * w0) for k in range(m + 1)], dtype=object)

    def corner(self):
        n, m = self.n, self.m
        return np.array([(((2 if k else 1) * (n - k) * (m * m - k * k) ** 2) << BITS) // (n * m ** 4) for k in range(m + 1)],
                        dtype=object)

    def val(self, co, th):
        return sum(a * b for a, b in zip(co, self.cosrow(th))) / ONE / ONE

    def min_theta(self, co, refine=True):
        v = self.C.dot(co)
        G = self.G
        cand = [g for g in range(G + 1) if (g == 0 or v[g] <= v[g - 1]) and (g == G or v[g] <= v[g + 1])]
        cand.sort(key=lambda g: v[g])
        best = (float(v[cand[0]] >> BITS) / float(ONE), math.pi * cand[0] / G)
        if not refine:
            return best
        gr = (math.sqrt(5) - 1) / 2
        for g in cand[:3]:
            a = math.pi * max(0, g - 1) / G; b = math.pi * min(G, g + 1) / G
            c = b - gr * (b - a); d = a + gr * (b - a)
            fc = self.fval(co, c); fd = self.fval(co, d)
            for _ in range(22):
                if fc < fd:
                    b, d, fd = d, c, fc; c = b - gr * (b - a); fc = self.fval(co, c)
                else:
                    a, c, fc = c, d, fd; d = a + gr * (b - a); fd = self.fval(co, d)
            for f, t in ((fc, c), (fd, d)):
                if f < best[0]:
                    best = (f, t)
        return best

    def fval(self, co, th):
        s = sum(a * b for a, b in zip(co, self.cosrow(mpf(th))))
        return float(s >> BITS) / float(ONE)


def nelder_mead(f, x0, step, box, it=60):
    def clip(p):
        return [min(max(p[i], box[i][0]), box[i][1]) for i in range(2)]
    S = [clip(x0), clip([x0[0] + step, x0[1]]), clip([x0[0], x0[1] + step])]
    F = [f(p) for p in S]
    for _ in range(it):
        o = sorted(range(3), key=lambda i: F[i]); S = [S[i] for i in o]; F = [F[i] for i in o]
        if max(abs(S[2][0] - S[0][0]), abs(S[2][1] - S[0][1])) < 1e-3:
            break
        c = [(S[0][i] + S[1][i]) / 2 for i in range(2)]
        r = clip([2 * c[i] - S[2][i] for i in range(2)]); fr = f(r)
        if fr < F[0]:
            e = clip([3 * c[i] - 2 * S[2][i] for i in range(2)]); fe = f(e)
            S[2], F[2] = (e, fe) if fe < fr else (r, fr)
        elif fr < F[1]:
            S[2], F[2] = r, fr
        else:
            k = clip([(c[i] + S[2][i]) / 2 for i in range(2)]); fk = f(k)
            if fk < F[2]:
                S[2], F[2] = k, fk
            else:
                for j in (1, 2):
                    S[j] = [(S[j][i] + S[0][i]) / 2 for i in range(2)]; F[j] = f(S[j])
    i = min(range(3), key=lambda i: F[i])
    return F[i], S[i]


def main():
    lo = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    hi = int(sys.argv[2]) if len(sys.argv) > 2 else 14
    starts = int(sys.argv[3]) if len(sys.argv) > 3 else 5
    rng = random.Random(77 + lo)
    t0 = time.time(); neg = 0; evals = 0; glob = None
    for n in range(lo, hi + 1):
        P = Problem(n); ln = math.log(n)
        corner = P.min_theta(P.corner())
        lg = math.log
        boxes = {'all': ((lg(1e-7), lg(3 * ln + 3)), (lg(1e-7), lg(12))),
                 'logn': ((lg(0.5 * ln), lg(1.5 * ln + 1)), (lg(1e-7), lg(12))),
                 'moderate': ((lg(1e-7), lg(3 * ln + 3)), (lg(0.3), lg(3))),
                 'far': ((lg(1.5 * ln), lg(4 * ln + 4)), (lg(1e-7), lg(12)))}
        line = 'n=%2d corner %.8f (2n*R=%.6f, theta/pi=%.4f)' % (n, corner[0], 2 * n * corner[0], corner[1] / math.pi)
        for name, box in boxes.items():
            cnt = [0]

            def f(p):
                cnt[0] += 1
                return P.min_theta(P.coef(math.exp(p[0]), math.exp(p[1])), refine=False)[0]
            best = None
            for s in range(starts):
                x0 = [rng.uniform(*box[0]), rng.uniform(*box[1])]
                r = nelder_mead(f, x0, 1.0, box)
                if best is None or r[0] < best[0]:
                    best = r
            y2, D = math.exp(best[1][0]), math.exp(best[1][1])
            v, th = P.min_theta(P.coef(y2, D))
            evals += cnt[0]
            if v <= 0:
                neg += 1
            if glob is None or 2 * n * v < glob[0]:
                glob = (2 * n * v, n, y2, D, th / math.pi, name)
            line += ' | %s %.6f @y2=%.2g,D=%.2g,th=%.3fpi' % (name, 2 * n * v, y2, D, th / math.pi)
        print(line, flush=True)
    print('TOTAL n=%d..%d: outer evaluations %d (each = global min over theta), negative minima: %d, smallest 2n*R = %.6f at n=%d y2=%.3g D=%.3g theta=%.4f pi (%s), %.1fs'
          % ((lo, hi, evals, neg) + glob + (time.time() - t0,)))


if __name__ == '__main__':
    main()
