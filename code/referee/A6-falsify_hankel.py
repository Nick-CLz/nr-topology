#!/usr/bin/env python3
"""A6-falsify: test of the STRONGER structure behind statement (2) (see the proof in the report, resolvent argument):

  (-1)^{j+1} (d/dnu)^{j+1} L(nu) / (j+1)! = int (s+nu)^{-(j+2)} dS(s),   j >= 0,  S a positive measure on [0,oo),
  L(nu) = log( u(y_1; sqrt nu) / u(y_2; sqrt nu) ).

With nu = nu0 (1+tau) and x = nu0/(s+nu0) in (0,1] this says that  M_j := (-1)^{j+1} [tau^{j+1}] L(nu0(1+tau)) = int x^j dS'(x) is a
Hausdorff moment sequence.  So all Hankel determinants of (M_{i+j}), (M_{i+j+1}) and (M_{i+j} - M_{i+j+1}) must be > 0: a much sharper
test than the signs of the single derivatives (which are the 1x1 determinants).
The series come from A6-falsify_cm.py (definition of u, fixed point).  Every determinant is computed at two precisions; a sign counts as
decided only if the two values agree to 10 digits.  Control: the same determinants with the b = 1 coefficient of u changed by 1 + 10^-6.
usage: python3 A6-falsify_hankel.py [size] [random cases] [seed]
"""
import sys, os, random, time, importlib.util
from mpmath import mp, mpf, matrix, det, sqrt, exp

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('cm', os.path.join(HERE, 'A6-falsify_cm.py'))
C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)


def moments(bits, J, m, fr, y1, y2, eps=0):
    F = C.FP(bits, J + 1); s = F.kappa(mpf(fr) * m * m); A = [[F.ONE] + [0] * J]
    for b in range(1, m + 1):                                         # A_b = A_{b-1} (b-1-m)(kappa-m+b-1)/((kappa+b) b)
        fac = [(b - 1 - m) * v for v in s]; fac[0] += (b - 1 - m) * (b - 1 - m) * F.ONE
        den = [b * v for v in s]; den[0] += b * b * F.ONE
        A.append(F.div(F.mul(A[-1], fac), den))
    if eps: A[1] = [v + v // eps for v in A[1]]
    out = []
    for y in (mpf(y1), mpf(y2)):
        x = F.fx(exp(-2 * y)); p = F.ONE; U = [0] * (J + 1)
        for b in range(m + 1):
            for j in range(J + 1): U[j] += A[b][j] * p
            p = (p * x) >> F.B
        l = F.log([v >> F.B for v in U]); Y = F.fx(y)
        out.append([a - ((k * Y) >> F.B) for a, k in zip(l, s)])       # + (m - kappa) y; the constant m y does not matter for j >= 1
    return [(-1) ** (j + 1) * F.fl(out[0][j + 1] - out[1][j + 1]) for j in range(J)]


def dets(M, size):
    r = []
    for name, seq in (('M', M), ('shift', M[1:]), ('M-shift', [a - b for a, b in zip(M, M[1:])])):
        for k in range(1, size + 1):
            r.append((name, k, det(matrix([[seq[i + j] for j in range(k)] for i in range(k)]))))
    return r


def run(cases, size, eps=0):
    pos = neg = und = 0; first = []
    for c in cases:
        a = dets(moments(5000, 2 * size + 1, *c, eps=eps), size); mp.prec = 5064
        b = dets(moments(7000, 2 * size + 1, *c, eps=eps), size)
        for (nm, k, u), (_, _, v) in zip(a, b):
            if abs(u - v) > abs(v) * mpf(10) ** -10: und += 1
            elif v > 0: pos += 1
            else:
                neg += 1
                if len(first) < 2: first.append((c, nm, k, mp.nstr(v, 3)))
    return pos, neg, und, first


def main():
    size = int(sys.argv[1]) if len(sys.argv) > 1 else 7; R = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    rng = random.Random(int(sys.argv[3]) if len(sys.argv) > 3 else 1); t0 = time.time()
    cases = [(5, '0.3', '1', '0.5'), (20, '0.7', '0.4', '0.1'), (39, '1', '3', '2.5'), (39, '0.1', '0.2', '0.05'), (1, '0.5', '1', '0'), (2, '1', '2', '0')]
    for _ in range(R):
        y2 = round(rng.choice([0, rng.uniform(0.01, 1), rng.uniform(0, 4)]), 3); y1 = round(y2 + rng.choice([0.02, 0.3, 1.5]) * rng.uniform(0.5, 1.5), 3)
        cases.append((rng.choice([1, 2, 3, 5, 8, 12, 20, 30, 45]), str(round(rng.choice([rng.uniform(0.001, 0.1), rng.uniform(0.1, 1), 1.0]), 4)), str(y1), str(y2)))
    r = run(cases, size); print('Hankel determinants up to %dx%d, %d cases (m,nu0/m^2,y1,y2): positive %d, negative %d, undecided %d %s  %.1fs' % ((size, size, len(cases)) + r + (time.time() - t0,)), flush=True)
    r = run(cases[:4], size, eps=10 ** 6); print('control (b = 1 coefficient of u times 1+1e-6), 4 cases: positive %d, negative %d, undecided %d, first %s  %.1fs' % (r + (time.time() - t0,)))


if __name__ == '__main__':
    main()
