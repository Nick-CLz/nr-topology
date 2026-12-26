#!/usr/bin/env python3
"""A6-falsify, statement (3):  T_N(theta) = sum_{|k|<=N} (lambda+1)_{N-|k|} (lambda)_{N+|k|} / ((N-|k|)! (N+|k|)!) e^{ik theta}
   = sum_{i=0}^N kappa_i [C_i^{(mu)}(cos(theta/2)) / C_i^{(mu)}(1)]^2,  mu = (lambda+1)/2,  with the STATED kappa_i, and kappa_i >= 0.

mode 'exact': random rational lambda >= 1 (also lambda = 1, 1 + 10^-6, integers, huge), N = N_lo..N_hi.  Both sides are polynomials
   of degree N in x^2, x = cos(theta/2); they are compared at N+1 distinct rational x^2, which PROVES the identity for that
   (lambda, N).  C_i by its three-term recurrence, cos(k theta) by the Chebyshev recurrence; all in exact fractions.
   Signs of kappa_i exact: kappa_N > 0, kappa_{N-1} = 0, kappa_i >= 0.  Also: step (d), Phi_1 = prefactor * Psi and every term
   of Psi > 0.
mode 'mod':   the same identities at random (lambda, x) modulo the primes 2^127-1 and 2^89-1 for N up to N_hi
   (polynomial identity testing: tests the formula for ALL lambda at once, failure probability < 10^-20).
mode 'indep': kappa_i recomputed independently by triangular elimination (no use of the stated formula) and compared, N <= 14.
usage: python3 A6-falsify_sos_exact.py exact N_lo N_hi per_N seed | mod N_lo N_hi step | indep
"""
import sys, math, random, time
from fractions import Fraction as Fr


def poch(a, s):
    r = a - a + 1
    for i in range(s):
        r = r * (a + i)
    return r


def kappa_stated(lam, N, one):
    """the kappa_i of step (c), literally; one = 1 in the field (Fraction(1) or Mod)"""
    half = one / 2
    out = []; phis = []
    fN = math.factorial(N)
    q = [one]                                              # q_i = (lam+1)_i / i!
    for i in range(1, N + 1):
        q.append(q[-1] * (lam + i) / i)
    pre = poch(lam, N) * (lam + N) / (lam * fN)
    for i in range(N + 1):
        M = N - i
        # Phi_1 = 4F3(-M, N+lam+i, lam+1+i, lam/2+1+i ; lam+1/2+i, (lam+1)/2+i, lam+2i+2 ; 1)
        t = one; s = one
        for r in range(M):
            t = t * ((r - M) * (N + lam + i + r)) * ((lam + 1 + i + r) * (lam / 2 + 1 + i + r)) / \
                (((lam + half + i + r) * ((lam + 1) / 2 + i + r)) * ((lam + 2 * i + 2 + r) * (r + 1)))
            s = s + t
        phis.append(s)
        a = poch(one * (-N), i) * (-1) ** i * poch(N + lam, i) * poch(lam / 2 + 1, i) / \
            (math.factorial(i) * poch(lam + 1 + i, i) * poch((lam + 1) / 2, i))
        b = poch(lam + half + i, M) / poch(half, N)
        qq = q[N - 1] if N >= 1 else one * 0
        out.append(pre * a * b * math.factorial(i) * (q[i] - qq) * s)
    return out, phis


def T_direct(lam, N, x, one):
    a = [one]; b = [one]
    for j in range(1, N + 1):
        a.append(a[-1] * (lam + j) / j)                    # (lam+1)_j / j!
    for j in range(1, 2 * N + 1):
        b.append(b[-1] * (lam + j - 1) / j)                # (lam)_j / j!
    c = 2 * x * x - 1; T0, T1 = one, c; s = a[N] * b[N]
    for k in range(1, N + 1):
        s = s + 2 * a[N - k] * b[N + k] * T1
        T0, T1 = T1, 2 * c * T1 - T0
    return s


def squares(lam, N, x, one):
    G = [one, x]
    for i in range(1, N):
        G.append(((2 * i + 1 + lam) * x * G[i] - i * G[i - 1]) / (i + 1 + lam))
    return [g * g for g in G[:N + 1]]


def psi_check(lam, N, i, phi):
    """step (d) for M = N-i >= 2: returns (identity holds, all terms of Psi positive)"""
    M = N - i; h = Fr(1, 2)
    terms = []
    t = Fr(1)
    for s in range(M - 1):
        terms.append(t)
        t = t * (s - M) * (2 - M + s) * (i + 1 + s) * (lam / 2 + 1 + i + s) / \
            ((lam + 2 * i + 2 + s) * (Fr(3, 2) - M + s) * ((3 - lam) / 2 - M + s) * (s + 1))
    Psi = sum(terms)
    rhs = poch((lam - 1) / 2, M) * poch(-h, M) / (poch(lam + h + i, M) * poch((lam + 1) / 2 + i, M)) * Psi
    return rhs == phi, all(v > 0 for v in terms)


def mode_exact(Nlo, Nhi, per, seed):
    rng = random.Random(seed); t0 = time.time(); cases = coeffs = 0; bad = []
    minT = None
    for N in range(Nlo, Nhi + 1):
        lams = []
        for _ in range(per):
            kind = rng.randrange(5)
            if kind == 0: lams.append(1 + Fr(rng.randint(1, 999), 10 ** rng.randint(3, 7)))
            elif kind == 1: lams.append(Fr(rng.randint(2, 41)))
            elif kind == 2: lams.append(Fr(rng.randint(1000, 10 ** 6), rng.randint(1, 9)))
            else: lams.append(1 + Fr(rng.randint(0, 400), rng.randint(1, 40)))
        if N % 5 == 0: lams.append(Fr(1))
        for lam in lams:
            kap, phis = kappa_stated(lam, N, Fr(1))
            cases += 1; coeffs += N + 1
            if not (kap[N] > 0 and kap[N - 1] == 0 and all(k >= 0 for k in kap)):
                bad.append(('sign', N, lam))
            if lam > 1 and not all(k > 0 for k in kap[:max(0, N - 1)]):
                bad.append(('strict sign', N, lam))
            if phis[N] != 1: bad.append(('Phi_1 at i=N', N, lam))
            for i in range(0, N - 1):
                r = psi_check(lam, N, i, phis[i])
                if r != (True, True): bad.append(('step (d)', N, lam, i, r))
            for j in range(N + 1):
                x = Fr(j, N + 1)
                S = squares(lam, N, x, Fr(1))
                t = T_direct(lam, N, x, Fr(1))
                if t != sum(k * s for k, s in zip(kap, S)): bad.append(('identity', N, lam, x))
                if t < 0: bad.append(('T_N < 0', N, lam, x, float(t)))
        if N % 5 == 0 or N == Nhi:
            print('N=%d done: %d (lambda,N) cases, %d coefficients kappa_i, failures %d, %.1fs' % (N, cases, coeffs, len(bad), time.time() - t0), flush=True)
        if time.time() - t0 > 250: print('time limit'); break
    print('TOTAL exact: cases', cases, 'coefficients', coeffs, 'failures', len(bad), bad[:5])


class Mod:
    P = 2 ** 127 - 1
    __slots__ = ('v',)
    def __init__(s, v): s.v = v % Mod.P
    @staticmethod
    def _c(o):
        return o.v if isinstance(o, Mod) else o
    def __add__(s, o): return Mod(s.v + Mod._c(o))
    __radd__ = __add__
    def __sub__(s, o): return Mod(s.v - Mod._c(o))
    def __rsub__(s, o): return Mod(Mod._c(o) - s.v)
    def __mul__(s, o): return Mod(s.v * Mod._c(o))
    __rmul__ = __mul__
    def __neg__(s): return Mod(-s.v)
    def __truediv__(s, o): return Mod(s.v * pow(Mod._c(o) % Mod.P, -1, Mod.P))
    def __eq__(s, o): return (s.v - Mod._c(o)) % Mod.P == 0


def mode_mod(Nlo, Nhi, step):
    t0 = time.time(); bad = []; cnt = 0
    for P in (2 ** 127 - 1, 2 ** 89 - 1):
        Mod.P = P; rng = random.Random(P % 1000003)
        for N in range(Nlo, Nhi + 1, step):
            lam = Mod(rng.randrange(P)); x = Mod(rng.randrange(P)); one = Mod(1)
            kap, _ = kappa_stated(lam, N, one)
            S = squares(lam, N, x, one); s = Mod(0)
            for k, q in zip(kap, S): s = s + k * q
            cnt += 1
            if not (s == T_direct(lam, N, x, one)): bad.append((P, N))
            if not (kap[N - 1] == 0): bad.append(('kappa_{N-1}', P, N))
            if time.time() - t0 > 250: print('time limit at N', N); break
    print('TOTAL modular identity tests: %d (N = %d..%d step %d, two primes), failures %s, %.1fs' % (cnt, Nlo, Nhi, step, bad, time.time() - t0))


def mode_indep():
    """expand T_N in the basis of squares by elimination in powers of X = x^2"""
    rng = random.Random(5); t0 = time.time(); bad = 0; cnt = 0
    for N in range(1, 15):
        for lam in (Fr(1), Fr(3, 2), Fr(2), Fr(rng.randint(41, 400), 40), Fr(rng.randint(11, 90), 7)):
            if lam < 1: continue
            # polynomials in x (ascending)
            def pm(p, q):
                r = [Fr(0)] * (len(p) + len(q) - 1)
                for i, a in enumerate(p):
                    for j, b in enumerate(q): r[i + j] += a * b
                return r
            G = [[Fr(1)], [Fr(0), Fr(1)]]
            for i in range(1, N):
                a = [Fr(0)] + [c * (2 * i + 1 + lam) for c in G[i]]; b = [c * i for c in G[i - 1]] + [Fr(0)] * 2
                G.append([(u - v) / (i + 1 + lam) for u, v in zip(a, b)])
            Sq = [pm(g, g)[::2] for g in G]                 # in X = x^2, degree i
            # T_N as polynomial in X: cos(k theta) = T_k(2X-1)
            Tk = [[Fr(1)], [Fr(-1), Fr(2)]]
            for k in range(1, N):
                a = pm([Fr(-2), Fr(4)], Tk[k]); b = Tk[k - 1] + [Fr(0)] * 2
                Tk.append([u - v for u, v in zip(a, b)])
            co = [Fr(0)] * (N + 1)
            for k in range(N + 1):
                w = poch(lam + 1, N - k) * poch(lam, N + k) / (math.factorial(N - k) * math.factorial(N + k)) * (2 if k else 1)
                for i, v in enumerate(Tk[k]): co[i] += w * v
            kap = [None] * (N + 1)
            for i in range(N, -1, -1):
                kap[i] = co[i] / Sq[i][i]
                for r in range(i + 1): co[r] -= kap[i] * Sq[i][r]
            st, _ = kappa_stated(lam, N, Fr(1)); cnt += N + 1
            if kap != st: bad += 1; print('MISMATCH', N, lam)
    print('independent elimination vs stated kappa_i: %d coefficients compared, mismatching cases %d, %.1fs' % (cnt, bad, time.time() - t0))


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'indep'
    a = [int(v) for v in sys.argv[2:]]
    if mode == 'exact':
        a += [1, 20, 3, 1][len(a):]; mode_exact(*a)
    elif mode == 'mod':
        a += [1, 40, 1][len(a):]; mode_mod(*a)
    else:
        mode_indep()
