#!/usr/bin/env python3
"""A4-blind-monotone, script 1: certified signs of the divided differences in (**).

Claim (**).  m >= 1, y1 > y2 >= 0, h_k(y) = [z^k] (e^y + e^-y + z + 1/z)^m,
r_k = h_k(y1)/h_k(y2), phi(k^2) = cosh(log r_k) - 1 = (r_k - 1)^2 / (2 r_k),
nu_i = (m-i)^2.  Then (-1)^j phi[nu_0,...,nu_j] >= 0 for 0 <= j <= m.

Method (no floating point anywhere).  Choose x = e^y RATIONAL, x = p/q.  Then
    h_k = (pq)^-(m-k) * sum_i C(m,i) C(m,i+k) p^(2(m-k-i)) q^(2i)
is an exact rational, hence so is phi(k^2).  phi is rounded down to a multiple of 2^-P
(error < 2^-P, P = 6000 bits, about 1806 digits, doubled when needed up to 96000 bits).  The divided
difference times the lcm of the Lagrange denominators is an INTEGER combination
S_j = sum_i Phi_i w_ij,  so the sign is certified as soon as |S_j| > sum_i |w_ij|.
Anything not certified is reported, never guessed.  "margin" = |S_j| / sum_i |Phi_i w_ij| is the
scale-free distance from a sign change (its -log10 is the number of digits lost to cancellation).

Usage: python3 A4-blind-monotone_exact_signs.py PART     PART = grid | tiny | large | corner | random SEED | controls
"""
import sys
import time
import random
from fractions import Fraction as F
from math import comb, gcd

P0 = 6000


def weights(nodes):
    """w[j][i] integer, proportional (positive factor) to prod_{l<=j, l!=i} 1/(nu_i-nu_l)."""
    out = []
    for j in range(len(nodes)):
        dens = []
        for i in range(j + 1):
            d = 1
            for l in range(j + 1):
                if l != i:
                    d *= nodes[i] - nodes[l]
            dens.append(d)
        L = 1
        for d in dens:
            a = abs(d)
            L = L // gcd(L, a) * a
        out.append([L // d for d in dens])
    return out


_WCACHE = {}


def W(m):
    if m not in _WCACHE:
        _WCACHE[m] = weights([(m - i) ** 2 for i in range(m + 1)])
    return _WCACHE[m]


def h_scaled(m, x):
    """list over k=0..m of (numerator, denominator) of h_k at e^y = x (Fraction)."""
    p2, q2 = x.numerator ** 2, x.denominator ** 2
    pq = x.numerator * x.denominator
    pp = [1]
    qq = [1]
    dd = [1]
    for _ in range(m):
        pp.append(pp[-1] * p2)
        qq.append(qq[-1] * q2)
        dd.append(dd[-1] * pq)
    res = []
    for k in range(m + 1):
        s = 0
        for i in range(m - k + 1):
            s += comb(m, i) * comb(m, i + k) * pp[m - k - i] * qq[i]
        res.append((s, dd[m - k]))
    return res


def phi_fixed(m, x1, x2, P=P0):
    """floor(2^P * phi(k^2)) for k = m, m-1, ..., 0 (the order of the nodes nu_0, nu_1, ...)."""
    a, b = h_scaled(m, x1), h_scaled(m, x2)
    ONE = 1 << P
    out = []
    for k in range(m, -1, -1):
        num = a[k][0] * b[k][1]
        den = a[k][1] * b[k][0]
        # r = num/den, phi = (num-den)^2/(2 num den)
        out.append(((num - den) ** 2 * ONE) // (2 * num * den))
    return out


def signs(m, Phi, w=None):
    """certified sign (+1, 0 only for an exact zero, -1, or None) of (-1)^j phi[nu_0..nu_j]."""
    w = W(m) if w is None else w
    res = []
    for j in range(m + 1):
        S = sum(Phi[i] * w[j][i] for i in range(j + 1))
        err = sum(abs(c) for c in w[j])
        if j % 2:
            S = -S
        if S > err:
            res.append(1)
        elif S < -err:
            res.append(-1)
        else:
            res.append(None)
    return res


def log10_ratio(a, b):
    """log10(a/b) for huge positive integers."""
    from math import log10
    sa, sb = max(a.bit_length() - 60, 0), max(b.bit_length() - 60, 0)
    return log10((a >> sa) / (b >> sb)) + (sa - sb) * log10(2)


class Tally:
    def __init__(self):
        self.pairs = 0
        self.margin = (1.0, None)
        self.maxP = P0
        self.pos = 0
        self.zero0 = 0
        self.neg = []
        self.unk = []

    def run(self, m, x1, x2, tag):
        assert x1 > x2 >= 1
        P = P0
        while True:
            Phi = phi_fixed(m, x1, x2, P)
            assert Phi[0] == 0  # h_m = 1, so phi(nu_0) = 0 exactly
            s = signs(m, Phi)
            if None not in s[1:] or P >= 96000:
                break
            P *= 2
        self.maxP = max(self.maxP, P)
        w = W(m)
        for j in range(1, m + 1):
            S = abs(sum(Phi[i] * w[j][i] for i in range(j + 1)))
            A = sum(Phi[i] * abs(w[j][i]) for i in range(j + 1))
            if S:
                lr = log10_ratio(S, A)
                if lr < self.margin[0]:
                    self.margin = (lr, (m, j, tag))
        self.pairs += 1
        self.zero0 += 1
        for j in range(1, m + 1):
            if s[j] == 1:
                self.pos += 1
            elif s[j] == -1:
                self.neg.append((m, j, tag))
            else:
                self.unk.append((m, j, tag))

    def report(self, name, t0):
        print(f"[{name}] pairs (m,y1,y2): {self.pairs};  j=0 exact zeros: {self.zero0};  "
              f"j>=1 certified strictly positive: {self.pos};  NEGATIVE: {len(self.neg)};  "
              f"undecided: {len(self.unk)};  {time.time() - t0:.1f}s")
        print(f"      smallest margin: 10^{self.margin[0]:.1f} at {self.margin[1]};  largest P used: {self.maxP} bits")
        for z in self.neg[:10]:
            print("   NEGATIVE", z)
        for z in self.unk[:10]:
            print("   undecided", z)


def part_grid():
    t0 = time.time()
    T = Tally()
    xs = [F(1), F(101, 100), F(11, 10), F(5, 4), F(3, 2), F(2), F(3), F(5), F(10), F(30), F(1000)]
    for m in range(1, 41):
        for b in range(len(xs)):
            for a in range(b + 1, len(xs)):
                if m > 20 and (a + b) % 2 == 0 and m % 5:
                    continue
                T.run(m, xs[a], xs[b], (str(xs[a]), str(xs[b])))
    T.report("grid", t0)


def part_tiny():
    t0 = time.time()
    T = Tally()
    for m in range(1, 41):
        for x2 in (F(1), F(1) + F(1, 10 ** 12), F(1001, 1000), F(6, 5), F(2), F(17), F(10 ** 6)):
            for e in (3, 10, 30, 60) if x2 > 1 else (1, 2, 3, 10, 30, 60):
                T.run(m, x2 * (1 + F(1, 10 ** e)), x2, ("x2", str(x2), "D~1e-%d" % e))
    T.report("tiny D", t0)


def part_large():
    t0 = time.time()
    T = Tally()
    for m in range(1, 41):
        for x2 in (F(1), F(1) + F(1, 10 ** 20), F(3, 2), F(10 ** 3), F(10 ** 20)):
            for e in (2, 5, 20, 50, 100):
                T.run(m, x2 * 10 ** e, x2, ("x2", str(x2)[:12], "D~%g" % (e * 2.302585)))
    T.report("large D", t0)


def part_corner():
    """digits lost in the hardest corner y2 = 0, y1 = D small (there phi[nu_0..nu_j] = O(D^(2j)))."""
    t0 = time.time()
    for m in (10, 20, 30, 40):
        row = []
        for e in (1, 2, 3, 4, 5, 8):
            T = Tally()
            T.run(m, 1 + F(1, 10 ** e), F(1), "corner")
            assert not T.neg and not T.unk
            row.append("D~1e-%d: 10^%.0f" % (e, T.margin[0]))
        print(f"[corner] m={m}, y2=0, smallest margin:  " + ",  ".join(row))
    print(f"corner done in {time.time() - t0:.1f}s, all signs certified positive")


def part_random(seed):
    t0 = time.time()
    rng = random.Random(seed)
    T = Tally()
    while time.time() - t0 < 45:
        m = rng.choice([rng.randint(2, 12), rng.randint(13, 40), rng.randint(30, 40)])

        def eps(lo, hi):
            u = rng.uniform(lo, hi)
            e = int(u // 1)
            mant = rng.randint(10 ** 5, 10 ** 6 - 1)
            return F(mant, 10 ** 5) * (F(10) ** e)
        x2 = F(1) if rng.random() < 0.25 else 1 + eps(-15, 4)
        x1 = x2 * (1 + eps(-20, 8))
        T.run(m, x1, x2, ("x2=%.6g" % float(x2), "x1/x2-1=%.6g" % float(x1 / x2 - 1)))
    T.report("random seed %d" % seed, t0)


def part_controls():
    """The test must be able to FAIL.  Three deliberately wrong statements."""
    t0 = time.time()
    # (a) wrong variable: nodes k instead of k^2
    bad = 0
    tot = 0
    first = None
    for m in range(2, 21):
        wk = weights([m - i for i in range(m + 1)])
        for x1, x2 in ((F(2), F(1)), (F(3), F(2)), (F(11, 10), F(1)), (F(10), F(3, 2)), (F(1001, 1000), F(1))):
            s = signs(m, phi_fixed(m, x1, x2), wk)
            tot += m
            c = sum(1 for z in s[1:] if z == -1)
            bad += c
            if c and first is None:
                first = (m, str(x1), str(x2), s)
    print(f"[control a] variable k instead of k^2: {bad} of {tot} signs are certified NEGATIVE; first: {first}")
    # (b) one value perturbed: how small a relative change of a single value is noticed?
    for m, x1, x2 in ((40, F(2), F(1)), (40, F(11, 10), F(1)), (40, F(101, 100), F(1)), (20, F(11, 10), F(1))):
        Phi = phi_fixed(m, x1, x2)
        line = []
        for e in (10, 20, 30, 40, 50, 60, 80, 100, 120, 160):
            hit = 0
            for i in range(1, m + 1):
                for sg in (1, -1):
                    Q = list(Phi)
                    Q[i] += sg * (Q[i] // 10 ** e)
                    if -1 in signs(m, Q):
                        hit += 1
            line.append("1e-%d: %d/%d" % (e, hit, 2 * m))
        print(f"[control b] m={m}, x1={x1}, x2={x2}: one value changed by a relative eps, sign flip detected  " + ", ".join(line))
    # (c) wrong function: nodes k^2 but cosh L - 1 replaced by 1 - 1/cosh L (not absolutely monotone in L)
    bad = 0
    tot = 0
    for m in range(2, 21):
        for x1, x2 in ((F(2), F(1)), (F(3), F(2)), (F(10), F(3, 2))):
            a, b = h_scaled(m, x1), h_scaled(m, x2)
            Q = []
            for k in range(m, -1, -1):
                n, d = a[k][0] * b[k][1], a[k][1] * b[k][0]
                Q.append(((n - d) ** 2 << P0) // (n * n + d * d))
            s = signs(m, Q)
            tot += m
            bad += sum(1 for z in s[1:] if z == -1)
    print(f"[control c] 1 - sech(L) instead of cosh(L) - 1: {bad} of {tot} signs are certified NEGATIVE")
    print(f"controls done in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    part = sys.argv[1] if len(sys.argv) > 1 else "grid"
    if part == "grid":
        part_grid()
    elif part == "tiny":
        part_tiny()
    elif part == "large":
        part_large()
    elif part == "random":
        part_random(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    elif part == "controls":
        part_controls()
    elif part == "corner":
        part_corner()
    else:
        raise SystemExit("unknown part")
