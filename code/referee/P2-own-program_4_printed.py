#!/usr/bin/env python3
"""P2-own-program, part 4: the example N = 59, m = 58 that is printed in the proof of Proposition prop:degree(ii).

usage:  python3 P2-own-program_4_printed.py

The numbers below were typed in from the text of the paper (not taken from the data file).
Exact arithmetic with fractions: r^e and cos(k psi) = Re((1 + i t)^(2k))/(1 + t^2)^k are exact rational numbers;
r_18 is enclosed between two neighbouring multiples of 10^-40 by exact comparison of S_{58,0} with 0 at both ends
(S_{58,0} is strictly monotone in r_18 > 0, because its coefficient 2 cos(58 psi_18) is not 0);
every term of a sum is rounded outwards to multiples of 10^-50.
"""
from fractions import Fraction as F
from math import atan, degrees

N, m, c = 59, 58, 23
a = F("0.83095")
r = [None,
     "0.95837", "0.97577", "0.98239", "0.98544", "0.98788", "0.98986",
     "0.99190", "0.99400", "0.99513", "0.99553", "0.99589", "0.99634",
     "0.99697", "0.99782", "0.99912", "1.00000", "0.99994", "0.99992"]
t = [None,
     "1.18042", "1.08551", "0.99311", "0.90321", "0.81821", "0.73873",
     "0.66379", "0.59386", "0.52800", "0.46496", "0.40428", "0.34585",
     "0.28929", "0.23428", "0.18065", "0.12866", "0.07711", "0.02562"]
r = [None] + [F(v) for v in r[1:]]
t = [None] + [F(v) for v in t[1:]]
J = len(r) - 1
assert J == 18 and len(t) == 19
assert c + 2 * J == N

G = 10 ** 50


def cosk(j):
    """exact cos(k psi_j), k = 0..m, as fractions with (not reduced) integer numerators and denominators."""
    p, q = t[j].numerator, t[j].denominator
    wr, wi, d = q * q - p * p, 2 * p * q, q * q + p * p
    x, y, e, out = 1, 0, 1, []
    for k in range(m + 1):
        out.append((x, e))
        x, y, e = x * wr - y * wi, x * wi + y * wr, e * d
    return out


COS = [None] + [cosk(j) for j in range(1, J + 1)]


def term(k, e, j, rad):
    """floor and ceiling (in units 1/G) of (-1)^k 2 cos(k psi_j) rad^e."""
    x, d = COS[j][k]
    num = (-1) ** k * 2 * x * rad.numerator ** e * G
    den = d * rad.denominator ** e
    return num // den, -((-num) // den)


def S(k, p, r18lo, r18hi):
    """enclosure (lo, hi) in units 1/G of S_{k,p}."""
    e = k + 2 * p
    num, den = c * a.numerator ** e * G, a.denominator ** e
    lo, hi = num // den, -((-num) // den)
    for j in range(1, J):
        u, v = term(k, e, j, r[j])
        lo, hi = lo + u, hi + v
    u1, v1 = term(k, e, J, r18lo)
    u2, v2 = term(k, e, J, r18hi)
    return lo + min(u1, u2), hi + max(v1, v2)


def main():
    # r_18 from S_{58,0} = 0
    x, d = COS[J][m]
    print("2 cos(58 psi_18) = %.6f" % float(F(2 * x, d)))
    increasing = x > 0
    Q = 10 ** 40
    lo, hi = Q * 9 // 10, Q * 11 // 10
    s = lambda X: S(m, 0, F(X, Q), F(X, Q))
    below = lambda X: (s(X)[1] < 0) if increasing else (s(X)[0] > 0)       # certainly to the left of the zero
    above = lambda X: (s(X)[0] > 0) if increasing else (s(X)[1] < 0)
    assert below(lo) and above(hi)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if below(mid):
            lo = mid
        elif above(mid):
            hi = mid
        else:
            break
    assert below(lo) and above(hi)
    r18lo, r18hi = F(lo, Q), F(hi, Q)
    print("r_18 in [%s, %s] * 10^-40" % (lo, hi))
    print("r_18 = %.12f, printed 0.99992, difference %.2e; rounded to 5 decimals: %.5f" % (
        float(r18lo), float(r18lo - r[J]), float(r18lo)))
    rmax = max([float(v) for v in r[1:J]] + [float(r18hi)])
    print("moduli: a = %.5f, the r_j lie in [%.5f, %.5f]; number of coordinates %d" % (float(a), float(min(r[1:])), rmax, c + 2 * J))

    npos = nneg = nund = 0
    worst = None
    rows = []
    for k in range(1, m):
        vals = []
        for p in range(0, m - k + 1):
            lo_, hi_ = S(k, p, r18lo, r18hi)
            vals.append((lo_, hi_, p))
            if lo_ > 0:
                npos += 1
            elif hi_ < 0:
                nneg += 1
            else:
                nund += 1
        big = max(vals)
        small = min(vals, key=lambda v: v[1])
        assert big[0] > 0, "k=%d: no positive sum" % k
        assert small[1] < 0, "k=%d: no negative sum" % k
        mar = min(big[0], -small[1]) / G
        rows.append((k, big[2], big[0] / G, small[2], small[1] / G))
        if worst is None or mar < worst[0]:
            worst = (mar, k, big[2], small[2])
    print("the printed vector is admissible of order 58: for each k = 1..57 there is a positive and a negative S_{k,p}, p <= 58-k")
    print("sums: %d positive, %d negative, %d undecided; smallest margin %.6e at k=%d (p+=%d, p-=%d)" % ((npos, nneg, nund) + worst))
    print("k: p+ max S, p- min S")
    print("; ".join("%d: %d %.4f, %d %.4f" % row for row in rows))

    # the angles
    psi = [None] + [2 * degrees(atan(float(v))) for v in t[1:]]
    steps = [psi[j] - psi[j + 1] for j in range(1, J)]
    print("angles psi_j in degrees:", ", ".join("%.2f" % v for v in psi[1:]))
    print("steps:", ", ".join("%.2f" % v for v in steps))
    print("first %.2f, last %.2f, steps from %.2f to %.2f, mean %.2f" % (psi[1], psi[J], min(steps), max(steps), sum(steps) / len(steps)))
    print("360/59 = %.3f, 360/62 = %.3f" % (360 / 59, 360 / 62))
    # if psi_18 is replaced by -psi_18: distance between the two members of the last pair
    print("angle between the two members of the last pair: %.2f" % (2 * psi[J]))

    # with the printed value r_18 = 0.99992 the last equation is not satisfied exactly:
    u, v = S(m, 0, r[J], r[J])
    print("S_{58,0} with r_18 = 0.99992 exactly: %.3e (not 0, so r_18 has to be defined by the equation)" % (u / G))


if __name__ == "__main__":
    main()
