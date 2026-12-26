#!/usr/bin/env python3
r"""A7-literature-recheck, script 7.   EXACT.   Is the Fourier system of paper/proof.tex (lem:fourier, eq:Ek) new for p = n-1?

Three expressions are compared in exact rational arithmetic, m = n-1, 1 <= k <= m, r > 0, w = e^Y:

 (a) direct:   (-1)^k times the coefficient of e^{-ik t} in (H+1+r^2 - r(e^{it}+e^{-it}))^m   (Laurent polynomial, expanded);
 (b) paper:    f_k(r) = r^m h_k(Y),  h_k(y) = sum_b C(m,b) C(m,b+k) e^{(m-k-2b)y},  cosh Y = (H+1+r^2)/(2r);
 (c) Bosuwan 2020, Theorem 2.3, (2.1)-(2.2):
               B_k |x|^k with B_k = sum_q C(m,q) C(m,k+q) (2r)^{2q} (r^2+1+H+sqrt(((r-1)^2+H)((r+1)^2+H)))^{m-2q-k},
               claimed to be 2^{m-k} f_k(r);
 (d) H = 0, Bosuwan-Ruengrot 2017, Theorem 1, (3):
               sum_q C(m,q) C(m,k+q) r^{2m-2k-2q} r^k,  claimed to be f_k(r).

By hand: ((r-1)^2+H)((r+1)^2+H) = (r^2+1+H)^2-4r^2 = (2r sinh Y)^2, so the bracket in (c) is 2r e^Y and
B_k = (2r)^{m-k} h_k(Y).  For rational r, w > 1 with H = r(w+1/w)-1-r^2 everything is rational.
"""
from fractions import Fraction as Fr
from math import comb


def direct(m, k, r, H):
    A = H + 1 + r * r
    poly = {0: Fr(1)}
    for _ in range(m):
        new = {}
        for e, c in poly.items():
            for d, f in ((0, A), (1, -r), (-1, -r)):
                new[e + d] = new.get(e + d, 0) + c * f
        poly = new
    return (-1) ** k * poly.get(-k, Fr(0))


def h(m, k, w):
    return sum(comb(m, b) * comb(m, b + k) * w ** (m - k - 2 * b) for b in range(m - k + 1))


def bosuwan(m, k, r, H, root):
    assert root >= 0 and root ** 2 == ((r - 1) ** 2 + H) * ((r + 1) ** 2 + H)
    return sum(comb(m, q) * comb(m, k + q) * (2 * r) ** (2 * q) * (r * r + 1 + H + root) ** (m - 2 * q - k)
               for q in range(m - k + 1)) * r ** k


def ruengrot(m, k, r):
    return sum(comb(m, q) * comb(m, k + q) * r ** (2 * m - 2 * k - 2 * q) for q in range(m - k + 1)) * r ** k


def main():
    n1 = n2 = bad = control = 0
    rs = [Fr(1, 7), Fr(1, 2), Fr(9, 10), Fr(1), Fr(5, 4), Fr(3), Fr(23, 3)]
    ws = [Fr(11, 10), Fr(3, 2), Fr(2), Fr(17, 3), Fr(12)]
    for m in range(1, 13):
        for k in range(1, m + 1):
            for r in rs:
                for w in ws:
                    H = r * (w + 1 / w) - 1 - r * r
                    if H < 0:
                        continue
                    a = direct(m, k, r, H)
                    b = r ** m * h(m, k, w)
                    c = bosuwan(m, k, r, H, r * (w - 1 / w))
                    n1 += 1
                    bad += (a != b) + (c != 2 ** (m - k) * a)
                    control += (c != a) if m > k else 0
                a = direct(m, k, r, Fr(0))
                w = max(r, 1 / r)                                    # H = 0: e^Y = max(r, 1/r)
                n2 += 1
                bad += (a != r ** m * h(m, k, w)) + (a != ruengrot(m, k, r))
    print(f"shift H >= 0: {n1} cases (n <= 13), H = 0: {n2} cases, failures: {bad}")
    print(f"[control] without the factor 2^(m-k) the comparison fails in {control} cases (must be > 0)")
    ok = bad == 0 and control > 0 and n1 > 200
    print("RESULT:", "PASS - for p = n-1 the system E_1 = ... = E_{n-1} = 0 is Theorem 1 of Bosuwan-Ruengrot (H = 0) and Theorem 2.3 of "
          "Bosuwan 2020 (H >= 0)" if ok else "FAIL")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
