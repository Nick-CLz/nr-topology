"""A03_exact_identities.py -- EXACT (integer / rational) verification of the structure identities of BRIEF section 2.

Everything here is exact arithmetic on Laurent polynomials in X = e^y with integer (or Fraction) coefficients:
a Laurent polynomial is a dict {exponent: coefficient}.  No floating point anywhere in this file.

Checked for every m = 1..MMAX and every k = 0..m (MMAX = 60 by default, argv[1] overrides):
 (I1) h_k = coefficient of w^k in (X + 1/X + w + 1/w)^m                      [Fourier-coefficient description]
 (I2) h_k(0) = C(2m, m-k);  h_k(1/X) = h_k(X);  top coefficient C(m,k) at X^(m-k);  h_m = 1
 (I3) (m+k+1) h_{k+1} + k (X+1/X) h_k - (m-k+1) h_{k-1} = 0                  [three-term recurrence, 2cosh y = X+1/X]
 (I4) (X^2-1) (D^2 h_k + (m^2-k^2) h_k) - 2m (X^2+1) D h_k = 0,  D = X d/dX  [ODE h'' - 2m coth y h' + (m^2-k^2) h = 0]
 (I5) 2(m+k+1) h_{k+1} = (m-k)(X+1/X) h_k - (X-1/X) D h_k                    [ladder R+ : (m+k+1)h_{k+1} = (m-k) ch h_k - sh h_k']
      2(m-k+1) h_{k-1} = (m+k)(X+1/X) h_k - (X-1/X) D h_k                    [ladder R- ]
      2 D h_{k+1} = (m-k)(X-1/X) h_k - (X+1/X) D h_k                         [h_{k+1}' = (m-k) sh h_k - ch h_k']
      2 D h_{k-1} = (m+k)(X-1/X) h_k - (X+1/X) D h_k
 (I6) h_k = sum_b m!/((b+k)! b! (m-2b-k)!) (X+1/X)^(m-2b-k)                  [=> f_k(r) = r^m h_k(Y_H(r)) for every H]
 (I7) (1-x)^(m-k) (d^k P_m/dz^k)((1+x)/(1-x)) = (m+k)!/(2^k m!) p_k(x),  p_k(x) = sum_b C(m,b)C(m,b+k) x^b
      [Legendre-derivative / Gegenbauer / Jacobi P^{(k,k)}_{m-k} representation; exact constant]
 (I8) p_k: leading coeff C(m,k), constant coeff C(m,k), palindromic, sum of roots = m(m-k)/(k+1)
 (I9) h_k = 2^m m!/(m+k)! * sinh(y)^(m-k) * (d^k P_m/dz^k)(coth y)           [exact normalisation of the Legendre picture:
                                                                              h_k = (2 sinh y)^m m!/(m+k)! P_m^k(coth y)]
 (I10) second moment: h_k''(0)/h_k(0) = (m^2-k^2)/(2m-1)                      [small-y slope of b_k]
 (I11) Sturm count: p_k has exactly m-k distinct real zeros, all in (-inf, 0)  (exact Sturm sequence; m <= STURM_MAX)
"""
import sys, time
from fractions import Fraction as Fr
from math import comb, factorial

MMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 60
STURM_MAX = int(sys.argv[2]) if len(sys.argv) > 2 else 24


# ---------- Laurent polynomial helpers (dict exponent -> coeff) ----------
def clean(p):
    return {e: c for e, c in p.items() if c != 0}

def add(*ps):
    out = {}
    for p in ps:
        for e, c in p.items():
            out[e] = out.get(e, 0) + c
    return clean(out)

def scal(a, p):
    return clean({e: a * c for e, c in p.items()})

def mul(p, q):
    out = {}
    for e1, c1 in p.items():
        for e2, c2 in q.items():
            out[e1 + e2] = out.get(e1 + e2, 0) + c1 * c2
    return clean(out)

def D(p):                       # X d/dX  = d/dy
    return clean({e: e * c for e, c in p.items()})

def powp(p, j):
    out = {0: 1}
    for _ in range(j):
        out = mul(out, p)
    return out

CH2 = {1: 1, -1: 1}             # X + 1/X = 2 cosh y
SH2 = {1: 1, -1: -1}            # X - 1/X = 2 sinh y


def h(m, k):
    if k < 0: k = -k
    if k > m: return {}
    return {2 * b + k - m: comb(m, b) * comb(m, b + k) for b in range(m - k + 1)}


def fourier_coeffs(m):
    """coefficients of w^k, k=-m..m, in (X + 1/X + w + 1/w)^m; each a Laurent polynomial in X (dict)."""
    cur = {0: {0: 1}}           # w-exponent -> Laurent poly in X
    for _ in range(m):
        nxt = {}
        for kw, p in cur.items():
            for dk, q in ((1, {0: 1}), (-1, {0: 1}), (0, CH2)):
                t = mul(p, q)
                if kw + dk in nxt: nxt[kw + dk] = add(nxt[kw + dk], t)
                else: nxt[kw + dk] = t
        cur = nxt
    return cur


def legendre_coeffs(m):
    """P_m(z) as list of Fractions a[j] (coefficient of z^j), via (j+1) P_{j+1} = (2j+1) z P_j - j P_{j-1}."""
    P0, P1 = [Fr(1)], [Fr(0), Fr(1)]
    if m == 0: return P0
    for j in range(1, m):
        nxt = [Fr(0)] * (j + 2)
        for i, c in enumerate(P1): nxt[i + 1] += Fr(2 * j + 1, j + 1) * c
        for i, c in enumerate(P0): nxt[i] -= Fr(j, j + 1) * c
        P0, P1 = P1, nxt
    return P1

def polyder(a, k):
    for _ in range(k):
        a = [i * c for i, c in enumerate(a)][1:]
    return a


# ---------- ordinary polynomial helpers for Sturm (list of Fractions, low degree first) ----------
def ptrim(a):
    while a and a[-1] == 0: a = a[:-1]
    return a

def prem(a, b):
    a = a[:]
    while len(a) >= len(b) and a:
        f = a[-1] / b[-1]; s = len(a) - len(b)
        for i, c in enumerate(b): a[i + s] -= f * c
        a = ptrim(a[:-1]) if a[-1] == 0 else ptrim(a)
    return ptrim(a)

def sturm_count(p, lo_sign_at, hi_sign_at):
    """number of distinct real roots in (lo, hi] using sign patterns supplied by two evaluators."""
    seq = [p, ptrim([i * c for i, c in enumerate(p)][1:])]
    while seq[-1]:
        r = prem(seq[-2], seq[-1])
        if not r: break
        seq.append([-c for c in r])
    def changes(ev):
        s = [ev(q) for q in seq]; s = [v for v in s if v != 0]
        return sum(1 for i in range(len(s) - 1) if (s[i] > 0) != (s[i + 1] > 0))
    return changes(lo_sign_at) - changes(hi_sign_at), len(seq[-1]) - 1

def sign_at_minus_inf(q):
    q = ptrim(q); d = len(q) - 1
    return (1 if q[-1] > 0 else -1) * (1 if d % 2 == 0 else -1)

def sign_at_zero(q):
    q = ptrim(q)
    return 0 if q[0] == 0 else (1 if q[0] > 0 else -1)

def sign_at_plus_inf(q):
    q = ptrim(q)
    return 1 if q[-1] > 0 else -1


def main():
    t0 = time.time()
    fails = {name: 0 for name in ('I1', 'I2', 'I3', 'I4', 'I5', 'I6', 'I7', 'I8', 'I9', 'I10', 'I11')}
    count = {name: 0 for name in fails}
    def chk(name, cond):
        count[name] += 1
        if not cond:
            fails[name] += 1
    for m in range(1, MMAX + 1):
        fc = fourier_coeffs(m)
        Pm = legendre_coeffs(m)
        for k in range(0, m + 1):
            hk = h(m, k); hp = h(m, k + 1); hm_ = h(m, k - 1)
            # I1
            chk('I1', fc.get(k, {}) == hk and fc.get(-k, {}) == hk)
            # I2
            chk('I2', sum(hk.values()) == comb(2 * m, m - k))
            chk('I2', {-e: c for e, c in hk.items()} == hk)
            chk('I2', max(hk) == m - k and hk[m - k] == comb(m, k))
            if k == m: chk('I2', hk == {0: 1})
            # I3
            chk('I3', add(scal(m + k + 1, hp), scal(k, mul(CH2, hk)), scal(-(m - k + 1), hm_)) == {})
            # I4
            lhs = add(mul({2: 1, 0: -1}, add(D(D(hk)), scal(m * m - k * k, hk))), scal(-2 * m, mul({2: 1, 0: 1}, D(hk))))
            chk('I4', lhs == {})
            # I5
            chk('I5', add(scal(2 * (m + k + 1), hp), scal(-(m - k), mul(CH2, hk)), mul(SH2, D(hk))) == {})
            chk('I5', add(scal(2 * (m - k + 1), hm_), scal(-(m + k), mul(CH2, hk)), mul(SH2, D(hk))) == {})
            chk('I5', add(scal(2, D(hp)), scal(-(m - k), mul(SH2, hk)), mul(CH2, D(hk))) == {})
            chk('I5', add(scal(2, D(hm_)), scal(-(m + k), mul(SH2, hk)), mul(CH2, D(hk))) == {})
            # I6
            acc = {}
            chpow = {0: {0: 1}}
            for b in range((m - k) // 2 + 1):
                j = m - 2 * b - k
                coef = factorial(m) // (factorial(b + k) * factorial(b) * factorial(j))
                acc = add(acc, scal(coef, powp(CH2, j)))
            chk('I6', acc == hk)
            # I7: (1-x)^(m-k) Pm^(k)((1+x)/(1-x)) = (m+k)!/(2^k m!) p_k(x)
            a = polyder(Pm, k)                               # degree m-k
            N = m - k
            poly = [Fr(0)] * (N + 1)
            # sum_j a_j (1+x)^j (1-x)^(N-j)
            for j, aj in enumerate(a):
                if aj == 0: continue
                for i in range(j + 1):
                    for l in range(N - j + 1):
                        poly[i + l] += aj * comb(j, i) * comb(N - j, l) * (-1) ** l
            pk = [comb(m, b) * comb(m, b + k) for b in range(N + 1)]
            const = Fr(factorial(m + k), 2 ** k * factorial(m))
            chk('I7', all(poly[i] == const * pk[i] for i in range(N + 1)))
            # I8
            chk('I8', pk[-1] == comb(m, k) and pk[0] == comb(m, k) and pk == pk[::-1])
            if N >= 1:
                chk('I8', Fr(pk[-2], pk[-1]) == Fr(m * (m - k), k + 1))
            # I9: h_k = 2^m m!/(m+k)! sum_j a_j cosh^j sinh^(N-j)  (a_j = 0 unless N-j even)
            acc = {}
            for j, aj in enumerate(a):
                if aj == 0: continue
                term = mul(powp(CH2, j), powp(SH2, N - j))   # (2cosh)^j (2 sinh)^(N-j) = 2^N cosh^j sinh^(N-j)
                acc = add(acc, scal(aj, term))
            acc = scal(Fr(2 ** m * factorial(m), factorial(m + k) * 2 ** N), acc)
            chk('I9', acc == {e: Fr(c) for e, c in hk.items()})
            # I10
            if k < m:
                h2 = sum(e * e * c for e, c in hk.items())
                chk('I10', Fr(h2, comb(2 * m, m - k)) == Fr(m * m - k * k, 2 * m - 1))
            # I11 Sturm
            if m <= STURM_MAX and N >= 1:
                p = [Fr(c) for c in pk]
                neg, gdeg = sturm_count(p, sign_at_minus_inf, sign_at_zero)
                tot, _ = sturm_count(p, sign_at_minus_inf, sign_at_plus_inf)
                chk('I11', neg == N and tot == N and gdeg == 0)
    # ---- negative controls: deliberately wrong variants must be detected (guards against a vacuous checker) ----
    m, k = 7, 3
    hk, hp, hm_ = h(m, k), h(m, k + 1), h(m, k - 1)
    ctrl = []
    ctrl.append(add(scal(m + k + 1, hp), scal(-k, mul(CH2, hk)), scal(-(m - k + 1), hm_)) != {})          # wrong sign in recurrence
    ctrl.append(add(scal(m + k + 1, hp), scal(k, mul(CH2, hk)), scal(-(m - k), hm_)) != {})               # wrong coefficient
    ctrl.append(add(mul({2: 1, 0: -1}, add(D(D(hk)), scal(m * m - k * k, hk))), scal(-2 * (m + 1), mul({2: 1, 0: 1}, D(hk)))) != {})  # 2(m+1) coth
    ctrl.append(add(mul({2: 1, 0: -1}, add(D(D(hk)), scal(m * m + m - k * k, hk))), scal(-2 * m, mul({2: 1, 0: 1}, D(hk)))) != {})    # m(m+1)-k^2
    ctrl.append(Fr(sum(e * e * c for e, c in hk.items()), comb(2 * m, m - k)) != Fr(m * m - k * k, 2 * m))  # slope with 2m instead of 2m-1
    print("negative controls (all must be True):", ctrl)
    print(f"exact checks for m = 1..{MMAX}, all k = 0..m   (Sturm real-rootedness for m <= {STURM_MAX});  time {time.time()-t0:.1f}s")
    for name in fails:
        print(f"   {name:4s}: {count[name]:6d} checks, {fails[name]} failures")
    print("ALL EXACT IDENTITIES HOLD" if not any(fails.values()) else "SOME IDENTITY FAILED")


if __name__ == '__main__':
    main()
