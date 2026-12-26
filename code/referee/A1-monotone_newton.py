# Referee A1-monotone: signs of the Newton coefficients a_j = (-1)^j phi[nu_0,...,nu_j], nu_i = (m-i)^2, phi(k^2) = cosh(L_k) - 1
# (Step 2 of notes/PROOF-all-n.md).   Independent code.
# Usage: python3 A1-monotone_newton.py exact n1,n2,...      EXACT: e^{y1}, e^{y2} rational, so R_k = h_k(y1)/h_k(y2) and
#                                                           phi(k^2) = (R_k-1)^2/(2 R_k) are rational; Fractions, no rounding at all
#        python3 A1-monotone_newton.py encl  n1,n2,...      RIGOROUS ENCLOSURE for larger n: phi rounded to P digits, exact weights,
#                                                           error <= 10^-P * sum |weights|; integers only
#        python3 A1-monotone_newton.py mp    n1,n2,... dps  NUMERICAL for irrational e^y, at dps and at dps+200 digits (both must agree)
#                                                           (exact: n <= 60 stays under a minute; use encl beyond that)
#        python3 A1-monotone_newton.py noise                NUMERICAL: shows that 50 digits are NOT enough (n = 40, 60)
#        python3 A1-monotone_newton.py control              NEGATIVE CONTROLS (exact): the same test must fail for wrong inputs
# Also checked in 'exact': L_m = 0, 0 <= L_{k+1} <= L_k, and L_0 < mD (as the exact inequality h_0(y1)/h_0(y2) < (e^{y1}/e^{y2})^m).
import sys, time
from fractions import Fraction as Fr
from math import comb
from mpmath import mp, mpf

t0 = time.time()
mode = sys.argv[1]


def H(m, k, p, q):
    """(pq)^{m-k} h_k(log(p/q)) as an integer: sum_b C(m,b)C(m,b+k) p^{2b} q^{2(m-k-b)}"""
    return sum(comb(m, b) * comb(m, b + k) * p**(2 * b) * q**(2 * (m - k - b)) for b in range(m - k + 1))


def ratios(m, X1, X2):
    out = []
    for k in range(m + 1):
        num = H(m, k, X1.numerator, X1.denominator) * (X2.numerator * X2.denominator)**(m - k)
        den = H(m, k, X2.numerator, X2.denominator) * (X1.numerator * X1.denominator)**(m - k)
        out.append(Fr(num, den))
    return out


PAIRS = [(Fr(2), Fr(1)), (Fr(1001, 1000), Fr(1)), (Fr(6, 5), Fr(1)), (Fr(3, 2), Fr(7, 5)), (Fr(3), Fr(2)), (Fr(21, 20), Fr(26, 25)),
         (Fr(20), Fr(1)), (Fr(9), Fr(8)), (Fr(40), Fr(3)), (Fr(301), Fr(300)), (Fr(1000), Fr(999)),
         (Fr(1000001, 1000000), Fr(1)), (Fr(10**6), Fr(1)), (Fr(10**6 + 1), Fr(10**6)), (Fr(5, 2), Fr(249, 100))]


def prelim(m, X1, X2, R):
    assert R[m] == 1
    assert all(R[k] > R[k + 1] >= 1 for k in range(m))        # L_k strictly decreasing in k, >= 0
    assert R[0] < (X1 / X2)**m                                  # L_0 < mD strictly


if mode == 'exact':
    tot = 0
    mn = None
    for n in [int(v) for v in sys.argv[2].split(',')]:
        m = n - 1
        for (X1, X2) in PAIRS:
            R = ratios(m, X1, X2)
            prelim(m, X1, X2, R)
            phi = [(r - 1)**2 / (2 * r) for r in R]
            nodes = [(m - i)**2 for i in range(m + 1)]
            tab = [phi[m - i] for i in range(m + 1)]
            assert tab[0] == 0
            for j in range(1, m + 1):
                tab = [(tab[i + 1] - tab[i]) / (nodes[i + j] - nodes[i]) for i in range(len(tab) - 1)]
                a = tab[0] if j % 2 == 0 else -tab[0]
                assert a > 0, (n, X1, X2, j)
                tot += 1
                r = a * m**(2 * j) / phi[0]
                if mn is None or r < mn[0]:
                    mn = (r, n, str(X1), str(X2), j)
    print("EXACT: %d Newton coefficients a_j (1 <= j <= m, node nu_m = 0 included), n in %s, %d rational pairs: all > 0; L_0 < mD and"
          " monotonicity of L_k exact; smallest a_j m^(2j)/phi(0) = %s at %s; time %.1f s" % (tot, sys.argv[2], len(PAIRS), mp.nstr(mpf(mn[0].numerator) / mn[0].denominator, 4), mn[1:], time.time() - t0))

if mode == 'encl':
    tot = 0
    for n in [int(v) for v in sys.argv[2].split(',')]:
        m = n - 1
        # exact weights w[j][i] = 1/prod_{l != i, l <= j}(nu_i - nu_l), kept as integers over a common denominator per (i,j)
        nodes = [(m - i)**2 for i in range(m + 1)]
        P = 24 * m + 400
        TEN = 10**P
        for (X1, X2) in PAIRS:
            R = ratios(m, X1, X2)
            prelim(m, X1, X2, R)
            ph = []
            for i in range(m + 1):
                r = R[m - i]
                v = (r - 1)**2 / (2 * r)
                ph.append(v.numerator * TEN // v.denominator)      # floor: phi*TEN in [ph, ph+1)
            den = [1] * (m + 1)
            for j in range(m + 1):
                if j:
                    pr = 1
                    for l in range(j):
                        den[l] *= nodes[l] - nodes[j]
                        pr *= nodes[j] - nodes[l]
                    den[j] = pr
                if j == 0:
                    continue
                lo = hi = 0
                S = 10**(4 * m + 60)      # extra scaling of the weights
                for i in range(j + 1):
                    # weight 1/den[i]; term in [ph, ph+1)*S/den[i]
                    d = den[i]
                    a_, b_ = ph[i] * S, (ph[i] + 1) * S
                    if d < 0:
                        a_, b_, d = -b_, -a_, -d
                    lo += a_ // d
                    hi += -((-b_) // d)
                if j % 2:
                    lo, hi = -hi, -lo
                assert lo > 0, (n, X1, X2, j, "enclosure does not decide or wrong sign", lo > 0, hi > 0)
                tot += 1
    print("RIGOROUS ENCLOSURE: %d Newton coefficients, n in %s, %d rational pairs: lower bound > 0 for all; time %.1f s" % (tot, sys.argv[2], len(PAIRS), time.time() - t0))


def logh(m, y):
    x = mp.exp(-2 * y)
    out = []
    pw = [mpf(1)]
    for b in range(m):
        pw.append(pw[-1] * x)
    for k in range(m + 1):
        s = mpf(0)
        for b in range(m - k + 1):
            s += comb(m, b) * comb(m, b + k) * pw[b]
        out.append(mp.log(s) + (m - k) * y)
    return out


def newton_mp(m, y1, y2):
    L = [p - q for p, q in zip(logh(m, y1), logh(m, y2))]
    phi = [2 * mp.sinh(v / 2)**2 for v in L]
    phi[m] = mpf(0)
    nodes = [(m - i)**2 for i in range(m + 1)]
    tab = [phi[m - i] for i in range(m + 1)]
    out = []
    for j in range(1, m + 1):
        tab = [(tab[i + 1] - tab[i]) / (nodes[i + j] - nodes[i]) for i in range(len(tab) - 1)]
        out.append((-1)**j * tab[0] * mpf(m)**(2 * j) / phi[0])
    return out


YP = [('0', '1e-6'), ('0', '0.05'), ('0', '0.7'), ('0', '9'), ('0.013', '0.0002'), ('0.1', '0.37'), ('0.31', '0.02'), ('0.8', '1.7'), ('1.3', '0.004'), ('2.2', '0.6'),
      ('3.7', '0.05'), ('5', '5'), ('6.5', '0.1'), ('11', '0.001'), ('14', '3')]

if mode == 'mp':
    dps = int(sys.argv[3])
    tot = neg = 0
    mn = None
    dis = mpf(0)
    for n in [int(v) for v in sys.argv[2].split(',')]:
        m = n - 1
        for (y2, d) in YP:
            res = []
            for prec in (dps, dps + 200):
                mp.dps = prec
                res.append(newton_mp(m, mpf(y2) + mpf(d), mpf(y2)))
            for j, (u, v) in enumerate(zip(*res), 1):
                tot += 1
                if v <= 0 or u <= 0:
                    neg += 1
                    print("  NONPOSITIVE", n, y2, d, j, mp.nstr(u, 5), mp.nstr(v, 5))
                dis = max(dis, abs(u / v - 1))
                if mn is None or v < mn[0]:
                    mn = (v, n, y2, d, j)
    print("NUMERICAL: %d Newton coefficients, n in %s, %d pairs with irrational e^y, %d and %d digits: nonpositive %d; largest relative disagreement %s;"
          " smallest a_j m^(2j)/phi(0) = %s at %s; time %.1f s" % (tot, sys.argv[2], len(YP), dps, dps + 200, neg, mp.nstr(dis, 3), mp.nstr(mn[0], 5), mn[1:], time.time() - t0))

if mode == 'noise':
    for n in (20, 40, 60):
        for prec in (50, 100, 200, 400, 800):
            neg = tot = 0
            for (y2, d) in YP:
                mp.dps = prec
                c = newton_mp(n - 1, mpf(y2) + mpf(d), mpf(y2))
                neg += sum(1 for v in c if v <= 0)
                tot += len(c)
            print("noise: n=%d, %4d digits: %4d of %d coefficients come out <= 0" % (n, prec, neg, tot))

if mode == 'control':
    # the sign test must be able to fail: (i) log h_k(0) for the SINGLE y = 0 (the literal title of Step 1; 60 digits), (ii) nodes k instead of k^2,
    # (iii) phi replaced by 1 - 1/cosh L (derivatives of the outer function change sign), (iv) one value perturbed by 1e-9 relative
    def signs(phi, nodes):
        m = len(phi) - 1
        tab = [phi[m - i] for i in range(m + 1)]
        nd = [nodes[m - i] for i in range(m + 1)]
        bad = []
        for j in range(1, m + 1):
            tab = [(tab[i + 1] - tab[i]) / (nd[i + j] - nd[i]) for i in range(len(tab) - 1)]
            if (tab[0] if j % 2 == 0 else -tab[0]) < 0:
                bad.append(j)
        return bad
    for m in (6, 12, 24):
        sq = [k * k for k in range(m + 1)]
        good = {}
        for (X1, X2) in ((Fr(2), Fr(1)), (Fr(6, 5), Fr(1))):
            R = ratios(m, X1, X2)
            base = [(r - 1)**2 / (2 * r) for r in R]
            assert signs(base, sq) == []
            Rb = [Fr(comb(2 * m, m - k)) for k in range(m + 1)]
            mp.dps = 60
            c1 = signs([mp.log(int(r)) for r in Rb], sq)
            c2 = signs(base, list(range(m + 1)))
            c3 = signs([1 - 2 / (r + 1 / r) for r in R], sq)
            pert = base[:]
            pert[m // 2] *= 1 + Fr(1, 10**9)
            c4 = signs(pert, sq)
            print("control m=%2d e^y=(%s,%s): wrong signs at j = (i) %s (ii) %s (iii) %s (iv) %s" % (m, X1, X2, c1[:4], c2[:4], c3[:4], c4[:4]))
