# Lemma 9.5 (Poisson) and Lemma 9.6 (integrating factor): direct numerical tests; end point behaviour of G
from mpmath import mp, mpf, mpc, quad, cos, sin, exp, sqrt, pi, linspace, diff, taylor, matrix
import mpmath, random
mp.dps = 30
random.seed(3)


def om_factory(m, rs):
    nu = mpf(m + 1) / m
    def om(x):
        t = 1 - x * x
        v = nu - x
        for r in rs:
            v *= r * t / (r + sqrt(1 - (1 - r * r) * x * x))
        return v
    return om, nu


def hat(om, xi, der=False):
    # Gauss-Legendre with splitting according to oscillation
    N = max(2, int(abs(xi) / 6) + 2)
    pts = [mpf(i) / N for i in range(N + 1)]
    return quad(lambda x: om(x) * cos(xi * x), pts)


# ---- Lemma 9.5: compare both sides.  The tail of the series is summed by the leading asymptotic term
def poisson_test(om, dom0, dom1, m, theta, L):
    lhs = om(mpf(0)) + 2 * sum(om(mpf(k) / m) * cos(k * theta) for k in range(1, m + 1))
    s = mpf(0)
    for l in range(-L, L + 1):
        s += hat(om, m * (theta + 2 * pi * l))
    # tail: hat omega(xi) = (om'(1) cos xi - om'(0))/xi^2 + O(xi^-3 or -4), with cos(m theta + 2 pi l m)=cos(m theta)
    c = (dom1 * cos(m * theta) - dom0)
    tail = mpmath.nsum(lambda l: 1 / (m * (theta + 2 * pi * l))**2 + 1 / (m * (theta - 2 * pi * l))**2, [L + 1, mpmath.inf])
    return lhs, 2 * m * s, 2 * m * (s + c * tail)


print("Lemma 9.5 with omega=(nu-x) prod A_j and with a generic omega with omega'(1)<>0")
for (m, rs) in [(8, [mpf('0.3'), mpf('1.7')]), (8, [mpf(1), mpf(1)]), (3, [mpf('0.5')]), (5, [mpf('0.7'), 2, mpf('0.7')])]:
    om, nu = om_factory(m, rs)
    d0 = diff(om, 0, direction=1); d1 = diff(om, 1, direction=-1)
    for th in (mpf('0.4'), mpf(pi), mpf(0) + mpf('2.2')):
        a, b, c = poisson_test(om, d0, d1, m, th, 12)
        print("  m=%d rs=%s theta=%s: LHS=%s partial sum=%s with tail=%s" % (m, [mp.nstr(r, 3) for r in rs], mp.nstr(th, 4), mp.nstr(a, 12), mp.nstr(b, 12), mp.nstr(c, 12)))
om = lambda x: (1 - x) * exp(x) * (2 + cos(3 * x))
d0 = diff(om, 0, direction=1); d1 = diff(om, 1, direction=-1)
for th in (mpf('0.4'), mpf('2.2')):
    a, b, c = poisson_test(om, d0, d1, 4, th, 12)
    print("  generic: LHS=%s partial=%s with tail=%s" % (mp.nstr(a, 12), mp.nstr(b, 12), mp.nstr(c, 12)))

print("Lemma 9.6: e^{xi^2/2lam} hat(omega) increasing, lam=sum(1+r_j)")
for (m, rs) in [(8, [mpf('0.3'), mpf('1.7')]), (8, [mpf('1e-6'), mpf('1e-6')]), (8, [mpf('1e-6'), mpf(2)]), (8, [mpf(1), mpf(1), mpf('0.01')]), (60, [2, 2, 2, 2])]:
    om, nu = om_factory(m, rs)
    lam = sum(1 + mpf(r) for r in rs)
    vals = []
    # integrate in x = sin(phi) to resolve the end point for small r
    def h(xi):
        N = max(4, int(xi / 6) + 3)
        pts = [pi / 2 * i / N for i in range(N + 1)]
        return quad(lambda p: om(sin(p)) * cos(p) * cos(xi * sin(p)), pts)
    xs = [mpf(i) / 2 for i in range(0, 61)]
    hv = [h(x) for x in xs]
    ok = all(exp(xs[i + 1]**2 / (2 * lam)) * hv[i + 1] >= exp(xs[i]**2 / (2 * lam)) * hv[i] for i in range(60))
    print("  m=%d rs=%s monotone on [0,30]: %s ; min hat = %s ; hat(0)=%s" % (m, [mp.nstr(r, 3) for r in rs], ok, mp.nstr(min(hv), 6), mp.nstr(hv[0], 6)))

print("G at the end points")
for (m, rs) in [(8, [mpf('0.3'), mpf('1.7')]), (8, [1, 1]), (8, [mpf('1e-3'), mpf('1e-3')]), (8, [2, 2, 2]), (8, [mpf('0.2')])]:
    om, nu = om_factory(m, rs)
    lam = sum(1 + mpf(r) for r in rs)
    G = lambda x: -diff(om, x) - lam * x * om(x)
    mp.dps = 40
    # one-sided evaluations: omega is analytic near [0,1] (S>0), so two-sided differentiation is legitimate
    print("  rs=%s: G(0)=%s [F(0)=%s]  G'(0)=%s  G(1)=%s  G'(1)=%s" % ([mp.nstr(r, 3) for r in rs], mp.nstr(G(mpf(0)), 8),
          mp.nstr(om(mpf(0)) / nu, 8), mp.nstr(diff(G, 0), 6), mp.nstr(G(mpf(1)), 6), mp.nstr(diff(G, 1), 8)))
    mp.dps = 30
