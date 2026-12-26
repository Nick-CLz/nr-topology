r"""
A7-literature: is Proposition "prop:monotone"(i) of paper/proof.tex contained in
P. Hartman, Completely monotone families of solutions of n-th order linear differential equations
and infinitely divisible distributions, Ann. Scuola Norm. Sup. Pisa (4) 3 (1976), 267-287 ?

Hartman, Theorem 1.1(b) (p. 270) with order 2: if x'' + q1(t)x' - q(t,lam)x = 0 is disconjugate and
dq/dlam is completely monotone in lam, then the ratio xi(tau,lam)/xi(t,lam), t <= tau, of a principal
solution xi at the right end point is (up to a constant) the Laplace transform in lam of an infinitely
divisible law, i.e. -log(ratio) has a completely monotone derivative.  On p. 272 he applies the theory to
      [(t^2-1)x']' - [nu(nu+1) + mu^2/(t^2-1)] x = 0,   lam = mu^2,   principal solution c P_nu^{-mu}(t).

Part 1 (EXACT, sympy): t = coth y carries the paper's equation psi'' = (kappa^2 + p(p+1)/sinh^2 y) psi into
        Hartman's Legendre equation with nu = p, mu = kappa.
Part 2 (NUMERICAL, 40 digits): psi(y;kappa) = 2^p Gamma(1+kappa) P_p^{-kappa}(coth y).
Part 3 (NUMERICAL, 60 digits): signs of the first derivatives in lam of log(psi(y1)/psi(y2)), p not an integer.
"""
import sympy as sp
import mpmath as mp

# ---------------------------------------------------------------- Part 1
y, p, k = sp.symbols('y p kappa', positive=True)
t = sp.symbols('t', positive=True)
X = sp.Function('X')
T = sp.coth(y)
psi = X(T)
lhs = sp.diff(psi, y, 2) - (k**2 + p*(p + 1)/sp.sinh(y)**2)*psi
# write everything in t = coth y, using 1/sinh^2 y = t^2 - 1
X1, X2, X0 = sp.symbols('X1 X2 X0')
# d/dy = (1-t^2) d/dt
first = (1 - t**2)*X1
second = (1 - t**2)*((1 - t**2)*X2 - 2*t*X1)
paper = second - (k**2 + p*(p + 1)*(t**2 - 1))*X0
hartman = (t**2 - 1)*X2 + 2*t*X1 - (p*(p + 1) + k**2/(t**2 - 1))*X0
res = sp.simplify(paper - (t**2 - 1)*hartman)
print("Part 1 EXACT: paper equation - (t^2-1) * Hartman's Legendre equation =", res)
# independent confirmation of the chain rule used above, on a concrete test function
f = lambda s: s**5 - 3*s**2 + 1/s
chk = sp.diff(f(T), y, 2) - ((1 - t**2)*((1 - t**2)*sp.diff(f(t), t, 2) - 2*t*sp.diff(f(t), t))).subs(t, T)
print("              chain rule check on t^5-3t^2+1/t:", sp.simplify(chk.rewrite(sp.exp)))
assert res == 0

# ---------------------------------------------------------------- Part 2
mp.mp.dps = 40


def psi_paper(y, kap, p):
    """u(y;kappa)/sinh(y)^p with u as in the paper"""
    return mp.exp((p - kap)*y)*mp.hyp2f1(-p, kap - p, kap + 1, mp.exp(-2*y))/mp.sinh(y)**p


worst = mp.mpf(0)
cnt = 0
for p_ in [mp.mpf(1), mp.mpf('1.5'), mp.mpf(2), mp.pi, mp.mpf(7), mp.mpf('11.25')]:
    for kap in [mp.mpf(0), mp.mpf('0.3'), mp.mpf(1), mp.mpf('2.7'), mp.mpf(5)]:
        for y_ in [mp.mpf('0.2'), mp.mpf('0.9'), mp.mpf('2.5')]:
            z = mp.coth(y_)
            # P_p^{-kappa}(z), z > 1, from its definition by 2F1 (DLMF 14.3.6 with mu = -kappa)
            P = ((z - 1)/(z + 1))**(kap/2)*mp.hyp2f1(p_ + 1, -p_, 1 + kap, (1 - z)/2)/mp.gamma(1 + kap)
            a = psi_paper(y_, kap, p_)
            b = 2**p_*mp.gamma(1 + kap)*P
            worst = max(worst, abs(a/b - 1))
            cnt += 1
print(f"Part 2 NUMERICAL: psi = 2^p Gamma(1+kappa) P_p^(-kappa)(coth y): {cnt} points, max relative error {mp.nstr(worst, 3)}")
assert worst < mp.mpf(10)**(-30)

# ---------------------------------------------------------------- Part 3
mp.mp.dps = 60
bad = 0
tot = 0
smallest = mp.inf
for p_ in [mp.mpf('1.5'), mp.pi, mp.mpf('6.4')]:
    for (y1, y2) in [(mp.mpf('0.8'), mp.mpf('0.3')), (mp.mpf(2), mp.mpf('0.5'))]:
        for lam in [mp.mpf('0.7'), mp.mpf(3), mp.mpf(12)]:
            S = lambda l: -mp.log(psi_paper(y1, mp.sqrt(l), p_)/psi_paper(y2, mp.sqrt(l), p_))
            tay = mp.taylor(S, lam, 7)
            for j in range(1, 8):
                val = (-1)**(j - 1)*tay[j]
                tot += 1
                smallest = min(smallest, val*lam**j)
                if val <= 0:
                    bad += 1
print(f"Part 3 NUMERICAL: (-1)^(j-1) d^j/dlam^j [-log ratio] > 0, j=1..7: {tot} values, {bad} failures, "
      f"smallest scaled value {mp.nstr(smallest, 3)}")
assert bad == 0
print("ALL PASS")
