r"""
A7-literature: the continuous analogue of the cosine sums T_N^lambda, written with classical functions
(used as a search term for question 4: "is the inequality known?").

By hand (integration by parts), for lambda > 0, x > 0 and nu = lambda + 1/2:

  I(x) := int_0^1 (1-t)^lambda (1+t)^(lambda-1) cos(xt) dt
        = sqrt(pi) Gamma(lambda) / (2 (x/2)^(lambda-1/2)) * [ J_{nu-1}(x) + H_nu(x) - (x/2)^(nu-1)/(sqrt(pi) Gamma(nu+1/2)) ]

with the Bessel function J and the Struve function H.  So "I >= 0 for lambda >= 1" is the inequality

        J_{nu-1}(x) + H_nu(x) >= (x/2)^(nu-1) / (sqrt(pi) Gamma(nu+1/2)),     nu >= 3/2, x > 0,

and T_N^lambda(x/N) * Gamma(lambda+1) Gamma(lambda) / (2 N^(2 lambda)) -> I(x) as N -> infinity.

Part 1 (NUMERICAL, 30 digits): the identity.
Part 2 (NUMERICAL): the limit relation.
Part 3 (NUMERICAL, 30 digits): minimum of I on a grid for lambda >= 1, and a negative value for lambda < 1.
"""
import mpmath as mp

mp.mp.dps = 30


def I_quad(lam, x):
    pts = [0] + [mp.mpf(j)/8 for j in range(1, 8)] + [1]
    return mp.quad(lambda t: (1 - t)**lam*(1 + t)**(lam - 1)*mp.cos(x*t), pts)


def I_closed(lam, x):
    nu = lam + mp.mpf(1)/2
    br = mp.besselj(nu - 1, x) + mp.struveh(nu, x) - (x/2)**(nu - 1)/(mp.sqrt(mp.pi)*mp.gamma(nu + mp.mpf(1)/2))
    return mp.sqrt(mp.pi)*mp.gamma(lam)/(2*(x/2)**(lam - mp.mpf(1)/2))*br


worst = 0
cnt = 0
for lam in [mp.mpf(1), mp.mpf('1.5'), mp.mpf(2), mp.mpf('2.7'), mp.mpf(4)]:
    for x in [mp.mpf('0.7'), mp.mpf(3), mp.mpf(10), mp.mpf(25)]:
        a, b = I_quad(lam, x), I_closed(lam, x)
        worst = max(worst, abs(a - b))
        cnt += 1
print(f"Part 1 NUMERICAL: integral = Bessel/Struve form, {cnt} points, max abs error {mp.nstr(worst, 3)}")
assert worst < mp.mpf(10)**(-15)


def T(N, lam, th):
    s = mp.mpf(0)
    for k in range(-N, N + 1):
        a = abs(k)
        s += mp.rf(lam + 1, N - a)/mp.factorial(N - a)*mp.rf(lam, N + a)/mp.factorial(N + a)*mp.cos(k*th)
    return s


print("Part 2 NUMERICAL: scaled T_N(x/N) against I(x), x = 5")
for lam in [mp.mpf('1.5'), mp.mpf(3)]:
    x = mp.mpf(5)
    row = [T(N, lam, x/N)*mp.gamma(lam + 1)*mp.gamma(lam)/(2*mp.mpf(N)**(2*lam)) for N in (50, 200, 800)]
    print("   lambda =", mp.nstr(lam, 4), " N=50,200,800:", [mp.nstr(r, 8) for r in row], " I =", mp.nstr(I_closed(lam, x), 8))

print("Part 3 NUMERICAL: min over x in (0,60], step 0.05, of I(x)")
for lam in [mp.mpf('0.9'), mp.mpf(1), mp.mpf('1.2'), mp.mpf('1.5'), mp.mpf(2), mp.mpf('2.5'), mp.mpf(4)]:
    vals = [(I_closed(lam, mp.mpf(j)/20), mp.mpf(j)/20) for j in range(1, 1201)]
    m = min(vals)
    print("   lambda =", mp.nstr(lam, 4), " min I =", mp.nstr(m[0], 5), " at x =", mp.nstr(m[1], 5))
    if lam >= 1:
        assert m[0] > -mp.mpf(10)**(-20)
    else:
        assert m[0] < 0
print("ALL PASS")
