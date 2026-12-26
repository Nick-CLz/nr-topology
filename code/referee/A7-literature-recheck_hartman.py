#!/usr/bin/env python3
"""A7-literature-recheck, script 5.   Issue 3: is Proposition prop:monotone(i) (up to strictness) Theorem 3.1 and formula (3.15) of
P. Hartman, Math. Ann. 241 (1979), 257-281, and is the equation the Legendre equation on p. 272 of
P. Hartman, Ann. Scuola Norm. Sup. Pisa Cl. Sci. (4) 3 (1976), 267-287?   (Both papers read in the original.)

SYMBOLIC : t = coth y carries psi'' = (kappa^2 + p(p+1)/sinh^2 y) psi into [(t^2-1)x']' - [p(p+1) + kappa^2/(t^2-1)] x = 0;
           u = psi sinh^p y satisfies u'' - 2p coth(y) u' + (p^2-kappa^2) u = 0;
           hypotheses of Theorem 3.1 with lambda = kappa^2 = nu: q = nu + p(p+1)/sinh^2 y, dq/dnu = 1.
NUMERICAL: psi(y;kappa) = u/sinh^p y = 2^p Gamma(1+kappa) P_p^{-kappa}(coth y), from
           P_p^{-kappa}(t) = ((t-1)/(t+1))^{kappa/2} 2F1(-p,p+1;1+kappa;(1-t)/2)/Gamma(1+kappa);
           psi e^{kappa y} -> 2^p (principal solution at infinity);
           signs (-1)^j d^j/dnu^j log(psi(tau)/psi(t)) >= 0, t < tau, j = 1..12: this is (3.15)
           (power series arithmetic in nu, 120 digits, no numerical differentiation);
           finite-difference form (3.5): (-1)^j Delta^j r >= 0 at equidistant nu, r = psi'/psi;
           strictness argument: sqrt(nu) <= Q <= sqrt(nu + p(p+1)/sinh^2 y).
"""
import random
import mpmath as mp
import sympy as sp

# ------------------------------------------------------------------ symbolic
y, p, ka, T = sp.symbols("y p kappa T", positive=True)
X = sp.Function("X")
# psi(y) = X(t), t = coth y, dt/dy = -(t^2-1):   psi'' = (t^2-1) d/dt[ (t^2-1) X'(t) ],  1/sinh^2 y = t^2-1
psi2 = (T ** 2 - 1) * sp.diff((T ** 2 - 1) * sp.diff(X(T), T), T)
legendre = sp.diff((T ** 2 - 1) * sp.diff(X(T), T), T) - (p * (p + 1) + ka ** 2 / (T ** 2 - 1)) * X(T)
ode = psi2 - (ka ** 2 + p * (p + 1) * (T ** 2 - 1)) * X(T)
s1 = sp.simplify(ode - (T ** 2 - 1) * legendre) == 0
s1b = sp.simplify((sp.diff(sp.coth(y), y) + (sp.coth(y) ** 2 - 1)).rewrite(sp.exp)) == 0
s1c = sp.simplify((sp.coth(y) ** 2 - 1 - 1 / sp.sinh(y) ** 2).rewrite(sp.exp)) == 0
psi = sp.Function("psi")
u = psi(y) * sp.sinh(y) ** p
expr = sp.diff(u, y, 2) - 2 * p * sp.cosh(y) / sp.sinh(y) * sp.diff(u, y) + (p ** 2 - ka ** 2) * u
expr = expr.subs(sp.diff(psi(y), y, 2), (ka ** 2 + p * (p + 1) / sp.sinh(y) ** 2) * psi(y))
s2 = sp.simplify(sp.simplify(expr / sp.sinh(y) ** p).rewrite(sp.exp)) == 0
nu = sp.symbols("nu", nonnegative=True)
q = nu + p * (p + 1) / sp.sinh(y) ** 2
s3 = sp.diff(q, nu) == 1 and sp.diff(q, nu, 2) == 0
print("[symbolic] t = coth y gives Hartman's Legendre equation:", s1 and s1b and s1c, "| u-equation (lem:ode):", s2,
      "| dq/dnu = 1, higher derivatives 0:", s3, flush=True)

# ------------------------------------------------------------------ numerical
random.seed(5)


def F21(a, b, c, z):
    s = t = mp.mpf(1)
    i = 0
    eps = mp.mpf(10) ** (-mp.mp.dps - 5)
    while True:
        t = t * (a + i) * (b + i) / ((c + i) * (i + 1)) * z
        s += t
        i += 1
        if t == 0 or (abs(t) < eps * abs(s) and i > abs(a) + abs(b) + 2):
            return s


def psi_n(P, k, Y):
    return mp.exp((P - k) * Y) * F21(-P, k - P, k + 1, mp.exp(-2 * Y)) / mp.sinh(Y) ** P


mp.mp.dps = 50
dev = mp.mpf(0)
num = 0
for _ in range(80):
    P = mp.mpf(random.choice([1, 1.5, 2, 3.25, 5, 7.7]))
    k = mp.mpf(random.choice([0, .5, 1, 1.7, 2, 3, 6.1]))
    Y = mp.mpf(random.choice([.6, .8, 1, 2.2]))                          # |(1-t)/2| < 1 needs coth y < 3, y > 0.347
    t = mp.coth(Y)
    leg = ((t - 1) / (t + 1)) ** (k / 2) * F21(-P, P + 1, 1 + k, (1 - t) / 2)   # Gamma(1+kappa) P_p^{-kappa}(t)
    dev = max(dev, abs(2 ** P * leg / psi_n(P, k, Y) - 1))
    num += 1
print(f"[numerical] psi = 2^p Gamma(1+kappa) P_p^(-kappa)(coth y), {num} parameter sets, 50 digits: largest relative error", mp.nstr(dev, 3),
      flush=True)
asym = max(abs(psi_n(mp.mpf(P), mp.mpf(k), mp.mpf(40)) * mp.exp(k * mp.mpf(40)) / mp.mpf(2) ** P - 1)
           for P in (1, 2.5, 6) for k in (0, .4, 1, 3))
print("[numerical] psi e^{kappa y}/2^p - 1 at y = 40 :", mp.nstr(asym, 3), "(so int^oo psi^{-2} = oo, also for kappa = 0)", flush=True)

J = 12


def smul(A, B):
    return [mp.fsum(A[i] * B[j - i] for i in range(j + 1)) for j in range(J + 1)]


def sdiv(A, B):
    C = []
    for j in range(J + 1):
        C.append((A[j] - mp.fsum(C[i] * B[j - i] for i in range(j))) / B[0])
    return C


def ssqrt(A):
    C = [mp.sqrt(A[0])]
    for j in range(1, J + 1):
        C.append((A[j] - mp.fsum(C[i] * C[j - i] for i in range(1, j))) / (2 * C[0]))
    return C


def slog(A):
    C = [mp.log(A[0])]
    for j in range(1, J + 1):
        C.append((A[j] - mp.fsum(i * C[i] * A[j - i] for i in range(1, j)) / j) / A[0])
    return C


def shift(A, v):
    return [A[0] + v] + A[1:]


def logpsi_series(P, nu0, Y):
    """Taylor coefficients in v of log psi(Y; sqrt(nu0+v))."""
    K = ssqrt([nu0, mp.mpf(1)] + [mp.mpf(0)] * (J - 1))
    z = mp.exp(-2 * Y)
    tt = [mp.mpf(1)] + [mp.mpf(0)] * J
    S = list(tt)
    i = 0
    eps = mp.mpf(10) ** (-mp.mp.dps)
    while True:
        tt = sdiv(smul(tt, shift(K, i - P)), shift(K, i + 1))
        fac = (i - P) / mp.mpf(i + 1) * z
        tt = [w * fac for w in tt]
        S = [a + b for a, b in zip(S, tt)]
        i += 1
        if i > 2 * P + 5 and max(abs(w) for w in tt) < eps:
            break
    lg = slog(S)
    out = [lg[j] - Y * K[j] for j in range(J + 1)]
    out[0] += P * Y - P * mp.log(mp.sinh(Y))
    return out


mp.mp.dps = 120
neg = tot = 0
least = mp.inf
for P in (1, 1.5, 2, 4.3, 9):
    for (t1, t2) in [(.3, .5), (.5, 2), (1, 1.05)]:                      # t < tau
        for nu0 in (mp.mpf("0.05"), mp.mpf(1), mp.mpf("7.3"), mp.mpf(81)):
            A = logpsi_series(mp.mpf(P), nu0, mp.mpf(t2))
            B = logpsi_series(mp.mpf(P), nu0, mp.mpf(t1))
            for j in range(1, J + 1):
                val = (-1) ** j * (A[j] - B[j])
                neg += val <= 0
                least = min(least, val * nu0 ** j)
                tot += 1
print(f"[numerical] (3.15): (-1)^j d^j/dnu^j log(psi(tau)/psi(t)) > 0, j = 1..{J}, 120 digits: {tot} numbers, not positive: {neg}; "
      f"smallest scaled value {mp.nstr(least, 4)}", flush=True)

mp.mp.dps = 60


def r_log(P, v, Y):                                    # r = psi'/psi = b - p coth y
    k = mp.sqrt(v)
    z = mp.exp(-2 * Y)
    dF = P * (P - k) / (k + 1) * F21(1 - P, k + 1 - P, k + 2, z)
    return (P - k) - 2 * z * dF / F21(-P, k - P, k + 1, z) - P * mp.coth(Y)


bad = cnt = 0
for P in (1, 2.5, 6):
    for Y in (.25, 1):
        for h1, de in ((0, 1), (0, 16), (mp.mpf("0.3"), mp.mpf("0.7"))):
            vals = [r_log(mp.mpf(P), mp.mpf(h1) + i * de, mp.mpf(Y)) for i in range(11)]
            for order in range(1, 11):
                vals = [vals[i + 1] - vals[i] for i in range(len(vals) - 1)]
                bad += sum((-1) ** order * v < 0 for v in vals)
                cnt += len(vals)
print(f"[numerical] (3.5): (-1)^m Delta^m r >= 0 at equidistant nu >= 0 (nu = 0 included), m <= 10, 60 digits: {cnt} differences, "
      f"violations {bad}", flush=True)

mp.mp.dps = 40
viol = 0
for _ in range(400):
    P = mp.mpf(random.choice([1, 1.3, 2, 5, 11.5]))
    v = mp.mpf(random.choice([0, .01, 1, 5, 40, 300]))
    Y = mp.mpf(random.choice([.1, .3, 1, 2.5]))
    Q = -r_log(P, v, Y)
    viol += not (mp.sqrt(v) - mp.mpf(10) ** -30 <= Q <= mp.sqrt(v + P * (P + 1) / mp.sinh(Y) ** 2) + mp.mpf(10) ** -30)
print("[numerical] sqrt(nu) <= Q <= sqrt(nu + p(p+1)/sinh^2 y): violations", viol, "of 400", flush=True)

ok = s1 and s1b and s1c and s2 and s3 and dev < mp.mpf(10) ** -40 and asym < mp.mpf(10) ** -30 and neg == 0 and bad == 0 and viol == 0
print("RESULT:", "PASS - prop:monotone(i) with >= is Hartman's Theorem 3.1 / (3.15) for this Legendre equation" if ok else "FAIL")
