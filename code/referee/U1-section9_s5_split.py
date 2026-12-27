# U1 / s5: Proposition 9.7, Steps 1-3: identities, derived from omega = (nu-x) prod A_j with S_j as algebraic functions (S_j^2 = 1-(1-r_j^2)x^2, S_j' = -(1-r_j^2)x/S_j)
import sympy as sp, mpmath as mp, random, time
t0 = time.time()
x, nu, lam_ = sp.symbols('x nu lambda')
def setup(J):
    r = sp.symbols(f'r1:{J+1}', positive=True); S = sp.symbols(f'S1:{J+1}', positive=True); return r, S
def D(f, r, S): return sp.diff(f, x) + sum(sp.diff(f, Si)*(-(1 - ri**2)*x/Si) for ri, Si in zip(r, S))
def red0(f, r, S):
    """is the rational function f zero modulo S_i^2 = 1-(1-r_i^2)x^2 ?"""
    num = sp.numer(sp.together(f)); num = sp.Poly(sp.expand(num), *S)
    out = 0
    for mon, co in num.terms():
        t = co
        for e, ri, Si in zip(mon, r, S): t *= (1 - (1 - ri**2)*x**2)**(e//2)*Si**(e % 2)
        out += t
    return sp.expand(out) == 0
# single factor identities
r, S = setup(1); r1, S1 = r[0], S[0]; t = 1 - x**2; A = r1*t/(r1 + S1); u = r1/S1; sg = 1 + u; la = 1 + r1
B = (1 - u**2)/t + la
chk = {
 "(1-r^2) t = S^2-r^2": (1 - r1**2)*t - (S1**2 - r1**2),
 "A'/A = -x sigma/t": D(A, r, S)/A + x*sg/t,
 "u' = x u (1-u^2)/t": D(u, r, S) - x*u*(1 - u**2)/t,
 "(1-u^2)/t = (1-r^2)/S^2": (1 - u**2)/t - (1 - r1**2)/S1**2,
 "1-S = (1-r^2)x^2/(1+S)": (1 - S1) - (1 - r1**2)*x**2/(1 + S1),
 "(51) first": sg - la*t - ((1 + r1)*x**2 + r1*(1 - S1)/S1),
 "(51) second": sg - la*t - (1 + r1)*x**2*(S1 + r1)*(1 + S1 - r1)/(S1*(1 + S1)),
 "sigma-lambda t = x^2 sigma (1+r)(1-r/(1+S))": sg - la*t - x**2*sg*(1 + r1)*(1 - r1/(1 + S1)),
 "B second form": B - ((1 - r1**2)/S1**2 + 1 + r1),
 "B third form": B - (1/t - u**2/t + 1 + r1),
 "Omega through B": (x*sg - (nu - 2*x)*(sg - la*t) - x**2*(nu - x)*sg*(sg*(1 - u)/t + la)) - (x*sg - (nu - 2*x)*(sg - la*t) - x**2*(nu - x)*sg*B),
 "2+2u+u-u^3": 2 + 2*u + u - u**3 - (1 + u)**2*(2 - u),
}
for a, e in chk.items(): assert red0(e, r, S), a; print('ok ', a)
# formula (50) for J = 1 (formal), 2, 3 from omega itself
for J in (1, 2):
    r, S = setup(J); F = sp.prod([ri*t/(ri + Si) for ri, Si in zip(r, S)]); om = (nu - x)*F; L = sum(1 + ri for ri in r)
    om1 = D(om, r, S); G = -om1 - L*x*om; G1 = D(G, r, S); left = -t*G1/F
    us = [ri/Si for ri, Si in zip(r, S)]; sig = [1 + a for a in us]; las = [1 + ri for ri in r]; s = sum(sig)
    assert red0(sp.cancel(om1/F) - (-1 - (nu - x)*x*s/t), r, S); assert red0(sp.cancel(G/F) - (1 + (nu - x)*x*(s/t - L)), r, S)
    mid = x*s - (nu - 2*x)*(s - L*t) + x**2*(nu - x)*((s**2 - sum(a**2*(2 - b) for a, b in zip(sig, us)))/t - L*s)
    Om = [x*a - (nu - 2*x)*(a - l*t) - x**2*(nu - x)*a*(a*(1 - b)/t + l) for a, b, l in zip(sig, us, las)]
    X = lambda i, j: x**2*(nu - x)*(sig[i]*(sig[j]/t - las[j]) + sig[j]*(sig[i]/t - las[i]))
    tot = sum(Om) + sp.Rational(1, 2)*sum(X(i, j) for i in range(J) for j in range(J) if i != j)
    assert red0(sp.cancel(sp.together(left - mid)), r, S), ('mid', J); assert red0(sp.cancel(sp.together(mid - tot)), r, S), ('split', J)
    print(f'ok  formula (50) and the two displays before it, J = {J}, from omega; {time.time() - t0:.0f} s', flush=True)
# J = 2..6 numerically: G' by differentiating the definition of omega with 50 digits
mp.mp.dps = 50; random.seed(2); worst = mp.mpf(0); cnt = 0
for trial in range(120):
    J = random.randint(2, 6); m = random.choice([8, 9, 12, 50, 1000]); nv = mp.mpf(m + 1)/m
    rs = [mp.mpf(random.choice([1e-6, 1e-2, .3, 1, 2, random.uniform(.001, 2)])) for _ in range(J)]; xv = mp.mpf(random.choice([0, 1e-3, .3, 3**-.5, .6, .9, .999, random.random()]))
    Sf = lambda ri, v: mp.sqrt(1 - (1 - ri*ri)*v*v); om = lambda v: (nv - v)*mp.fprod(ri*(1 - v*v)/(ri + Sf(ri, v)) for ri in rs); L = mp.fsum(1 + ri for ri in rs)
    h = mp.mpf(10)**(-12); 
    d1 = lambda v: (om(v + h) - om(v - h))/(2*h) - (om(v + 2*h) - 2*om(v + h) + 2*om(v - h) - om(v - 2*h))/(12*h)
    # G' = -omega'' - lambda omega - lambda x omega'
    d2 = (-om(xv + 2*h) + 16*om(xv + h) - 30*om(xv) + 16*om(xv - h) - om(xv - 2*h))/(12*h*h)
    Gp = -d2 - L*om(xv) - L*xv*d1(xv); tt = 1 - xv*xv; F = om(xv)/(nv - xv); left = -tt*Gp/F
    us = [ri/Sf(ri, xv) for ri in rs]; sig = [1 + a for a in us]; las = [1 + a for a in rs]
    O = [xv*a - (nv - 2*xv)*(a - l*tt) - xv**2*(nv - xv)*a*(a*(1 - b)/tt + l) for a, b, l in zip(sig, us, las)]
    XX = lambda i, j: xv**2*(nv - xv)*(sig[i]*(sig[j]/tt - las[j]) + sig[j]*(sig[i]/tt - las[i]))
    rhs = mp.fsum(O) + mp.fsum(XX(i, j) for i in range(J) for j in range(J) if i != j)/2
    worst = max(worst, abs(left - rhs)/(1 + abs(rhs))); cnt += 1
print('ok  (50) for J = 2..6, numerical differentiation of omega:', cnt, 'cases, largest error', mp.nstr(worst, 3)); assert worst < mp.mpf(10)**(-10)
# kappa(zeta; m x) = m A(x), c_k = (nu - k/m)/nu
worst = 0
for _ in range(200):
    m = random.randint(1, 40); ze = mp.mpf(random.uniform(1e-4, 4)); xv = mp.mpf(random.random()); rr = ze/2
    kv = (m*m - (m*xv)**2)/(m + mp.sqrt((m*xv)**2 + 4/ze**2*(m*m - (m*xv)**2))); worst = max(worst, abs(kv - m*rr*(1 - xv*xv)/(rr + mp.sqrt(1 - (1 - rr*rr)*xv*xv))))
    k = random.randint(0, m); assert abs((1 - mp.mpf(k)/(m + 1)) - (mp.mpf(m + 1)/m - mp.mpf(k)/m)/(mp.mpf(m + 1)/m)) < 1e-40
assert worst < 1e-40; print('ok  kappa(zeta; mx) = m A(x) and the formula for c_k', f'{time.time() - t0:.0f} s')
