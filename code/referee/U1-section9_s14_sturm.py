# U1 / s14: Lemma 9.3 and Step 1 on the WHOLE intervals for small m, exactly.  With P(q) = rho q^2 + 2 m q - D, P(kappa) = 0 and P' = 2(m + rho q) > 0 for 0 <= q <= m (rho > -1):
#   kappa >= q  <=>  q <= 0 or P(q) <= 0 ;   kappa <= q (0 <= q <= m)  <=>  P(q) >= 0.
import sympy as sp, sys, time
from math import factorial
C = sp.symbols('C'); t0 = time.time(); Q = sp.Rational
def beta(m, k):
    g = sum(sp.Integer(factorial(m)//(factorial(l)*factorial(l + k)*factorial(m - 2*l - k)))*C**(m - 2*l - k) for l in range((m - k)//2 + 1)); return sp.cancel(C*sp.diff(g, C)/g)
def nonneg_on(f, a, b):
    """f = num/den rational in C with den > 0 on (a,b]: is f >= 0 on (a, b]?  exact: the sign between consecutive real roots of the numerator (b = None: infinity)"""
    num, den = sp.fraction(sp.cancel(sp.together(f))); num, den = sp.Poly(num, C), sp.Poly(den, C)
    if num.is_zero: return True
    top = b if b is not None else None
    roots = []
    for q, _ in num.sqf_list()[1]:
        for iv in q.intervals(eps=Q(1, 10**9)): roots.append(iv[0])
    for q, _ in den.sqf_list()[1]:
        for iv in q.intervals(eps=Q(1, 10**9)): roots.append(iv[0])
    pts = sorted({a, *( [b] if b is not None else [])} | {r for iv in roots for r in iv if r > a and (b is None or r < b)}); 
    test = [(p + q)/2 for p, q in zip(pts, pts[1:])] + [pts[-1] + 1 if b is None else b]
    # points between isolating intervals: interval end points themselves are rational and are tested, too
    for p in test + [x for x in pts if x > a]:
        dv = den.eval(p)
        if dv == 0: continue
        if num.eval(p)/dv < 0:
            # inside a tiny isolating interval of a simple root both signs occur legitimately only if f changes sign: report
            return False
    return True
def either(q, P, a, b):
    """for all C in (a,b]: q <= 0 or P <= 0"""
    if nonneg_on(-P, a, b): return True
    # split at the sign changes of q
    num, den = sp.fraction(sp.cancel(q)); pts = [a, b]
    for f, _ in sp.Poly(num, C).sqf_list()[1]: pts += [r for iv in f.intervals(inf=a, sup=b, eps=Q(1, 10**9)) for r in iv[0]]
    pts = sorted(set(p for p in pts if a <= p <= b))
    for u, v in zip(pts, pts[1:]):
        mid = (u + v)/2
        if q.subs(C, mid) <= 0 and nonneg_on(-q, u, v): continue
        if not nonneg_on(-P, u, v): return False
    return True
M = int(sys.argv[1]) if len(sys.argv) > 1 else 9; cnt = 0; rho = 4/C**2 - 1
for m in range(1, M + 1):
    for k in range(m + 1):
        b = beta(m, k); b2 = beta(m + 1, k); D = m*m - k*k; P = lambda q: rho*q**2 + 2*m*q - D
        assert nonneg_on(1 - (b2 - b), Q(0), None) and nonneg_on(1 + (b2 - b), Q(0), None), ('step 1', m, k)
        if k == m: assert b == 0; cnt += 1; continue
        e = 2/(C + 2)
        assert either(sp.cancel(b - e), sp.cancel(P(b - e)), Q(0), Q(2)), ('(i) beta - kappa <= e', m, k)
        assert nonneg_on(sp.cancel(P(b + Q(1, 2))), Q(0), Q(2)), ('(i) kappa - beta <= 1/2', m, k)
        assert nonneg_on(sp.cancel(P(b)), Q(2), Q(4)), ('(ii) kappa <= beta', m, k)
        mu = {1: Q(2), 2: Q(3, 2)}.get(m) or 1 + Q(1, 2*m - 3); assert nonneg_on(-sp.cancel(P(b/mu)), Q(2), Q(4)), ('(ii) beta <= mu kappa', m, k)
        cnt += 1
    print(f'  m = {m}: certified on the whole intervals   {time.time() - t0:.0f} s', flush=True)
print('pairs (m, k):', cnt)
# negative controls for the method
b = beta(5, 2); P5 = lambda q: rho*q**2 + 10*q - 21
print('controls (must be False):', nonneg_on(sp.cancel(P5(b)), Q(0), Q(2)), nonneg_on(-sp.cancel(P5(b/(1 + Q(1, 20)))), Q(2), Q(4)), either(sp.cancel(b - Q(1, 4)), sp.cancel(P5(b - Q(1, 4))), Q(0), Q(2)))
