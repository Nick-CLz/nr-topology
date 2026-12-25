"""A03_sympy_identities.py -- SYMBOLIC (sympy) verification of BRIEF section 2 for m = 1..MMAX (default 8), all k.

Independent of A03_exact_identities.py (that file uses hand-written integer Laurent arithmetic; this one uses sympy
with genuine symbols y, H, r, phi and sympy's own special polynomials).  All checks are exact symbolic identities.

 (S1) k-th Fourier coefficient of (2cosh y + 2cos phi)^m, computed by sympy integration-free expansion in e^{i phi}, = h_k(y)
 (S2) f_k(r) := r^k G_k(r^2) (BRIEF sec. 1 formula) = k-th Fourier coefficient of (H+1+r^2+2r cos phi)^m
 (S3) f_k(r) = r^m h_k(Y),  2cosh Y = (H+1+r^2)/r      [checked as a polynomial identity in r, H after writing
                                                        h_k as a polynomial in c = 2cosh y (Chebyshev-type reduction)]
 (S4) recurrence in k, ODE in y, Riccati b' = (b-b_-)(b_+-b) with b_± = m coth y ± sqrt(k^2 + m^2/sinh^2 y)
 (S5) p_k(x) = (1-x)^(m-k) * jacobi(m-k, k, k, (1+x)/(1-x))   [exact, constant 1]
      and gegenbauer(m-k, k+1/2, z) * (2k)!/(2^k k!) = d^k/dz^k legendre(m, z)
 (S6) h_k(y) = (2 sinh y)^m * m!/(m+k)! * P_m^k(coth y),  P_m^k(z) = (z^2-1)^(k/2) d^k/dz^k P_m(z)  (Hobson, z > 1)
 (S7) hyperbolic radial equation: with z = cosh(xi), u = P_m^k(z):  u_xixi + coth(xi) u_xi - k^2/sinh^2(xi) u = m(m+1) u
 (S8) dY/du:  (dY/du)^2 = (H+1) sinh^2 u / ((H+1) cosh^2 u - 1)  and  1 - (dY/du)^2 = H / ((H+1) cosh^2 u - 1) >= 0
 (S9) Moebius relations  b_{k+1} = (m+k+1) ((m-k) t - b_k)/((m-k) - t b_k),  b_{k-1} = (m-k+1)((m+k) t - b_k)/((m+k) - t b_k),
      t = tanh y     [NEW in A03; consequence of the ladder relations]
"""
import sys, time
import sympy as sp

MMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 8
y, H, r, x, z, xi, u, X, w, c = sp.symbols('y H r x z xi u X w c')
Xp = sp.Symbol('X', positive=True)


def h_expr(m, k):
    """h_k as Laurent polynomial in X = e^y."""
    return sum(sp.binomial(m, b) * sp.binomial(m, b + k) * X ** (2 * b + k - m) for b in range(m - k + 1))


def is_zero(e):
    return sp.simplify(sp.together(sp.expand(e))) == 0


def main():
    t0 = time.time()
    res = {s: [0, 0] for s in ('S1', 'S2', 'S3', 'S4', 'S5', 'S6', 'S7', 'S8', 'S9')}
    def chk(name, cond):
        res[name][0] += 1
        if not cond: res[name][1] += 1
    dy = lambda e: sp.expand(X * sp.diff(e, X))            # d/dy on Laurent polynomials in X = e^y
    ch = (X + 1 / X) / 2; sh = (X - 1 / X) / 2
    for m in range(1, MMAX + 1):
        # generating functions expanded in w = e^{i phi}
        g = sp.expand((X + 1 / X + w + 1 / w) ** m)
        gH = sp.expand((H + 1 + r ** 2 + r * (w + 1 / w)) ** m)
        Pm = sp.legendre(m, z)
        for k in range(0, m + 1):
            hk = h_expr(m, k)
            # S1
            coeff = sp.expand(g).coeff(w, k) if k > 0 else sp.expand(g).coeff(w, 0)
            chk('S1', sp.expand(coeff - hk) == 0)
            # S2
            t = r ** 2
            Gk = sum(sp.factorial(m) / (sp.factorial(b + k) * sp.factorial(b) * sp.factorial(m - 2 * b - k))
                     * t ** b * (H + 1 + t) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))
            fk = sp.expand(r ** k * Gk)
            chk('S2', sp.expand(gH.coeff(w, k) - fk) == 0)
            # S3: h_k as polynomial in c = 2cosh y, then substitute c = (H+1+r^2)/r
            hk_c = sum(sp.factorial(m) / (sp.factorial(b + k) * sp.factorial(b) * sp.factorial(m - 2 * b - k))
                       * c ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))
            chk('S3', sp.expand(hk_c.subs(c, X + 1 / X) - hk) == 0)
            chk('S3', sp.expand(sp.cancel(r ** m * hk_c.subs(c, (H + 1 + r ** 2) / r)) - fk) == 0)
            # S4
            hp = h_expr(m, k + 1) if k < m else sp.Integer(0)
            hm_ = h_expr(m, abs(k - 1))
            chk('S4', sp.expand((m + k + 1) * hp + 2 * k * ch * hk - (m - k + 1) * hm_) == 0)
            ode = dy(dy(hk)) * sh - 2 * m * ch * dy(hk) + (m * m - k * k) * hk * sh     # times sinh y
            chk('S4', sp.expand(ode) == 0)
            b = dy(hk) / hk
            # Riccati: b' - (2 m coth b - (m^2-k^2) - b^2) = 0 and  (b - b_-)(b_+ - b) = 2 m coth b - b^2 - (m^2 - k^2)
            ric = sp.diff(b, X) * X - (2 * m * (ch / sh) * b - (m * m - k * k) - b ** 2)
            chk('S4', sp.cancel(sp.together(ric)) == 0)
            B, C, S = sp.symbols('B C S')      # generic b, coth y, 1/sinh y with C^2 - S^2 = 1
            bm = m * C - sp.sqrt(k ** 2 + m ** 2 * S ** 2); bp = m * C + sp.sqrt(k ** 2 + m ** 2 * S ** 2)
            chk('S4', sp.expand(sp.expand((B - bm) * (bp - B)) - (2 * m * C * B - B ** 2 - m ** 2 * C ** 2 + k ** 2 + m ** 2 * S ** 2)) == 0)
            # ... and m^2 C^2 - m^2 S^2 = m^2, so the last bracket is 2 m C B - B^2 - (m^2 - k^2).
            # S5
            pk = sum(sp.binomial(m, s) * sp.binomial(m, s + k) * x ** s for s in range(m - k + 1))
            jac = sp.cancel((1 - x) ** (m - k) * sp.jacobi(m - k, k, k, z).subs(z, (1 + x) / (1 - x)))
            chk('S5', sp.expand(jac - pk) == 0)
            geg = sp.gegenbauer(m - k, sp.Rational(2 * k + 1, 2), z) * sp.factorial(2 * k) / (2 ** k * sp.factorial(k))
            chk('S5', sp.expand(geg - sp.diff(Pm, z, k)) == 0)
            # S6: h_k = 2^m m!/(m+k)! sinh^(m-k) y * Pm^(k)(coth y)   [(2 sinh)^m (coth^2-1)^(k/2) = 2^m sinh^(m-k)]
            dP = sp.diff(Pm, z, k)
            rhs = 2 ** m * sp.factorial(m) / sp.factorial(m + k) * sh ** (m - k) * dP.subs(z, ch / sh)
            chk('S6', sp.cancel(sp.together(rhs - hk)) == 0)
            # S7: radial hyperbolic eigen-equation for u(xi) = (z^2-1)^(k/2) Pm^(k)(z), z = cosh xi.
            #     In the variable z:  (z^2-1) u'' + 2 z u' - k^2/(z^2-1) u - m(m+1) u = 0.  Write u = (z^2-1)^(k/2) v, v = Pm^(k):
            v = dP
            # u' = (z^2-1)^(k/2) [ v' + k z/(z^2-1) v ],  u'' = (z^2-1)^(k/2) [ v'' + 2 k z/(z^2-1) v' + (k/(z^2-1) + k(k-2) z^2/(z^2-1)^2) v ]
            up = sp.diff(v, z) + k * z / (z ** 2 - 1) * v
            upp = sp.diff(v, z, 2) + 2 * k * z / (z ** 2 - 1) * sp.diff(v, z) + (k / (z ** 2 - 1) + k * (k - 2) * z ** 2 / (z ** 2 - 1) ** 2) * v
            chk('S7', sp.cancel(sp.together((z ** 2 - 1) * upp + 2 * z * up - k ** 2 / (z ** 2 - 1) * v - m * (m + 1) * v)) == 0)
            # S9 Moebius relations (as rational identities in X)
            t_ = sh / ch
            if k < m:
                bp1 = dy(hp) / hp
                chk('S9', sp.cancel(sp.together(bp1 * ((m - k) - t_ * b) - (m + k + 1) * ((m - k) * t_ - b))) == 0)
            if k >= 1:
                bm1 = dy(hm_) / hm_
                chk('S9', sp.cancel(sp.together(bm1 * ((m + k) - t_ * b) - (m - k + 1) * ((m + k) * t_ - b))) == 0)
    # S7 sanity for the u', u'' formulas used above (generic symbolic k, generic function v)
    kk = sp.Symbol('k', positive=True); vf = sp.Function('v')(z)
    uu = (z ** 2 - 1) ** (kk / 2) * vf
    e1 = sp.simplify(sp.diff(uu, z) / (z ** 2 - 1) ** (kk / 2) - (sp.diff(vf, z) + kk * z / (z ** 2 - 1) * vf))
    e2 = sp.simplify(sp.diff(uu, z, 2) / (z ** 2 - 1) ** (kk / 2) - (sp.diff(vf, z, 2) + 2 * kk * z / (z ** 2 - 1) * sp.diff(vf, z)
                     + (kk / (z ** 2 - 1) + kk * (kk - 2) * z ** 2 / (z ** 2 - 1) ** 2) * vf))
    chk('S7', e1 == 0 and e2 == 0)
    # chain rule: with z = cosh xi, u_xixi + coth(xi) u_xi = (z^2-1) u_zz + 2 z u_z
    F = sp.Function('F')
    lhs = sp.diff(F(sp.cosh(xi)), xi, 2) + sp.cosh(xi) / sp.sinh(xi) * sp.diff(F(sp.cosh(xi)), xi)
    Fz = sp.Function('F')(z)
    rhs = ((z ** 2 - 1) * sp.diff(Fz, z, 2) + 2 * z * sp.diff(Fz, z))
    test = sp.simplify((lhs.doit() - rhs.subs(z, sp.cosh(xi)).doit()).rewrite(sp.exp))
    chk('S7', test == 0)
    # S8
    Hs = sp.Symbol('H', positive=True); us = sp.Symbol('u', real=True)
    Y = sp.acosh(sp.sqrt(Hs + 1) * sp.cosh(us))
    dY2 = sp.simplify(sp.diff(Y, us) ** 2)
    chk('S8', sp.simplify(dY2 - (Hs + 1) * sp.sinh(us) ** 2 / ((Hs + 1) * sp.cosh(us) ** 2 - 1)) == 0)
    chk('S8', sp.simplify((1 - (Hs + 1) * sp.sinh(us) ** 2 / ((Hs + 1) * sp.cosh(us) ** 2 - 1)) - Hs / ((Hs + 1) * sp.cosh(us) ** 2 - 1)) == 0)
    print(f"sympy symbolic checks, m = 1..{MMAX}, all k; time {time.time()-t0:.1f}s")
    for name, (cnt, bad) in res.items():
        print(f"   {name}: {cnt:4d} checks, {bad} failures")
    print("ALL SYMBOLIC IDENTITIES HOLD" if not any(b for _, b in res.values()) else "SOME IDENTITY FAILED")


if __name__ == '__main__':
    main()
