"""B01_jacobian.py -- rank of the Jacobian at regular polygons for the rescaled families and their limits.

Family:  F_k(a; alpha, eps) = sum_j a_j^k Ghat_k(|a_j|^2, alpha, eps),  k = 1..m,
         Ghat_k(t,u,w) = sum_b m!/((b+k)! b! (m-2b-k)!) (t w)^b (u+t)^(m-2b-k).
  (alpha,eps) = (0,0): S_inf;  (alpha,0): S_alpha;  (1+H, 1): the NR system with shift H;
  Psi_k(z; beta, s) = sum_j z_j^k Ghat_k(beta |z_j|^2, 1, s);  beta = 0: power sums.

PART 1 (EXACT, sympy, arithmetic in Q[X]/(Phi_n)):  at a_j = rho w^j, for n = 3..9 and several rational
  (rho, alpha, eps), the Wirtinger derivatives obtained by symbolic differentiation satisfy, for all k, l,
      sum_j  a_j  dF_k/da_j   w^(jl)   =  n rho^k a_k [l = -k mod n],    a_k = k g_k + t g_k',
      sum_j  ab_j dF_k/dab_j  w^(-jl)  =  n rho^k b_k [l =  k mod n],    b_k = t g_k',   t = rho^2,
  i.e. dF_k = n rho^k (a_k e_{n-k} + b_k conj(e_k)) for eps_j = sum_l e_l w^(jl) (formula (2.1) of the archive),
  and a_k > b_k >= 0, D_k = a_k a_{n-k} - b_k b_{n-k} > 0 (rational numbers).
PART 2 (mpmath, 40 digits, independent of all formulas): real Jacobian by central differences of the
  definition, singular values; rank must be 2n-2 with a 2-dimensional kernel.  n = 3..12.
"""
import sympy as sp
import mpmath as mp

# ---------------------------------------------------------------- PART 1 (exact)
X, xs, xbs = sp.symbols('X x xb')


def Ghat(m, k, T, U, W):
    return sum(sp.Integer(sp.factorial(m)) / (sp.factorial(b + k) * sp.factorial(b) * sp.factorial(m - 2 * b - k))
               * (T * W) ** b * (U + T) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))


def part1():
    R = sp.Rational
    cases = [("S_inf", R(1), R(0), R(0)), ("S_inf rho=7/3", R(7, 3), R(0), R(0)),
             ("S_alpha a=1", R(1), R(1), R(0)), ("S_alpha a=1/50 rho=2", R(2), R(1, 50), R(0)),
             ("S_alpha a=40 rho=1/3", R(1, 3), R(40), R(0)),
             ("NR H=0 rho=5/2", R(5, 2), R(1), R(1)), ("NR H=4/5 rho=7/5", R(7, 5), R(9, 5), R(1)),
             ("generic a=3/10 e=1/10", R(1), R(3, 10), R(1, 10)), ("power sums (alpha=1,eps=s, t->0*t)", R(1), None, None)]
    tsym = sp.symbols('t')
    allok = True
    for n in range(3, 10):
        m = n - 1
        Phi = sp.Poly(sp.cyclotomic_poly(n, X), X)
        okn = True
        minD = None
        for name, rho, al, ep in cases:
            for k in range(1, m + 1):
                if al is None:      # power-sum chart: g_k = Ghat_k(0*t, 1, s) = C(m,k)
                    g = sp.Integer(sp.binomial(m, k)) + 0 * tsym
                else:
                    g = sp.expand(Ghat(m, k, tsym, al, ep))
                p = xs ** k * g.subs(tsym, xs * xbs)
                dx = sp.expand(sp.diff(p, xs) * xs)          # a * dF_k/da   (one summand)
                dxb = sp.expand(sp.diff(p, xbs) * xbs)       # ab * dF_k/dab
                t0 = rho ** 2
                gk = g.subs(tsym, t0)
                gpk = sp.diff(g, tsym).subs(tsym, t0)
                ak = k * gk + t0 * gpk
                bk = t0 * gpk
                okn &= (ak > bk) and (bk >= 0)
                for l in range(n):
                    S1 = 0
                    S2 = 0
                    for j in range(n):
                        aj = rho * X ** (j % n)
                        abj = rho * X ** ((-j) % n)
                        S1 += dx.subs({xs: aj, xbs: abj}) * X ** ((j * l) % n)
                        S2 += dxb.subs({xs: aj, xbs: abj}) * X ** ((-j * l) % n)
                    S1 = sp.Poly(sp.expand(S1), X).rem(Phi)
                    S2 = sp.Poly(sp.expand(S2), X).rem(Phi)
                    T1 = n * rho ** k * ak if (l + k) % n == 0 else 0
                    T2 = n * rho ** k * bk if (l - k) % n == 0 else 0
                    okn &= (S1 - sp.Poly(T1, X)).is_zero and (S2 - sp.Poly(T2, X)).is_zero
            # determinants D_k
            for k in range(1, m + 1):
                vals = []
                for kk in (k, n - k):
                    if al is None:
                        g = sp.Integer(sp.binomial(m, kk)) + 0 * tsym
                    else:
                        g = sp.expand(Ghat(m, kk, tsym, al, ep))
                    t0 = rho ** 2
                    gk = g.subs(tsym, t0); gpk = sp.diff(g, tsym).subs(tsym, t0)
                    vals.append((kk * gk + t0 * gpk, t0 * gpk))
                D = vals[0][0] * vals[1][0] - vals[0][1] * vals[1][1]
                okn &= D > 0
                # scale-free version D_k / (a_k a_{n-k}) in (0,1]
                q = D / (vals[0][0] * vals[1][0])
                minD = q if minD is None else min(minD, q)
        allok &= okn
        print(f"  n={n}: block formula exact for all {len(cases)} cases, all k,l; a_k > b_k >= 0; D_k > 0: {okn};"
              f"  min D_k/(a_k a_(n-k)) = {float(minD):.4f}")
    # S_inf closed form: D_k = C(m,k) C(m,n-k) t^(m-1) (m^2 - (m-k)(k-1))
    okc = True
    for n in range(3, 40):
        m = n - 1
        for k in range(1, n):
            a1, b1 = m * sp.binomial(m, k), (m - k) * sp.binomial(m, k)
            a2, b2 = m * sp.binomial(m, n - k), (m - (n - k)) * sp.binomial(m, n - k)
            okc &= (a1 * a2 - b1 * b2) == sp.binomial(m, k) * sp.binomial(m, n - k) * (m * m - (m - k) * (k - 1))
            okc &= (m * m - (m - k) * (k - 1)) > 0
    print(f"  S_inf closed form D_k = C(m,k)C(m,n-k)(m^2-(m-k)(k-1)) > 0 for n = 3..39: {okc}")
    return allok and okc


# ---------------------------------------------------------------- PART 2 (mpmath, finite differences + SVD)
def make_F(n, al, ep, chart='F'):
    m = n - 1
    coef = {(k, b): mp.factorial(m) / (mp.factorial(b + k) * mp.factorial(b) * mp.factorial(m - 2 * b - k))
            for k in range(1, m + 1) for b in range((m - k) // 2 + 1)}

    def G(k, t):
        if chart == 'F':
            return sum(coef[(k, b)] * (t * ep) ** b * (al + t) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))
        # chart Psi: al plays the role of beta, ep of s
        return sum(coef[(k, b)] * (al * t * ep) ** b * (1 + al * t) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))

    def F(v):          # v real vector of length 2n -> real vector of length 2m
        out = []
        for k in range(1, m + 1):
            s = mp.mpc(0)
            for j in range(n):
                aj = mp.mpc(v[2 * j], v[2 * j + 1])
                s += aj ** k * G(k, abs(aj) ** 2)
            out += [s.real, s.imag]
        return out
    return F


def jac_fd(F, v, h):
    N = len(v)
    cols = []
    for i in range(N):
        vp = list(v); vm = list(v)
        vp[i] += h; vm[i] -= h
        fp = F(vp); fm = F(vm)
        cols.append([(p - q) / (2 * h) for p, q in zip(fp, fm)])
    M = mp.matrix(len(cols[0]), N)
    for i in range(N):
        for r in range(len(cols[0])):
            M[r, i] = cols[i][r]
    return M


def part2():
    mp.mp.dps = 40
    h = mp.mpf(10) ** (-13)
    cases = [("S_inf           ", 'F', 0, 0, 1), ("S_alpha a=1     ", 'F', 1, 0, 1), ("S_alpha a=0.01  ", 'F', mp.mpf('0.01'), 0, 1),
             ("S_alpha a=100   ", 'F', 100, 0, 1), ("S_1 rho=3       ", 'F', 1, 0, 3), ("S_1 rho=0.2     ", 'F', 1, 0, mp.mpf('0.2')),
             ("power sums      ", 'P', 0, mp.mpf('0.5'), 1), ("near S_inf      ", 'F', mp.mpf('0.02'), mp.mpf('0.01'), 1),
             ("NR H=0 rho=2.5  ", 'F', 1, 1, mp.mpf('2.5')), ("NR H=30 rho=4   ", 'F', 31, 1, 4)]
    worst_gap = mp.inf
    worst_null = 0
    print("  case              n: sigma_(2n-2)/sigma_1 (smallest nonzero)   sigma_(2n-1)/sigma_1 (should be ~0)")
    for name, chart, al, ep, rho in cases:
        line = []
        for n in (3, 4, 5, 6, 8, 10, 12):
            m = n - 1
            F = make_F(n, mp.mpf(al), mp.mpf(ep), chart)
            # polygon with a rotation and a shuffled order
            order = [(3 * j + 1) % n if mp.fabs(mp.mpf(n) % 3) != 0 else j for j in range(n)]
            v = []
            for j in order:
                zj = mp.mpf(rho) * mp.expjpi(2 * mp.mpf(j) / n + mp.mpf('0.37'))
                v += [zj.real, zj.imag]
            Fabs = make_F(n, mp.mpf(al), mp.mpf(ep), chart)      # scale of the individual terms: n * |a_j^k G_k|
            scale = max(abs(c) for c in Fabs([mp.mpf(rho) if i % 2 == 0 else mp.mpf(0) for i in range(2 * n)]))
            res0 = max(abs(c) for c in F(v)) / scale
            M = jac_fd(F, v, h)
            # normalise rows
            for r in range(M.rows):
                nr = mp.sqrt(sum(M[r, c] ** 2 for c in range(M.cols)))
                for c in range(M.cols):
                    M[r, c] /= nr
            # singular values of the (2n-2) x 2n matrix: eigenvalues of M M^T (2n-2 of them) -> rank;
            S = mp.svd_r(M, compute_uv=False)
            sv = sorted([S[i] for i in range(len(S))], reverse=True)
            gap = sv[2 * n - 3] / sv[0]          # smallest of the 2n-2 singular values
            # kernel: check that the two tangent vectors of the polygon family are annihilated
            tang1 = mp.matrix(v)                                    # radial direction  (e_0 real)
            tang2 = mp.matrix([(-v[i + 1] if i % 2 == 0 else v[i - 1]) for i in range(2 * n)])  # rotation (i*a)
            null = max(mp.norm(M * tang1) / mp.norm(tang1), mp.norm(M * tang2) / mp.norm(tang2))
            worst_gap = min(worst_gap, gap)
            worst_null = max(worst_null, null, res0)
            line.append(f"{n}:{mp.nstr(gap, 3)}")
        print("  " + name + "  " + "  ".join(line))
    print(f"  smallest relative singular value sigma_(2n-2)/sigma_1 over all cases: {mp.nstr(worst_gap, 5)}  (rank = 2n-2)")
    print(f"  largest |J v|/|v| (rows normalised) for v in the polygon tangent plane, and relative |F| at the polygon: {mp.nstr(worst_null, 5)}")
    return worst_gap > mp.mpf('1e-6') and worst_null < mp.mpf('1e-15')


if __name__ == "__main__":
    print("PART 1 (exact): linearisation at the polygon in the Fourier basis")
    ok1 = part1()
    print("PART 2 (mpmath 40 digits, central differences h = 1e-13): singular values of the real Jacobian")
    ok2 = part2()
    print("RESULT:", "all checks passed" if (ok1 and ok2) else "FAILURE")
