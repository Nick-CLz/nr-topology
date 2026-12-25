"""Referee R3-nondeg-compact -- script 1: Lemma lem:nondeg (nondegeneracy of polygons).

For n = 2..9 and random ADMISSIBLE radial profiles g_1..g_m (positive, C^1, g_k' >= 0 on (0,inf)) we build the
real Jacobian of   E_k(x) = sum_j x_j^k g_k(|x_j|^2)   (k = 1..m, m = n-1)   at a regular n-gon x* (random radius,
random rotation, random labelling) in two independent ways:
   (A) analytic Wirtinger form  dE_k = sum_j [ x_j^(k-1) (k g_k + t g_k') dx_j + x_j^(k+1) g_k' conj(dx_j) ],
   (B) central finite differences of E itself in 40-digit arithmetic (does not use any formula of the paper),
and check
   1. E(x*) = 0;
   2. (A) = (B);
   3. the (2n-2) x 2n real Jacobian has full row rank 2n-2 (smallest/largest singular value of the row-normalised
      matrix, 40-digit SVD);
   4. J x* = 0 and J (i x*) = 0, so that the kernel is exactly the complex line C x*;
   5. the paper's DFT bookkeeping: in the coordinates xi-hat_l (l = 1..m) the map is
          xi-hat  |->  ( n R^k e^{ik phi} ( a_k xi-hat_{n-k} + b_k conj(xi-hat_k) ) )_k ,
      a_k = k g_k + t g_k', b_k = t g_k'; we compare the matrix of (B) with this formula entrywise and its real
      determinant with   prod_k (n R^k)^2 * prod_{k<n/2} (a_k a_{n-k} - b_k b_{n-k})^2 * [a_{n/2}^2 - b_{n/2}^2] > 0.
   6. negative controls: profiles violating g_k' >= 0 for which the rank DOES drop (shows the test can fail and
      that the monotonicity hypothesis is really used).
   7. stress test: admissible profiles exp(alpha (t - t*)) with alpha t* up to 1e9, for which b_k/a_k -> 1 and the
      margin a_k a_{n-k} - b_k b_{n-k} is relatively tiny: the rank must still be 2n-2.
Precision: mpmath, 40 digits (high-precision floating point, not interval arithmetic).
Run time: a few seconds.
"""
import os
import sys
import random
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))   # code/ (nrcore lives there; not needed in this script)

mp.mp.dps = 40
I = mp.mpc(0, 1)


# ----------------------------------------------------------------------------------------------------------
# admissible profiles: (name, g, g')
# ----------------------------------------------------------------------------------------------------------
def make_profile(rng, kind, t_star):
    """Return (description, g, dg) with g > 0, g C^1, dg >= 0 on (0, inf)."""
    u = lambda a, b: mp.mpf(rng.uniform(a, b))
    if kind == 'const':
        c = u(0.1, 3)
        return ('const', lambda t: c + 0 * t, lambda t: mp.mpf(0) * t)
    if kind == 'affpow':                      # c0 + c1 t^p, p > 0 possibly < 1 (C^1 on (0,inf))
        c0, c1, p = u(0.0, 2), u(0.1, 2), u(0.1, 4)
        return ('c0+c1*t^p', lambda t: c0 + c1 * t ** p, lambda t: c1 * p * t ** (p - 1))
    if kind == 'purepow':                     # c t^p (vanishes at 0, like the S_inf profile t^(m-k))
        c, p = u(0.2, 2), u(0.0, 5)
        return ('c*t^p', lambda t: c * t ** p, lambda t: c * p * t ** (p - 1))
    if kind == 'exp':
        c, al = u(0.2, 2), u(0.0, 1.5)
        return ('c*exp(al t)', lambda t: c * mp.exp(al * t), lambda t: c * al * mp.exp(al * t))
    if kind == 'atan':
        c, al = u(0.05, 2), u(0.1, 5)
        return ('c+atan(al t)', lambda t: c + mp.atan(al * t), lambda t: al / (1 + (al * t) ** 2))
    if kind == 'log':
        c, al = u(0.05, 2), u(0.1, 5)
        return ('c+log(1+al t)', lambda t: c + mp.log(1 + al * t), lambda t: al / (1 + al * t))
    if kind == 'poly':
        cs = [u(0.0, 1) if rng.random() < 0.7 else mp.mpf(0) for _ in range(6)]
        cs[0] = u(0.05, 1)
        return ('poly>=0', lambda t: sum(c * t ** i for i, c in enumerate(cs)),
                lambda t: sum(i * c * t ** (i - 1) for i, c in enumerate(cs) if i >= 1))
    if kind == 'kink_at':                     # C^1, not C^2, kink exactly at the polygon: g'(t*) = 0
        c, t0 = u(0.2, 2), t_star
        return ('c+max(t-t*,0)^2', lambda t: c + (max(t - t0, 0)) ** 2, lambda t: 2 * max(t - t0, 0))
    if kind == 'kink_below':                  # C^1 with exponent 3/2, kink below the polygon
        c, t0 = u(0.2, 2), t_star * u(0.2, 0.9)
        return ('c+max(t-t0,0)^1.5', lambda t: c + (max(t - t0, 0)) ** mp.mpf(1.5),
                lambda t: mp.mpf(1.5) * (max(t - t0, 0)) ** mp.mpf(0.5))
    if kind == 'tanh':
        c, al, t0 = u(1.05, 2), u(0.2, 3), t_star * u(0.3, 2.5)
        return ('c+tanh(al(t-t0))', lambda t: c + mp.tanh(al * (t - t0)), lambda t: al / mp.cosh(al * (t - t0)) ** 2)
    raise ValueError(kind)


KINDS = ['const', 'affpow', 'purepow', 'exp', 'atan', 'log', 'poly', 'kink_at', 'kink_below', 'tanh']


def E_map(x, profs):
    """E_k(x), k = 1..m, as a list of mpc."""
    n = len(x)
    out = []
    for k in range(1, n):
        g = profs[k - 1][1]
        out.append(mp.fsum(xj ** k * g(abs(xj) ** 2) for xj in x))
    return out


def jac_analytic(x, profs):
    """Real (2m) x (2n) Jacobian; rows (Re E_1, Im E_1, ...), columns (Re x_1, Im x_1, ...)."""
    n = len(x); m = n - 1
    J = mp.zeros(2 * m, 2 * n)
    for k in range(1, n):
        _, g, dg = profs[k - 1]
        for j, xj in enumerate(x):
            t = abs(xj) ** 2
            A = xj ** (k - 1) * (k * g(t) + t * dg(t))      # coefficient of dx_j
            B = xj ** (k + 1) * dg(t)                        # coefficient of conj(dx_j)
            v_re = A + B                                     # direction dx_j = 1
            v_im = I * (A - B)                               # direction dx_j = i
            J[2 * (k - 1), 2 * j] = mp.re(v_re); J[2 * (k - 1) + 1, 2 * j] = mp.im(v_re)
            J[2 * (k - 1), 2 * j + 1] = mp.re(v_im); J[2 * (k - 1) + 1, 2 * j + 1] = mp.im(v_im)
    return J


def jac_fd(x, profs, h=mp.mpf(10) ** (-14)):
    """Same Jacobian by central differences of E_map (independent of the differential formula)."""
    n = len(x); m = n - 1
    J = mp.zeros(2 * m, 2 * n)
    for j in range(n):
        for c, d in enumerate((mp.mpc(1, 0), I)):
            xp = list(x); xm = list(x)
            xp[j] = x[j] + h * d; xm[j] = x[j] - h * d
            Ep = E_map(xp, profs); Em = E_map(xm, profs)
            for k in range(m):
                v = (Ep[k] - Em[k]) / (2 * h)
                J[2 * k, 2 * j + c] = mp.re(v); J[2 * k + 1, 2 * j + c] = mp.im(v)
    return J


def real_vec(z):
    v = mp.zeros(2 * len(z), 1)
    for j, zj in enumerate(z):
        v[2 * j] = mp.re(zj); v[2 * j + 1] = mp.im(zj)
    return v


def maxabs(M):
    return max(abs(M[i, j]) for i in range(M.rows) for j in range(M.cols))


def main():
    rng = random.Random(20261225)
    print("== 1-5: random admissible profiles, n = 2..9 ==")
    print("   columns: n | trials | max|E(x*)|/scale | max|J_A - J_FD|/|J| | min sigma_(2n-2)/sigma_1 | "
          "max |J x*|,|J i x*| /|J| | max rel.err DFT matrix | max rel.err det | min det sign")
    overall_ok = True
    for n in range(2, 10):
        m = n - 1
        trials = 14 if n <= 6 else 8
        w_E = w_J = w_K = w_M = w_D = mp.mpf(0)
        min_ratio = mp.inf
        min_sign = 1
        for trial in range(trials):
            R = mp.mpf(rng.uniform(0.15, 3.0))
            phi = mp.mpf(rng.uniform(0, 2 * math_pi()))
            t_star = R * R
            if trial == 0:
                kinds = ['const'] * m                       # power sums (side delta = infinity)
            elif trial == 1:
                kinds = ['purepow'] * m                     # S_inf-like
            elif trial == 2:
                kinds = ['kink_at'] * m                     # all b_k = 0 with non-constant C^1 profiles
            else:
                kinds = [rng.choice(KINDS) for _ in range(m)]
            profs = [make_profile(rng, kd, t_star) for kd in kinds]
            omega = mp.exp(2 * mp.pi * I / n)
            x_can = [R * mp.exp(I * phi) * omega ** j for j in range(n)]
            perm = list(range(n)); rng.shuffle(perm)
            x = [x_can[p] for p in perm]

            # 1. zero
            E = E_map(x, profs)
            scale = max(abs(R ** k * profs[k - 1][1](t_star)) for k in range(1, n)) * n
            w_E = max(w_E, max(abs(e) for e in E) / scale)
            # 2. analytic vs finite differences
            JA = jac_analytic(x, profs); JF = jac_fd(x, profs)
            nrm = maxabs(JF)
            w_J = max(w_J, maxabs(JA - JF) / nrm)
            # 3. rank (use the finite-difference Jacobian: independent of the paper's formula)
            #    rows are rescaled to unit length first (does not change the rank; removes the trivial R^k scales)
            JS = JF.copy()
            for r in range(2 * m):
                rn = mp.sqrt(mp.fsum(JS[r, c] ** 2 for c in range(2 * n)))
                for c in range(2 * n):
                    JS[r, c] /= rn
            S = mp.svd_r(JS, compute_uv=False)
            sv = sorted([S[i] for i in range(len(S))], reverse=True)
            assert len(sv) == 2 * m
            min_ratio = min(min_ratio, sv[-1] / sv[0])
            # 4. kernel contains x*, i x*
            v1 = JF * real_vec(x); v2 = JF * real_vec([I * xj for xj in x])
            w_K = max(w_K, maxabs(v1) / nrm / R, maxabs(v2) / nrm / R)

            # 5. DFT bookkeeping, canonical labelling (same radius, rotation, profiles)
            JFc = jac_fd(x_can, profs)
            a = [None] + [k * profs[k - 1][1](t_star) + t_star * profs[k - 1][2](t_star) for k in range(1, n)]
            b = [None] + [t_star * profs[k - 1][2](t_star) for k in range(1, n)]
            M = mp.zeros(2 * m, 2 * m)          # columns: (Re, Im) of xi-hat_l, l = 1..m
            Mpred = mp.zeros(2 * m, 2 * m)
            for l in range(1, n):
                for c, d in enumerate((mp.mpc(1, 0), I)):
                    xi = [d * omega ** (j * l) for j in range(n)]              # xi-hat_l = d, others 0
                    xdot = [x_can[j] * xi[j] for j in range(n)]
                    out = JFc * real_vec(xdot)
                    for r in range(2 * m):
                        M[r, 2 * (l - 1) + c] = out[r]
                    # prediction: dE_k = n R^k e^{ik phi} (a_k xihat_{-k} + b_k conj(xihat_k)),  -k = n-k mod n
                    for k in range(1, n):
                        val = mp.mpc(0)
                        if (n - k) % n == l % n:
                            val += a[k] * d
                        if k == l:
                            val += b[k] * mp.conj(d)
                        val *= n * R ** k * mp.exp(I * k * phi)
                        Mpred[2 * (k - 1), 2 * (l - 1) + c] = mp.re(val)
                        Mpred[2 * (k - 1) + 1, 2 * (l - 1) + c] = mp.im(val)
            w_M = max(w_M, maxabs(M - Mpred) / maxabs(Mpred))
            det = mp.det(M)
            pred = mp.mpf(1)
            for k in range(1, n):
                pred *= (n * R ** k) ** 2
            for k in range(1, n):
                if 2 * k < n:
                    Dk = a[k] * a[n - k] - b[k] * b[n - k]
                    assert Dk > 0
                    pred *= Dk ** 2
                elif 2 * k == n:
                    assert a[k] > b[k] >= 0
                    pred *= a[k] ** 2 - b[k] ** 2
            w_D = max(w_D, abs(det - pred) / abs(pred))
            min_sign = min(min_sign, int(mp.sign(det)))
        ok = (w_E < 1e-30 and w_J < 1e-9 and min_ratio > 1e-9 and w_K < 1e-9 and w_M < 1e-9 and w_D < 1e-7
              and min_sign == 1)
        overall_ok &= ok
        print(f"   n={n} | {trials:2d} | {mp.nstr(w_E, 3)} | {mp.nstr(w_J, 3)} | {mp.nstr(min_ratio, 4)} | "
              f"{mp.nstr(w_K, 3)} | {mp.nstr(w_M, 3)} | {mp.nstr(w_D, 3)} | {min_sign:+d} | {'OK' if ok else 'FAIL'}")
    print("   RESULT 1-5:", "all checks passed (rank = 2n-2, kernel = C x*)" if overall_ok else "SOME CHECK FAILED")

    print("== 6: negative controls (hypothesis g_k' >= 0 violated) ==")
    # (i) g_k(t) = t^(-k(n-k)/n): then a_k a_{n-k} - b_k b_{n-k} = 0 for every k, the rank must drop.
    for n in range(2, 10):
        m = n - 1
        R = mp.mpf(rng.uniform(0.5, 2.0))
        profs = []
        for k in range(1, n):
            p = -mp.mpf(k * (n - k)) / n
            profs.append(('t^p', (lambda p: (lambda t: t ** p))(p), (lambda p: (lambda t: p * t ** (p - 1)))(p)))
        omega = mp.exp(2 * mp.pi * I / n)
        x = [R * omega ** j for j in range(n)]
        JF = jac_fd(x, profs)
        S = mp.svd_r(JF, compute_uv=False)
        sv = sorted([S[i] for i in range(len(S))], reverse=True)
        nz = sum(1 for s in sv if s / sv[0] > mp.mpf(10) ** (-10))
        print(f"   n={n}: profiles t^(-k(n-k)/n) (positive, decreasing): numerical rank {nz} of {2 * m} "
              f"(predicted by the block formula: {m}), sigma_m/sigma_1 = {mp.nstr(sv[m - 1] / sv[0], 3)}, "
              f"sigma_(m+1)/sigma_1 = {mp.nstr(sv[m] / sv[0], 3)}")
    print("   -> the positivity/monotonicity hypothesis of the lemma cannot simply be dropped; the test detects rank loss.")

    print("== 7: stress test, admissible profiles with b_k/a_k -> 1 (g_k = exp(alpha (t - t*)), alpha t* = A) ==")
    # margin of the lemma: 1 - b_k b_{n-k}/(a_k a_{n-k}) = 1 - A^2/((k+A)(n-k+A)) > 0, of order n/A: the Jacobian stays of
    # full rank but becomes ill-conditioned; the lemma claims nothing more.
    stress_ok = True
    for n in (2, 3, 4, 6, 9):
        m = n - 1
        R = mp.mpf(1)
        row = []
        for A in (mp.mpf(10) ** 3, mp.mpf(10) ** 6, mp.mpf(10) ** 9):
            al = A / R ** 2
            profs = [('exp', (lambda al: (lambda t: mp.exp(al * (t - 1))))(al),
                      (lambda al: (lambda t: al * mp.exp(al * (t - 1))))(al)) for _ in range(m)]
            omega = mp.exp(2 * mp.pi * I / n)
            x = [R * omega ** j for j in range(n)]
            JF = jac_fd(x, profs, h=mp.mpf(10) ** (-22))
            JA = jac_analytic(x, profs)
            agree = maxabs(JA - JF) / maxabs(JA)
            for r in range(2 * m):
                rn = mp.sqrt(mp.fsum(JF[r, c] ** 2 for c in range(2 * n)))
                for c in range(2 * n):
                    JF[r, c] /= rn
            S = mp.svd_r(JF, compute_uv=False)
            sv = sorted([S[i] for i in range(len(S))], reverse=True)
            margin = min(1 - A * A / ((k + A) * (n - k + A)) for k in range(1, n))
            ratio = sv[-1] / sv[0]
            # full rank must persist: smallest singular value comparable with the predicted margin, far above noise
            stress_ok &= (ratio > margin / 100) and (agree < mp.mpf(10) ** (-12) * 1) and margin > 0
            row.append(f"A=1e{int(mp.log10(A))}: sigma_min/sigma_max={mp.nstr(ratio, 3)}, margin={mp.nstr(margin, 3)}")
        print(f"   n={n}: " + " | ".join(row))
    print("   RESULT 7:", "rank stays 2n-2 (smallest singular value of the order of the predicted margin)" if stress_ok else "FAIL")
    return overall_ok and stress_ok


def math_pi():
    return float(mp.pi)


if __name__ == '__main__':
    ok = main()
    sys.exit(0 if ok else 1)
