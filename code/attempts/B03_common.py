"""B03_common.py -- helper module for researcher B03 (degree-theoretic formulation).

Notation (notes/BRIEF.md): n points, m = n-1, shift H,
    E_k(x) = sum_j w_j x_j^k G_k(|x_j|^2),  k = 1..m          (w_j = 1 for the NR system)
    G_k(t) = sum_b m!/((b+k)! b! (m-2b-k)!) t^b (H+1+t)^(m-2b-k).
Other "systems of the same shape" used for cross-checks:
    kind='Sinf'   : G_k = C(m,k) t^(m-k)            (blow-up limit at infinity, Theorem A of the brief)
    kind='Salpha' : G_k = C(m,k) (alpha+t)^(m-k)    (H = infinity scaling limit, Theorem B of the brief)
    kind='power'  : G_k = C(m,k)                    (power sums, the small-radius / bounded large-H limit)
All arithmetic is generic Python, so the same code runs with floats, numpy complex or mpmath numbers.
Nothing here is imported from the untrusted archive.
"""
from math import factorial, comb
from itertools import permutations
import mpmath as mp


class System:
    def __init__(self, n, H=0, kind='NR', alpha=1, weights=None):
        self.n = n
        self.m = n - 1
        self.H = H
        self.kind = kind
        self.alpha = alpha
        self.w = weights
        m = self.m
        self.coef = {k: [(b, factorial(m) // (factorial(b + k) * factorial(b) * factorial(m - 2 * b - k)), m - 2 * b - k)
                         for b in range((m - k) // 2 + 1)] for k in range(0, m + 1)}

    # ---- radial profiles -------------------------------------------------
    def G(self, k, t):
        m = self.m
        if self.kind == 'NR':
            A = self.H + 1 + t
            return sum(c * t ** b * A ** e for (b, c, e) in self.coef[k])
        if self.kind == 'Sinf':
            return comb(m, k) * t ** (m - k)
        if self.kind == 'Salpha':
            return comb(m, k) * (self.alpha + t) ** (m - k)
        if self.kind == 'power':
            return comb(m, k) + 0 * t
        raise ValueError(self.kind)

    def dG(self, k, t):
        m = self.m
        if self.kind == 'NR':
            A = self.H + 1 + t
            s = 0 * t
            for (b, c, e) in self.coef[k]:
                if b > 0:
                    s = s + c * b * t ** (b - 1) * A ** e
                if e > 0:
                    s = s + c * e * t ** b * A ** (e - 1)
            return s
        if self.kind == 'Sinf':
            return comb(m, k) * (m - k) * t ** (m - k - 1) if m - k > 0 else 0 * t
        if self.kind == 'Salpha':
            return comb(m, k) * (m - k) * (self.alpha + t) ** (m - k - 1) if m - k > 0 else 0 * t
        if self.kind == 'power':
            return 0 * t
        raise ValueError(self.kind)

    # ---- the map E : C^n -> C^m -------------------------------------------
    def E(self, x):
        """list [E_1, .., E_m]; x = sequence of complex numbers (python / numpy / mpmath)."""
        n, m = self.n, self.m
        out = []
        ts = [xj.real ** 2 + xj.imag ** 2 for xj in x]
        for k in range(1, m + 1):
            s = 0
            for j in range(n):
                term = x[j] ** k * self.G(k, ts[j])
                if self.w is not None:
                    term = self.w[j] * term
                s = s + term
            out.append(s)
        return out

    def E0(self, x):
        """mean of f on the unit circle = sum_j G_0(|x_j|^2)  (the constant value of f at a solution)."""
        return sum(self.G(0, xj.real ** 2 + xj.imag ** 2) for xj in x)

    # ---- quantities at the regular polygon of radius r --------------------
    def ab(self, k, t):
        """a_k = k G_k + t G_k',  b_k = t G_k'   (archive reports/L1-L2-note.md, formula (2.1))."""
        g, dg = self.G(k, t), self.dG(k, t)
        return k * g + t * dg, t * dg

    def D(self, k, t):
        n = self.n
        a1, b1 = self.ab(k, t)
        a2, b2 = self.ab(n - k, t)
        return a1 * a2 - b1 * b2

    def prodD(self, t):
        p = 1
        for k in range(1, self.n):
            p = p * self.D(k, t)
        return p


def labelled_polygons_on_slice(n, r, ctx=mp):
    """All (n-1)! labelled regular n-gons of radius r with x_0 = r > 0: x_j = r w^{sigma(j)}, sigma(0) = 0."""
    w = [ctx.exp(2j * ctx.pi * l / n) for l in range(n)]
    out = []
    for perm in permutations(range(1, n)):
        sig = (0,) + perm
        out.append((sig, [r * w[sig[j]] for j in range(n)]))
    return out


def real_to_complex(v, ctx=mp):
    return [ctx.mpc(v[2 * j], v[2 * j + 1]) for j in range(len(v) // 2)]


def Phi_real(S, v, gkind='norm2', aug='real', ctx=mp):
    """Augmented gauge-fixed map R^{2n} -> R^{2n}:
       aug='real'    : (Re E_1, Im E_1, .., Re E_m, Im E_m, g(x), Im x_0),  g = sum|x_j|^2 ('norm2') or E_0 ('E0')
       aug='complex' : (Re E_1, Im E_1, .., Re E_m, Im E_m, Re p_n, Im p_n), p_n = sum_j x_j^n."""
    x = real_to_complex(v, ctx)
    E = S.E(x)
    out = []
    for e in E:
        out += [e.real, e.imag]
    if aug == 'real':
        if gkind == 'norm2':
            g = sum(xj.real ** 2 + xj.imag ** 2 for xj in x)
        else:
            g = S.E0(x)
        out += [g, x[0].imag]
    else:
        p = sum(xj ** S.n for xj in x)
        out += [p.real, p.imag]
    return out


def fd_jacobian_mp(F, v, h):
    """central finite differences, mpmath matrix."""
    N = len(v)
    J = mp.matrix(N, N)
    for i in range(N):
        vp = list(v); vm = list(v)
        vp[i] = vp[i] + h; vm[i] = vm[i] - h
        Fp = F(vp); Fm = F(vm)
        for a in range(N):
            J[a, i] = (Fp[a] - Fm[a]) / (2 * h)
    return J
