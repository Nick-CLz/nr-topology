"""R8-topology-second_common.py -- shared helpers for the R8 referee scripts (float64 unless stated).

The two-parameter family of paper/main.tex, eq. (eq:Ffamily):

  F_k(a; kappa, delta) = sum_j a_j^k g_k(|a_j|^2),   g_k(t) = sum_b gamma_{k,b} kappa^b t^b (delta + t)^(m-2b-k)
  G_k(a; eps,   eta  ) = sum_j a_j^k q_k(|a_j|^2),   q_k(t) = sum_b gamma_{k,b} (eps eta)^b t^b (1 + eta t)^(m-2b-k)

Everything is written for a general "profile" object, so that the same Jacobian / index code serves F, G and
perturbed test sections.  No absolute paths, nothing machine specific.

Notation: these scripts were written against the 939-line version of the paper and keep its letters F, G, Q, N,
L_k; the revised (1009-line) version writes calligraphic F, G, Q, N and O(k) for the same objects.  The formulas
(eq:Ffamily, the G-chart, eq:normalise) are identical in both versions.
"""
from math import factorial
import numpy as np


def gam(m, k, b):
    return factorial(m) // (factorial(b) * factorial(b + k) * factorial(m - 2 * b - k))


# ---------------------------------------------------------------------------------------------------------
# radial profiles g_k(t) and their t-derivatives, returned as arrays of shape (m, len(t)) for k = 1..m
# ---------------------------------------------------------------------------------------------------------
def profile_F(m, kappa, delta):
    def g(t):
        t = np.asarray(t, float)
        out = np.zeros((m, len(t)))
        dout = np.zeros((m, len(t)))
        for k in range(1, m + 1):
            for b in range((m - k) // 2 + 1):
                p = m - 2 * b - k
                c = gam(m, k, b) * kappa ** b
                out[k - 1] += c * t ** b * (delta + t) ** p
                if b > 0:
                    dout[k - 1] += c * b * t ** (b - 1) * (delta + t) ** p
                if p > 0:
                    dout[k - 1] += c * t ** b * p * (delta + t) ** (p - 1)
        return out, dout
    return g


def profile_G(m, eps, eta):
    def g(t):
        t = np.asarray(t, float)
        out = np.zeros((m, len(t)))
        dout = np.zeros((m, len(t)))
        for k in range(1, m + 1):
            for b in range((m - k) // 2 + 1):
                p = m - 2 * b - k
                c = gam(m, k, b) * (eps * eta) ** b
                out[k - 1] += c * t ** b * (1 + eta * t) ** p
                if b > 0:
                    dout[k - 1] += c * b * t ** (b - 1) * (1 + eta * t) ** p
                if p > 0:
                    dout[k - 1] += c * t ** b * p * eta * (1 + eta * t) ** (p - 1)
        return out, dout
    return g


def section(a, prof, W=None):
    """(sum_j W[k,j] a_j^k g_k(|a_j|^2))_{k=1..m};  W = None means all weights 1."""
    a = np.asarray(a, complex)
    n = len(a); m = n - 1
    g, _ = prof(np.abs(a) ** 2)
    k = np.arange(1, m + 1)[:, None]
    T = a[None, :] ** k * g
    if W is not None:
        T = W * T
    return T.sum(axis=1)


def wirtinger(a, prof, W=None):
    """A[k,j] = d sigma_k / d a_j,  B[k,j] = d sigma_k / d conj(a_j)   (so d sigma = A da + B conj(da))."""
    a = np.asarray(a, complex)
    n = len(a); m = n - 1
    g, dg = prof(np.abs(a) ** 2)
    k = np.arange(1, m + 1)[:, None]
    ak1 = a[None, :] ** (k - 1)
    A = k * ak1 * g + ak1 * a[None, :] * dg * np.conj(a)[None, :]
    B = ak1 * a[None, :] * dg * a[None, :]
    if W is not None:
        A = W * A; B = W * B
    return A, B


def real_jacobian(A, B):
    """Real (2m x 2n) matrix of da -> A da + B conj(da) in the bases
       domain (Re da_1, Im da_1, ..., Re da_n, Im da_n), target (Re s_1, Im s_1, ..., Re s_m, Im s_m)."""
    m, n = A.shape
    J = np.zeros((2 * m, 2 * n))
    P = A + B          # coefficient of the real part u of da
    Q = 1j * (A - B)   # coefficient of the imaginary part v of da
    J[0::2, 0::2] = P.real; J[1::2, 0::2] = P.imag
    J[0::2, 1::2] = Q.real; J[1::2, 1::2] = Q.imag
    return J


def complement_basis(a):
    """Unitary basis (columns) of the complex orthogonal complement of C a in C^n."""
    a = np.asarray(a, complex)
    n = len(a)
    M = np.concatenate([a.reshape(n, 1), np.eye(n, dtype=complex)], axis=1)
    Qm, _ = np.linalg.qr(M)
    Bas = Qm[:, 1:n]
    assert np.allclose(Bas.conj().T @ a, 0, atol=1e-10)
    return Bas


def intrinsic_matrix(a, prof, W=None):
    """Real 2m x 2m matrix of the intrinsic derivative at [a]: restriction of d sigma(a) to (C a)^perp,
       in complex-oriented bases (e_1, i e_1, ..., e_m, i e_m) and (Re s_1, Im s_1, ...)."""
    A, B = wirtinger(a, prof, W)
    Bas = complement_basis(a)
    m = A.shape[0]
    M = np.zeros((2 * m, 2 * m))
    for i in range(m):
        for c, w in enumerate((Bas[:, i], 1j * Bas[:, i])):
            v = A @ w + B @ np.conj(w)
            M[0::2, 2 * i + c] = v.real
            M[1::2, 2 * i + c] = v.imag
    return M


def polygon(n, perm=None, phase=0.0):
    """Unit-norm regular n-gon, vertex j = omega^{perm[j]} / sqrt(n)."""
    perm = np.arange(n) if perm is None else np.asarray(perm)
    return np.exp(1j * (phase + 2 * np.pi * perm / n)) / np.sqrt(n)


def power_sums(a):
    a = np.asarray(a, complex)
    n = len(a)
    return np.array([(a ** k).sum() for k in range(1, n)])


def is_polygon(a, tol=1e-6):
    """a != 0 is a regular n-gon iff its power sums of orders 1..n-1 vanish (Newton)."""
    a = np.asarray(a, complex)
    nrm = np.linalg.norm(a)
    if nrm == 0:
        return False
    return np.abs(power_sums(a / nrm)).max() < tol
