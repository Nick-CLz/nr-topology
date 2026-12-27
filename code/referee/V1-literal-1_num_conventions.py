"""Independent numerical check of the conventions in theorem_1_5_i_nondegenerate and theorem_1_5_i_stability.

1. F(x)_k = (-1)^k (1/2pi) int_0^{2pi} sum_j (H+|e^{it}-x_j|^2)^(n-1) e^{ikt} dt      (the Lean text)
   against E_k(x;H) = sum_j x_j^k sum_l gamma_{k,l} |x_j|^{2l} (H+1+|x_j|^2)^{m-2l-k}   (the paper, Section 8)
2. the sign of the determinant of dF on (C x)^perp, with respect to the real bases b_1, i b_1, ... and e_1, i e_1, ... (paper),
   and on random complex complements of C x (Lean), with and without the factor (-1)^k
3. the quotient dist(x, R_n) / (|x| sqrt(sum ...)) for many x and H >= -1, including extreme sizes (exponents of the estimate)
"""
import itertools, math
import numpy as np

rng = np.random.default_rng(12345)


def F_integral(x, H, n, N=256):
    # trapezoidal rule on a period is exact for trigonometric polynomials of degree < N
    t = 2 * np.pi * np.arange(N) / N
    z = np.exp(1j * t)
    s = np.zeros(N)
    for xj in x:
        s = s + (H + abs(z - xj) ** 2) ** (n - 1)
    return np.array([(-1) ** k * np.mean(s * np.exp(1j * k * t)) for k in range(1, n)])


def E_formula(x, H, n):
    m = n - 1
    out = []
    for k in range(1, n):
        tot = 0
        for xj in x:
            a = abs(xj) ** 2
            g = sum(math.factorial(m) / (math.factorial(l) * math.factorial(l + k) * math.factorial(m - 2 * l - k))
                    * a ** l * (H + 1 + a) ** (m - 2 * l - k) for l in range((m - k) // 2 + 1))
            tot += xj ** k * g
        out.append(tot)
    return np.array(out)


def rnd_x(n, scale=1.0):
    return scale * (rng.normal(size=n) + 1j * rng.normal(size=n))


worst = 0
for n in range(2, 8):
    for _ in range(40):
        H = rng.uniform(-4, 4)
        x = rnd_x(n, 0.7)
        A, B = F_integral(x, H, n), E_formula(x, H, n)
        worst = max(worst, np.max(abs(A - B)) / (1 + np.max(abs(B))))
print("1. largest relative difference integral formula / E_k of the paper:", worst)


def real_jac(f, x, n, h=1e-6):
    """real Jacobian as a map R^{2n} -> C^{n-1}; column pairs (e_j, i e_j)"""
    cols = []
    for j in range(n):
        for d in (1, 1j):
            e = np.zeros(n, complex)
            e[j] = d
            cols.append((f(x + h * e) - f(x - h * e)) / (2 * h))
    return np.array(cols).T  # shape (n-1, 2n), complex


def apply(J, v):
    c = np.empty(2 * len(v))
    c[0::2], c[1::2] = v.real, v.imag
    return J @ c


def det_on(J, B):
    """determinant with respect to the real bases b_1, i b_1, ... (columns of B) and e_1, i e_1, ..."""
    m = B.shape[1]
    M = np.empty((2 * m, 2 * m))
    for i in range(m):
        for q, d in enumerate((1, 1j)):
            w = apply(J, d * B[:, i])
            M[0::2, 2 * i + q], M[1::2, 2 * i + q] = w.real, w.imag
    return np.linalg.det(M)


bad = 0
cnt = 0
worstker = 0
for n in range(2, 7):
    m = n - 1
    for _ in range(30):
        H = -1 + rng.choice([0.0, rng.exponential(1.0)])
        r = math.exp(rng.normal())
        perm = rng.permutation(n)
        t = rng.uniform(0, 2 * np.pi)
        x = r * np.exp(1j * (t + 2 * np.pi * perm / n))
        scale = np.array([r ** k * (1 + H + r * r) ** (m - k) for k in range(1, n)])
        f = lambda y: E_formula(y, H, n) / scale
        J = real_jac(f, x, n, h=1e-5 * r)
        # kernel contains x and i x
        ker = max(np.max(abs(apply(J, x))), np.max(abs(apply(J, 1j * x)))) / (np.max(abs(J)) * r)
        worstker = max(worstker, ker)
        # orthogonal complement (paper)
        Q, _r = np.linalg.qr(np.column_stack([x, rng.normal(size=(n, m)) + 1j * rng.normal(size=(n, m))]))
        d0 = det_on(J * r, Q[:, 1:])
        # random complement (Lean): any injective psi whose image does not contain x
        B = rng.normal(size=(n, m)) + 1j * rng.normal(size=(n, m))
        d1 = det_on(J * r, B)
        # without the sign (-1)^k
        D = np.diag([(-1.0) ** k for k in range(1, n)])
        d2 = det_on(D @ J * r, B)
        cnt += 1
        if not (d0 > 0 and d1 > 0 and d2 > 0 and abs(d1 - d2) < 1e-6 * abs(d1)):
            bad += 1
print("2. |dF(x)[x]|, |dF(x)[ix]| relative to the size of dF:", worstker)
print("   regular n-gons tested:", cnt, " with a determinant that is not positive or depends on the sign convention:", bad)


def dist_Rn(x, n):
    best = 0
    for p in itertools.permutations(range(1, n)):
        s = x[0] + sum(x[j + 1] * np.exp(-2j * np.pi * p[j] / n) for j in range(n - 1))
        best = max(best, abs(s) ** 2)
    return math.sqrt(max(0.0, np.sum(abs(x) ** 2) - best / n))


def quotient(x, H, n):
    m = n - 1
    nx = math.sqrt(np.sum(abs(x) ** 2))
    E = E_formula(x, H, n)
    s = sum(abs(E[k - 1]) ** 2 / (nx ** (2 * k) * (1 + H + nx ** 2) ** (2 * (m - k))) for k in range(1, n))
    return dist_Rn(x, n) / (nx * math.sqrt(s))


for n in range(2, 6):
    mx = 0
    for _ in range(3000 if n < 5 else 1200):
        kind = rng.integers(3)
        size = 10 ** rng.uniform(-4, 4)
        s1 = 10 ** rng.uniform(-6, 6) if rng.random() < 0.85 else 0.0  # s1 = 1 + H
        if kind == 0:
            x = rnd_x(n)
        elif kind == 1:  # close to a regular n-gon
            x = np.exp(2j * np.pi * rng.permutation(n) / n) + 10 ** rng.uniform(-4, 0) * rnd_x(n)
        else:  # some points at the origin
            x = rnd_x(n) * (rng.random(n) < 0.5)
            if not np.any(x):
                continue
        x = x * size / math.sqrt(np.sum(abs(x) ** 2))
        mx = max(mx, quotient(x, s1 - 1, n))
    print("3. n =", n, " largest quotient dist / (|x| sqrt(sum)) over 1+H in {0} u [1e-6,1e6], |x| in [1e-4,1e4]:", round(mx, 4))
