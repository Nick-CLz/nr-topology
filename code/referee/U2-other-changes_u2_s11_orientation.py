# 1. The convention for the determinant: with the real basis e_1,ie_1,...,e_m,ie_m on one side and e_1..e_m,ie_1..ie_m on the other the sign changes by (-1)^{m(m-1)/2}.
# 2. Rotations and permutations of the regular n-gon do not change the sign in Lemma 8.1 (they are complex linear).
# 3. Lemma 8.6: the identity with -2|U_k|^2; Lemma 8.7: both bounds for random sums (own quadrature).
import numpy as np
rng = np.random.default_rng(5)
def real(A, B, order='ii'):                          # real matrix of v -> A v + B conj(v)
    m = A.shape[0]; M = np.zeros((2 * m, 2 * m))
    for j in range(m):
        for part, z in enumerate((1, 1j)):
            w = A[:, j] * z + B[:, j] * np.conj(z)
            M[0::2, 2 * j + part] = w.real; M[1::2, 2 * j + part] = w.imag
    return M
for m in range(1, 7):
    A = rng.normal(size=(m, m)) + 1j * rng.normal(size=(m, m)); M = real(A, 0 * A); assert np.linalg.det(M) > 0 and abs(np.linalg.det(M) - abs(np.linalg.det(A)) ** 2) < 1e-9 * abs(np.linalg.det(M))
    perm = list(range(0, 2 * m, 2)) + list(range(1, 2 * m, 2)); s = np.sign(np.linalg.det(M[:, perm])); assert s == (-1) ** (m * (m - 1) // 2)
print('mixed ordering of the real bases changes the sign by (-1)^{m(m-1)/2}: m = 1..6 confirmed')
for n in range(2, 8):
    m = n - 1; w = np.exp(2j * np.pi / n)
    for _ in range(60):
        R = np.exp(rng.normal()); t = R * R; g = rng.uniform(.2, 3, m); gp = rng.uniform(0, 5, m) * (rng.random(m) < .8); k = np.arange(1, m + 1)
        x = R * np.exp(1j * rng.uniform(0, 6.3)) * w ** rng.permutation(n)
        A = np.array([k[i] * g[i] * x ** (k[i] - 1) + gp[i] * np.conj(x) * x ** k[i] for i in range(m)]); B = np.array([gp[i] * x ** (k[i] + 1) for i in range(m)])
        assert np.abs(A @ x + B @ np.conj(x)).max() < 1e-9 * max(1, R ** n) * 50 and np.abs(A @ (1j * x) + B @ np.conj(1j * x)).max() < 1e-9 * max(1, R ** n) * 50
        # an orthonormal complex basis of x^perp
        Q = np.linalg.svd(np.conj(x)[None, :])[2][1:].conj().T; assert np.abs(np.conj(x) @ Q).max() < 1e-9 * R
        M = real(A @ Q, B @ np.conj(Q)); assert np.linalg.det(M) > 0
print('Lemma 8.1: positive determinant for 60 random cases each, n = 2..7 (random rotation, labelling, radius, g_k, g_k\')')
for _ in range(200):
    n = rng.integers(2, 9); k = rng.integers(1, n); th = rng.uniform(0, 6.3, n); f = rng.uniform(.1, 3, n); u = rng.normal(size=n); e = np.exp(1j * k * th)
    lhs = sum(f[i] * f[j] * (u[i] - u[j]) ** 2 * np.cos(k * (th[i] - th[j])) for i in range(n) for j in range(n)); E = (f * e).sum(); U = (f * u * e).sum(); Bq = (f * u * u * e).sum()
    assert abs(lhs - (2 * (Bq * np.conj(E)).real - 2 * abs(U) ** 2)) < 1e-9
gx, gw = np.polynomial.legendre.leggauss(200); mn = [9, 9]
for _ in range(3000):
    d = rng.uniform(.3, 6); v = d * (1 if rng.random() < .4 else 1 + rng.exponential(.7)); J = rng.integers(1, 6); lam = rng.uniform(-d, d, J); lam[0] = d * rng.choice([-1, 1]); A = np.exp(rng.normal(0, 2, J))
    if J == 1 and v == d: continue
    s = rng.uniform(-1, 1); tau = rng.uniform(.01, 2.5) / d; t = s + tau; ph = lambda x: np.exp(np.outer(x, lam)) @ A; dp = lambda x: np.exp(np.outer(x, lam)) @ (A * lam)
    xx = s + tau * (gx + 1) / 2; P = ph(xx); du = tau / 2 * (gw * np.sqrt(np.maximum(v * v * P * P - dp(xx) ** 2, 0)) / P ** 2).sum(); a, b = ph(np.array([t]))[0], ph(np.array([s]))[0]
    mid = a / b + b / a + a * b * du * du; de = d * np.sqrt(2 - d * d / v ** 2); up = 2 + 2 * v * v / de ** 2 * (np.cosh(de * tau) - 1); lo = 2 + (v * tau) ** 2
    mn[0] = min(mn[0], (mid - lo) / (v * tau) ** 2); mn[1] = min(mn[1], (up - mid) / (v * tau) ** 2)
print('Lemma 8.6 identity ok; Lemma 8.7: smallest relative margins', mn); assert min(mn) > -1e-6
