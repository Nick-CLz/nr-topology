# n = 11: is there a choice of v_1..v_m with W > 0?  W is concave in s_k = v_k^2, so cutting planes give an upper bound for max_s min_{tau,theta} W/tau^2.
# Also: a check of the concavity statement, and n = 10 as a control (there the value must be positive).
import numpy as np, time, sys
from scipy.optimize import linprog
t0 = time.time()
rng = np.random.default_rng(3)
# convexity of s -> s (2 - a/s)^j on s >= a
for _ in range(2000):
    a = rng.uniform(.1, 50); j = rng.integers(1, 12); s = a + rng.exponential(20, 3); s.sort(); f = lambda s: s * (2 - a / s) ** j
    lam = (s[1] - s[0]) / (s[2] - s[0]); assert f(s[1]) <= (1 - lam) * f(s[0]) + lam * f(s[2]) + 1e-9 * f(s[2])
def setup(n):
    m = n - 1; k = np.arange(1, n); c = 1 - k / n; d2 = (m - k) ** 2.
    th = np.unique(np.concatenate([np.linspace(0, np.pi, 1201), 2 * np.pi * np.arange(1, n // 2 + 1) / n, [np.pi]])); tau = np.concatenate([[1e-4], np.geomspace(.01, 6 / 1.0, 160)]) 
    tau = tau[tau * m < 45]; return m, k, c, d2, th, tau
def rest(z2):                                       # (cosh z - 1 - z^2/2)/(z^4) as a function of z^2, stable
    z = np.sqrt(z2); small = z2 < .25; out = np.empty_like(z)
    zs = z2[small]; out[small] = 1 / 24 + zs / 720 + zs ** 2 / 40320 + zs ** 3 / 3628800 + zs ** 4 / 479001600
    zb = z[~small]; out[~small] = (np.cosh(zb) - 1 - zb ** 2 / 2) / zb ** 4
    return out
def W_all(n, s, S):                                 # W/tau^2 on the grid and the gradient with respect to s at chosen points
    m, k, c, d2, th, tau = S; de2 = d2 * (2 - d2 / s); C = np.cos(np.outer(th, k)); neg = np.maximum(-C, 0)
    Fn = np.maximum(1 + 2 * C @ c, 0); T2 = tau ** 2
    R = rest(np.outer(T2, de2)) * T2[:, None] * de2[None, :]                    # sum_{i>=2} tau^{2i-2} delta^{2i-2}/(2i)!
    base = rest(T2 * m * m) * T2 * m ** 4
    P1 = (m * m + 2 * C @ (c * s)) / 2
    W = Fn[None, :] / T2[:, None] + P1[None, :] + base[:, None] - 2 * (R * (c * s)[None, :]) @ neg.T
    return W, C, neg, R
def grad(n, s, S, it, ih, C, neg):
    m, k, c, d2, th, tau = S; h = 1e-5 * s
    def term(sv): de2 = d2 * (2 - d2 / sv); return rest(tau[it] ** 2 * de2) * tau[it] ** 2 * de2 * sv
    dg = (term(s + h) - term(s)) / h
    return c * C[ih] - 2 * c * dg * neg[ih]
for n in (9, 10, 11, 12):
    S = setup(n); m, k, c, d2, th, tau = S; lo = np.maximum(d2, 1e-6); s = lo * 1.02 + .01; rows = []; rhs = []; best = -np.inf; ub = np.inf
    for itn in range(400):
        W, C, neg, R = W_all(n, s, S); val = W.min(); best = max(best, val)
        mth = W.min(0); idx = [i for i in range(len(th)) if (i == 0 or mth[i] <= mth[i - 1]) and (i == len(th) - 1 or mth[i] <= mth[i + 1])]
        for ih in sorted(idx, key=lambda i: mth[i])[:8]:
            it = int(W[:, ih].argmin()); g = grad(n, s, S, it, ih, C, neg); rows.append(np.append(-g, 1.)); rhs.append(W[it, ih] - g @ s)
        r = linprog(np.append(np.zeros(m), -1.), A_ub=np.array(rows), b_ub=np.array(rhs), bounds=[(l, 6. * m * m) for l in lo] + [(-1e4, 1e4)], method='highs'); assert r.status == 0
        ub = -r.fun
        if ub - best < 1e-3 or (n == 11 and ub < -1e-3 and itn > 60): break
        s = .5 * s + .5 * r.x[:m] if itn % 2 else r.x[:m]
        s = np.maximum(s, lo)
    print(f'n={n}: max over v of min W/tau^2 lies in [{best:.5f}, {ub:.5f}] (grid of tau, theta); iterations {itn+1}; {time.time()-t0:.1f}s; v^2 = {np.round(s,2)}', flush=True)
