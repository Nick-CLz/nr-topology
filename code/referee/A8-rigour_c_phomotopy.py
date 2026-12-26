# Referee A8-rigour (c): a homotopy that starts from GENUINE non-polygonal solutions and could reach a counterexample.
#
# System S(n,p), H = 0, real power p > 0:   E_k = sum_j F_k(log r_j) e^{i k theta_j} = 0,  k = 1..n-1,
#     F_k(s) = e^{p s} u_p(|s|;k),   u_p(y;k) = e^{(p-k) y} 2F1(-p, k-p; k+1; e^{-2y}) > 0   (positive normalisation of the k-th mode).
# p = n-1 is the Nikolov-Rafailov system.  At p = 0:  F_k(s) = e^{-k|s|}, and  x_j = rho^{+-1} omega^j  (independent signs!) are solutions
# that are not polygons.  They are nondegenerate, so they continue to p > 0: rigidity is FALSE for small p.
# We ascend p on the 2-dimensional surface of non-polygonal solutions (projected gradient + Newton corrector) and record how far they get.
# If a branch reached p = n-1 the theorem would be refuted.
#
# Usage: python3 A8-rigour_c_phomotopy.py n [seed_lo seed_hi]     (NUMERICAL, double precision; residuals printed)
import sys, time, itertools
import numpy as np
from scipy.special import hyp2f1


def FdF(p, S, n):
    """F_k(s_j), dF_k/ds, arrays (n-1, len S)"""
    k = np.arange(1, n)[:, None].astype(float)
    y = np.abs(S)[None, :]
    z = np.exp(-2 * y)
    A = hyp2f1(-p, k - p, k + 1, z)
    B = (-p) * (k - p) / (k + 1) * hyp2f1(1 - p, k - p + 1, k + 2, z)
    e = np.exp((p - k) * y + p * S[None, :])
    u, du = e * A, e * ((p - k) * A - 2 * z * B)
    return u, p * u + np.sign(S)[None, :] * du


def residual(X, n):
    s, th, p = X[:n], X[n:2 * n], X[-1]
    F, _ = FdF(p, s, n)
    k = np.arange(1, n)[:, None]
    E = (F * np.exp(1j * k * th[None, :])).sum(1) / F.sum(1)
    return np.concatenate([E.real, E.imag])


def jac(X, n):
    s, th, p = X[:n], X[n:2 * n], X[-1]
    F, dF = FdF(p, s, n)
    k = np.arange(1, n)[:, None]
    ph = np.exp(1j * k * th[None, :])
    nrm = F.sum(1)[:, None]
    Js = dF * ph / nrm
    Jt = 1j * k * F * ph / nrm
    e = 1e-6
    Fp, _ = FdF(p + e, s, n)
    Fm, _ = FdF(p - e, s, n)
    Jp = (((Fp - Fm) / (2 * e)) * ph).sum(1, keepdims=True) / nrm
    J = np.hstack([Js, Jt, Jp])
    return np.vstack([J.real, J.imag])


def correct(X, n, it=12, fixp=False):
    gauge = np.concatenate([np.zeros(n), np.ones(n), [0.0]])
    for _ in range(it):
        R = residual(X, n)
        if not np.all(np.isfinite(R)):
            return X, np.inf
        if np.abs(R).max() < 1e-13:
            break
        J = np.vstack([jac(X, n), gauge])
        if fixp:
            J = np.vstack([J, np.eye(2 * n + 1)[-1]])
            R = np.concatenate([R, [0, 0]])
        else:
            R = np.concatenate([R, [0]])
        X = X - np.linalg.lstsq(J, R, rcond=1e-12)[0]
    return X, np.abs(residual(X, n)).max()


def nonpolygon(X, n):
    s, th = X[:n], np.sort(np.mod(X[n:2 * n], 2 * np.pi))
    gaps = np.diff(np.concatenate([th, [th[0] + 2 * np.pi]]))
    return max(np.ptp(s), np.abs(gaps - 2 * np.pi / n).max())


def ascend(n, sig, a, p0=0.03, tmax=25.0, verbose=False):
    X = np.concatenate([a * np.array(sig, float), 2 * np.pi * np.arange(n) / n, [0.0]])
    for p in np.linspace(p0 / 6, p0, 6):
        X[-1] = p
        X, r = correct(X, n, fixp=True)
        if r > 1e-10:
            return None
    if nonpolygon(X, n) < 1e-3:
        return None
    pmax, Xb, h, why = X[-1], X.copy(), 0.05, "steps"
    gauge = np.concatenate([np.zeros(n), np.ones(n), [0.0]])
    t0 = time.time()
    while time.time() - t0 < tmax:
        J = np.vstack([jac(X, n), gauge])
        U, sv, Vt = np.linalg.svd(J)
        N = Vt[2 * n - 1:]                       # tangent plane of the solution surface (dimension 2)
        t = N.T @ N[:, -1]
        nt = np.linalg.norm(t)
        if nt < 1e-5:
            why = "critical point of p"
            break
        ok = False
        while h > 1e-7:
            Y, r = correct(X + h * t / nt, n, it=8)
            if r < 1e-11 and Y[-1] > X[-1] and np.linalg.norm(Y - X) < 2.5 * h:
                ok = True
                break
            h /= 2
        if not ok:
            why = "step collapse"
            break
        X = Y
        if nonpolygon(X, n) < 2e-3:
            why = "merges with a polygon"
            break
        if X[-1] > pmax:
            pmax, Xb = X[-1], X.copy()
        if np.abs(X[:n]).max() > 40:
            why = "escapes: |log r| > 40"
            break
        if X[-1] > n - 1 + 0.2:
            why = "REACHED p = n-1"
            break
        h = min(1.6 * h, 0.4)
    return pmax, why, Xb, np.abs(residual(Xb, n)).max()


def necklaces(n):
    seen, out = set(), []
    for s in itertools.product((1, -1), repeat=n):
        if abs(sum(s)) == n:
            continue
        orb = {tuple(q[(i + r) % n] for i in range(n)) for q in (s, s[::-1]) for r in range(n)}
        c = max(orb)
        if c not in seen:
            seen.add(c)
            out.append(c)
    return out


if __name__ == "__main__":
    n = int(sys.argv[1])
    pats = necklaces(n)
    jobs = [(s, a) for s in pats for a in (0.15, 0.5, 1.0, 2.0)]
    lo, hi = (int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else (0, len(jobs))
    best = None
    stat = {}
    T0 = time.time()
    done = 0
    for s, a in jobs[lo:hi]:
        if time.time() - T0 > 50:
            break
        R = ascend(n, s, a, tmax=8.0)
        done += 1
        if R is None:
            stat["no start"] = stat.get("no start", 0) + 1
            continue
        pm, why, X, r = R
        stat[why] = stat.get(why, 0) + 1
        if best is None or pm > best[0]:
            best = (pm, why, X, r, s, a)
    pm, why, X, r, s, a = best
    print(f"n={n} jobs {lo}:{hi} ({done} done of {len(jobs)}; {len(pats)} sign patterns): sup p reached = {pm:.6f}   [(n-1)/2 = {(n-1)/2}, theorem needs p >= {n-1}]"
          f"  end: {why}; residual {r:.1e}; pattern {''.join('+' if x>0 else '-' for x in s)}, a={a}")
    print("    log r:", np.round(np.sort(X[:n]), 3), " outcomes:", stat)
