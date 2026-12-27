"""Checker L1-many-n, script 2: the construction of part (ii), rebuilt for n = 5,...,12.

For every n: explicit epsilon, explicit integer a (the smallest one that works on a small grid of epsilon),
interval-arithmetic certificate that among tilde T_1(k),...,tilde T_N(k) one is > 0 and one is < 0 for every k,
explicit c_j(k) > 0, and then a direct evaluation of
      E_k(x) = sum_j x_j^k g_k(|x_j|^2),   g_k(tau) = sum_j c_j(k) tau^(p_j),
from the n complex coordinates x_j only (|x_j|^2 is computed from the coordinate, g_k as a polynomial).
"""
import math
from mpmath import mp, mpf, mpc, iv

DPS = 160
mp.dps = DPS
iv.dps = 60


def angle_sets(n, eps, ctx):
    """list of sets; every set is a list of angles (ctx numbers)"""
    pi = ctx.pi
    if n == 6:
        return [[pi / 2 + eps, -(pi / 2 + eps)], [pi / 4, -pi / 4], [ctx.mpf(0)], [ctx.mpf(0)]]
    M = n // 2
    if n % 2:
        th = [(2 * l - 1) * pi / n for l in range(1, M + 1)]
    else:
        th = [2 * l * pi / n for l in range(1, M)]
    t1, t2 = th[0], th[1]
    th[0], th[1] = t1 + eps * ctx.sin(t2), t2 - eps * ctx.sin(t1)
    pairs = [[t, -t] for t in th]
    return pairs + [[pi]] if n % 2 else [[ctx.mpf(0)]] + pairs + [[pi]]


# ---------- quick search in double precision
class F:                      # tiny context for floats
    pi = math.pi
    sin = staticmethod(math.sin)
    mpf = staticmethod(float)


def tildeT_float(sets, n, a):
    N = len(sets)
    out = []
    for k in range(1, n):
        s = [sum(math.cos(k * t) for t in S) for S in sets]
        row = []
        for j in range(1, N + 1):
            v = 0.0
            for l in range(1, N + 1):
                if l == 1:
                    w = 1.0
                else:
                    ex = 0.5 * k * a ** (-2.0 * (N - l + 1))
                    if j < N:
                        ex += float(a) ** (2 * (l - j) - 1)
                    w = math.exp(-ex) if ex < 700 else 0.0
                v += w * s[l - 1]
            row.append(v)
        out.append(row)
    return out


def margin(rows):
    return min(min(max(r), -min(r)) for r in rows)


def search(n):
    best = None
    for i in range(1, 61):
        eps = i / 200.0 if n != 6 else i / 1000.0
        sets = angle_sets(n, eps, F)
        for a in range(2, 200):
            if best and a > best[0]:
                break
            m = margin(tildeT_float(sets, n, a))
            if m > 1e-6 and (best is None or a < best[0] or (a == best[0] and m > best[2])):
                best = (a, i, m)
                break
    return best


def run(n, a, eps_frac, show=False):
    # --- interval certificate
    eps_i = iv.mpf(eps_frac[0]) / eps_frac[1]
    setsi = angle_sets(n, eps_i, iv)
    N = len(setsi)
    assert sum(len(S) for S in setsi) == n
    p = [a ** (2 * (N - j) + 1) for j in range(1, N)] + [0]
    pos, neg = {}, {}
    worst = None
    for k in range(1, n):
        s = [sum((iv.cos(k * t) for t in S), iv.mpf(0)) for S in setsi]
        for j in range(1, N + 1):
            v = iv.mpf(0)
            for l in range(1, N + 1):
                if l == 1:
                    w = iv.mpf(1)
                else:
                    # r_l^(k+2p_j) = exp(-(k+2p_j)/2 * a^(-2(N-l+1)))
                    w = iv.exp(-iv.mpf(k + 2 * p[j - 1]) / (2 * a ** (2 * (N - l + 1))))
                v += w * s[l - 1]
            if v.a > 0 and (k not in pos or v.a > pos[k][1]):
                pos[k] = (j, v.a)
            if v.b < 0 and (k not in neg or -v.b > neg[k][1]):
                neg[k] = (j, -v.b)
        assert k in pos and k in neg, (n, k)
        m = min(pos[k][1], neg[k][1])
        worst = m if worst is None else min(worst, m)

    # --- explicit c_j(k) > 0 in high precision
    eps = mpf(eps_frac[0]) / eps_frac[1]
    sets = angle_sets(n, eps, mp)
    r = [mpf(1)] + [mp.exp(-mpf(1) / (2 * a ** (2 * (N - l + 1)))) for l in range(2, N + 1)]
    assert all(u > v for u, v in zip(r, r[1:]))
    c = {}
    for k in range(1, n):
        s = [mp.fsum(mp.cos(k * t) for t in S) for S in sets]
        tT = [mp.fsum(mp.power(r[l], k + 2 * p[j]) * s[l] for l in range(N)) for j in range(N)]
        S = mp.fsum(tT)
        cc = [mpf(1)] * N
        if S > 0:
            j = neg[k][0] - 1
            cc[j] = 1 + S / (-tT[j])
        elif S < 0:
            j = pos[k][0] - 1
            cc[j] = 1 + (-S) / tT[j]
        assert all(v >= 1 for v in cc)
        c[k] = cc

    # --- the point x and the direct evaluation of E_k
    x = [r[l] * mpc(mp.cos(t), mp.sin(t)) for l in range(N) for t in sets[l]]
    assert len(x) == n
    rel = mpf(0)
    for k in range(1, n):
        val, scale = mpc(0), mpf(0)
        for z in x:
            tau = z.real ** 2 + z.imag ** 2
            g = mp.fsum(cj * mp.power(tau, pj) for cj, pj in zip(c[k], p))
            term = z ** k * g
            val += term
            scale += abs(term)
        rel = max(rel, abs(val) / scale)
    # distance of x to the labelled regular n-gons, for n != 6 with the natural labelling (least squares over C)
    if n % 2:
        M = n // 2
        th = [(2 * l - 1) * mp.pi / n for l in range(1, M + 1)]
        reg = [q for t in th for q in (t, -t)] + [mp.pi]
    elif n != 6:
        M = n // 2
        th = [2 * l * mp.pi / n for l in range(1, M)]
        reg = [mpf(0)] + [q for t in th for q in (t, -t)] + [mp.pi]
    else:
        reg = None
    dist = None
    if reg:
        u = [mp.expjpi(t / mp.pi) for t in reg]
        lam = mp.fsum(z * mp.conj(w) for z, w in zip(x, u)) / n
        dist = mp.sqrt(mp.fsum(abs(z - lam * w) ** 2 for z, w in zip(x, u))) / mp.sqrt(mp.fsum(abs(z) ** 2 for z in x))
    cmax = max(max(v) for v in c.values())
    print("n=%2d N=%d eps=%d/%d a=%d deg g_k=a^%d=%.3g  certified min margin %.3g  max_k |E_k|/sum|terms| = %s"
          "  c_j(k) in [1, %.4g]  max|x|/min|x|-1 = %.3g%s"
          % (n, N, eps_frac[0], eps_frac[1], a, 2 * N - 1, float(p[0]), float(worst), mp.nstr(rel, 3),
             float(cmax), float(max(abs(z) for z in x) / min(abs(z) for z in x) - 1),
             "" if dist is None else "  dist(x,R_n)/|x| = %.4g" % float(dist)))
    assert rel < mpf(10) ** (-(DPS - 60))
    if show:
        print("   angles of the sets:", [[mp.nstr(t, 25) for t in S if t >= 0] for S in sets], "(together with their negatives)")
        print("   radii:", [mp.nstr(v, 25) for v in r])
        print("   exponents p_j:", p)
        for k in range(1, n):
            print("   k=%d  c_j(k) = %s" % (k, [mp.nstr(v, 25) for v in c[k]]))
    return float(worst)


if __name__ == "__main__":
    print("smallest a on the epsilon grid (doubles), then certificate in interval arithmetic and direct evaluation with %d digits" % DPS)
    for n in range(5, 13):
        a, i, m = search(n)
        den = 200 if n != 6 else 1000
        run(n, a, (i, den), show=(n in (5, 6, 8)))
    print("\nzeros close to a regular n-gon (n != 6): epsilon = 10^-q, a = 10^(q+1)")
    for n in (5, 7, 8, 9, 10, 11, 12):
        for q in (2, 3, 4):
            run(n, 10 ** (q + 1), (1, 10 ** q))
    print("\nALL CHECKS PASSED")
