"""L2-small-n-first, script 5: exhaustive check, independent of the case analysis of the text.

Statement tested (this is what the proof of part (i) really shows; the weights for different k are independent):
  n = 3, 4; |z_j| = 1; for every k = 1..n-1 there are weights 0 < w1(k) <= ... <= wn(k) with sum_j w_j(k) z_j^k = 0
  ==>  z_1..z_n are the vertices of a regular n-gon.

Certificate.  Put T_i = z_n^k + z_{n-1}^k + ... (i terms).  By Abel summation an ordered positive solution for k is a
relation sum_i c_i T_i = 0 with c_n > 0 and the other c_i >= 0.  So the k-equation has no such solution if there is a
direction u with Re(conj(u) T_i) >= 0 for all i and > 0 for i = n.  For a cell of the parameter box we compute, for each
i, an arc of directions u that work for ALL points of the cell (exact bounds for the change of T_i on the cell) and
test whether the arcs have a common point; one k with a common point excludes the cell.  Other cells are subdivided.
Only rounding errors (about 1e-13) separate this from a proof; arcs must overlap by more than 1e-9 degrees.
The cells which are left at the end must be close to regular polygons.
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '1'                              # one core
import numpy as np

deg = np.pi / 180


def wrap(t):
    t = np.mod(t + 180.0, 360.0) - 180.0
    return np.where(t <= -180.0, 180.0, t)


def common(centers, halfs, valid):
    """do the arcs centers[i] +- halfs[i] (degrees, halfs <= 90, halfs[0] < 90) have a common piece?"""
    c0 = centers[0]
    lo = -halfs[0]
    hi = halfs[0].copy()
    for c, h in zip(centers[1:], halfs[1:]):
        d = wrap(c - c0)
        lo = np.maximum(lo, d - h)
        hi = np.minimum(hi, d + h)
    return valid & (hi - lo > 1e-9)


def ball_arc(s, r):
    """directions u with Re(conj(u) t) > 0 for all |t - s| <= r : center, half width, validity"""
    a = abs(s)
    ok = a > r
    h = np.degrees(np.arccos(np.where(ok, r / np.where(a > 0, a, 1), 1.0)))
    return np.degrees(np.angle(s)), h, ok


def excluded4(al, de, De, h, k):
    """n = 4, cells with centre (al, de, De) and half width h (degrees); cos(k al) has constant sign on each cell"""
    H = k * h * deg
    ca, sa = np.cos(k * al * deg), abs(np.sin(k * al * deg))
    cd, sd = np.cos(k * de * deg), abs(np.sin(k * de * deg))
    sg = (-1) ** k
    # T_1 = e^{-ik al}: exact arc
    c1, h1 = -k * al, 90.0 - k * h
    # T_2 = 2 cos(k al): real with constant sign on the cell
    lo, hi = np.cos(k * (al - h) * deg), np.cos(k * (al + h) * deg)
    pos, neg = np.minimum(lo, hi) > -1e-12, np.maximum(lo, hi) < 1e-12
    c2 = np.where(pos, 0.0, 180.0)
    ok = pos | neg
    da = 2 * (sa * H + H * H / 2)                               # |2cos(k a) - 2cos(k al)|
    T3 = 2 * ca + sg * np.exp(1j * k * (De - de) * deg)
    c3, h3, ok3 = ball_arc(T3, da + 2 * H)
    T4 = 2 * ca + sg * 2 * cd * np.exp(1j * k * De * deg)
    c4, h4, ok4 = ball_arc(T4, da + 2 * (sd * H + H * H / 2) + 2 * abs(cd) * H)
    full = lambda x: np.full(al.shape, x, float)
    return common([c1, c2, c3, c4], [full(h1), full(90.0), h3, h4], ok & ok3 & ok4)


def excluded3(a, b, h, k):
    """n = 3: z3 = 1, z2 = e^{ia}, z1 = e^{ib}"""
    H = k * h * deg
    z2, z1 = np.exp(1j * k * a * deg), np.exp(1j * k * b * deg)
    T2 = 1 + z2
    T3 = T2 + z1
    c2, h2, ok2 = ball_arc(T2, H)
    c3, h3, ok3 = ball_arc(T3, 2 * H)
    zero = np.zeros_like(a)
    # T_1 = 1: directions |u| <= 90; use 90 - 1e-10 for the first arc
    return common([zero, c2, c3], [zero + 90 - 1e-10, h2, h3], ok2 & ok3)


# ------------------------------------------------------------------ n = 3
h = 7.5
g = np.arange(-180 + h, 180, 2 * h)
a, b = [x.ravel() for x in np.meshgrid(g, g, indexing='ij')]
print('n = 3: parameters (a, b) in [-180,180]^2, z = (e^{ib}, e^{ia}, 1); equations k = 1, 2')
for lev in range(12):
    ex = np.zeros(a.shape, bool)
    for k in (1, 2):
        ex |= excluded3(a, b, h, k)
    a, b = a[~ex], b[~ex]
    dist = np.minimum(np.maximum(abs(wrap(a - 120)), abs(wrap(b + 120))), np.maximum(abs(wrap(a + 120)), abs(wrap(b - 120))))
    if lev in (0, 3, 6, 9, 11):
        print(f'   level {lev:2d}, cell width {2*h:9.5f} deg: {len(ex):7d} cells tested, {len(a):6d} left; '
              f'largest distance of their centres from an equilateral triangle: {dist.max():.5f} deg')
    s = np.array([-1, 1]) * h / 2
    a, b = [np.concatenate([(x + dx) for dx, dy in [(p, q) for p in s for q in s]]) if w == 0 else
            np.concatenate([(x + dy) for dx, dy in [(p, q) for p in s for q in s]]) for w, x in enumerate((a, b))]
    h /= 2

# ------------------------------------------------------------------ n = 4
SQ = [(45, 45, 0), (45, -45, 0)] + [(90, d, D) for d in (90, -90) for D in (90, -90)]


def dist_square(al, de, De):
    return np.min([np.maximum(np.maximum(abs(al - x), abs(de - y)), abs(wrap(De - t))) for x, y, t in SQ], axis=0)


def run4(ks, box, levels, label):
    (a0, a1), (d0, d1), (D0, D1) = box
    h = 7.5
    al, de, De = [x.ravel() for x in np.meshgrid(np.arange(a0 + h, a1, 2 * h), np.arange(d0 + h, d1, 2 * h),
                                                 np.arange(D0 + h, D1, 2 * h), indexing='ij')]
    print(f'n = 4, {label}')
    tot = 0
    for lev in range(levels):
        ex = np.zeros(al.shape, bool)
        for k in ks:
            r = ~ex
            ex[r] = excluded4(al[r], de[r], De[r], h, k)
        tot += len(ex)
        al, de, De = al[~ex], de[~ex], De[~ex]
        if len(al) == 0:
            print(f'   level {lev:2d}, cell width {2*h:9.5f} deg: {len(ex):8d} cells tested, none left')
            break
        ds = dist_square(al, de, De)
        print(f'   level {lev:2d}, cell width {2*h:9.5f} deg: {len(ex):8d} cells tested, {len(al):7d} left; '
              f'largest distance of their centres from a square: {ds.max():.5f} deg')
        if len(al) > 3_000_000:
            print('   (stopped: too many cells)')
            break
        s = np.array([-1, 1]) * h / 2
        off = [(p, q, r) for p in s for q in s for r in s]
        al = np.concatenate([al + o[0] for o in off])
        de, De = np.concatenate([de + o[1] for o in off]), np.concatenate([De + o[2] for o in off])
        h /= 2
    return tot


# ------------------------------------------------------------------ validation of the certificate by a second method
def feasible_cone(al, de, De, k, order=(3, 2, 1, 0)):
    """second method: enumerate the extreme rays of { c >= 0 : sum c_i T_i = 0 }; is there one with c_n > 0 ?"""
    z = np.array([-np.exp(1j * (De + de) * deg), -np.exp(1j * (De - de) * deg), np.exp(1j * al * deg), np.exp(-1j * al * deg)]) ** k
    T = np.cumsum(z[list(order)], axis=0)
    cr = lambda u, v: u.real * v.imag - u.imag * v.real
    out = np.zeros(al.shape, bool)
    for (i, j) in ((0, 1), (0, 2), (1, 2)):
        ci, cj, cn = cr(T[j], T[3]), cr(T[3], T[i]), cr(T[i], T[j])
        out |= ((ci >= 0) & (cj >= 0) & (cn > 0)) | ((ci <= 0) & (cj <= 0) & (cn < 0))
    return out


def validate():
    rng = np.random.default_rng(777)
    m = 1_000_000
    al, de, De = rng.uniform(0, 90, m), rng.uniform(-90, 90, m), rng.uniform(-180, 180, m)
    m2 = m // 2                                        # half of the points near the squares
    c = np.array(SQ, float)[rng.integers(0, len(SQ), m2)]
    sc = 10 ** rng.uniform(-2, 1.5, m2)
    al[:m2] = np.clip(c[:, 0] + sc * rng.normal(size=m2), 0, 90)
    de[:m2] = np.clip(c[:, 1] + sc * rng.normal(size=m2), -90, 90)
    De[:m2] = c[:, 2] + sc * rng.normal(size=m2)
    allf = np.ones(m, bool)
    for k in (1, 2, 3):
        f = feasible_cone(al, de, De, k)
        e = excluded4(al, de, De, 1e-10, k)
        allf &= f
        nei = ~f & ~e
        print(f'   k={k}: admissible by cone enumeration {f.sum():7d} of {m}; "excluded" by the certificate {e.sum():7d}; '
              f'both (must be 0): {(f & e).sum()}; neither: {nei.sum()}, of these with |cos k alpha| > 1e-9: '
              f'{(nei & (abs(np.cos(k * al * deg)) > 1e-9)).sum()}')
    print('   (points with cos k alpha = 0, here alpha = 90, are treated conservatively by the certificate: T_2 = 0 is read as T_2 >= 0)')
    print(f'   points admissible for k = 1, 2, 3 at the same time: {allf.sum()}')


def control(order2, label, levels=5):
    """negative control: same search with another order of the weights for k = 2; must leave many cells"""
    rng = np.random.default_rng(5)
    m = 2_000_000
    al, de, De = rng.uniform(0, 90, m), rng.uniform(-90, 90, m), rng.uniform(-180, 180, m)
    f = feasible_cone(al, de, De, 1) & feasible_cone(al, de, De, 2, order2) & feasible_cone(al, de, De, 3)
    d = dist_square(al, de, De)
    print(f'   control, {label}: {f.sum()} of {m} random points admissible for k=1,2,3, '
          f'largest distance from a square {d[f].max() if f.any() else 0:.1f} deg')


def near_squares():
    """random directions at small distances from the squares (cells left by the subdivision)"""
    rng = np.random.default_rng(99)
    for eps in (1.0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5):
        m = 300_000
        c = np.array(SQ, float)[rng.integers(0, len(SQ), m)]
        v = rng.normal(size=(m, 3))
        # directions also close to the coordinate planes and axes
        v *= 10.0 ** (-3 * rng.random((m, 3)) * (rng.random((m, 3)) < 0.5))
        v /= np.max(abs(v), axis=1)[:, None]
        al, de, De = (c + eps * v).T
        ok = (al >= 0) & (al <= 90)                    # for alpha = 90 only alpha <= 90 belongs to the normal form
        al, de, De = al[ok], de[ok], De[ok]
        f = feasible_cone(al, de, De, 1) & feasible_cone(al, de, De, 2) & feasible_cone(al, de, De, 3)
        print(f'   distance {eps:7.0e} deg from a square: {len(al)} points, admissible for k = 1, 2, 3: {f.sum()}')


def first_order():
    """First-order analysis at the squares (derived by hand, tested here), (al, de, De) = square + eps (a, d, D), eps -> 0.
      type A  (45, 45, 0):                  k=1 <=> a-d >= |D|;   k=3 <=> d-a >= |D|;   k=2 => a(a+d) <= 0
      type B  (45,-45, 0):                  k=1 <=> 0 <= -D <= a+d;  k=3 <=> 0 <= D <= -(a+d);
                                            k=2 <=> the numbers -a, d-a, d-3a-D do not all have the same strict sign
      type C  (90, 90,-90), (90,-90, 90):   a <= 0;  k=1 => a = 0;  k=2 => D = 0 and |d| <= |a|
      type D  (90, 90, 90), (90,-90,-90):   a <= 0;  k=3 => a = 0;  k=2 => D = 0 and |d| <= |a|
    In each case the conditions together force a = d = D = 0, so the squares are isolated."""
    rng = np.random.default_rng(12)
    m = 1_000_000
    for eps in (1e-2, 1e-3, 1e-4):
        v = rng.normal(size=(m, 3))
        v /= np.max(abs(v), axis=1)[:, None]
        a, d, D = v.T
        mx = lambda x: x.max(initial=0)
        # type A
        f = [feasible_cone(45 + eps * a, 45 + eps * d, eps * D, k) for k in (1, 2, 3)]
        e1 = mx(abs(abs(D) - (a - d))[f[0] != (a - d >= abs(D))])
        e3 = mx(abs(abs(D) - (d - a))[f[2] != (d - a >= abs(D))])
        e2 = mx(np.minimum(abs(a), abs(a + d))[f[1] & (a * (a + d) > 0)])
        print(f'   eps {eps:.0e} type A: largest distance of a mismatch from the predicted boundary: k=1 {e1:.1e}, k=2 {e2:.1e}, k=3 {e3:.1e}')
        # type B
        f = [feasible_cone(45 + eps * a, -45 + eps * d, eps * D, k) for k in (1, 2, 3)]
        p1, p3 = (D <= 0) & (-D <= a + d), (D >= 0) & (D <= -(a + d))
        q = np.array([-a, d - a, d - 3 * a - D])
        p2 = ~(np.all(q > 0, axis=0) | np.all(q < 0, axis=0))
        bd = lambda t: np.minimum(abs(D), abs(t))
        e1 = mx(bd(D + a + d)[f[0] != p1])
        e3 = mx(bd(D + a + d)[f[2] != p3])
        e2 = mx(np.min(abs(q), axis=0)[f[1] != p2])
        print(f'              type B: k=1 {e1:.1e}, k=2 {e2:.1e}, k=3 {e3:.1e}')
        a = -abs(a)
        for name, sq, kk in (('C', ((90, -90), (-90, 90)), 1), ('D', ((90, 90), (-90, -90)), 3)):
            ea = eD = ed = 0.0
            for d0, D0 in sq:
                f1 = feasible_cone(90 + eps * a, d0 + eps * d, D0 + eps * D, kk)
                # admissible points for k=2 are very thin (|D| = O(eps^2)): sample D accordingly
                Dt = D * eps ** 2 * 10
                f2 = feasible_cone(90 + eps * a, d0 + eps * d, D0 + eps * Dt, 2)
                f2b = feasible_cone(90 + eps * a, d0 + eps * d, D0 + eps * D, 2)
                ea, eD = max(ea, mx(abs(a)[f1])), max(eD, mx(abs(Dt)[f2]), mx(abs(D)[f2b]))
                ed = max(ed, mx((abs(d) - abs(a))[f2]))
            print(f'              type {name}: k={kk} admissible only with |a| <= {ea:.1e}; k=2 only with |D| <= {eD:.1e}, |d|-|a| <= {ed:.1e}')


if __name__ == '__main__':
    print('validation of the certificate')
    validate()
    print('negative controls (monotonicity is really used)')
    control((3, 2, 1, 0), 'same order for all k (as in the theorem)')
    control((0, 1, 2, 3), 'opposite order for k = 2')
    control((3, 2, 0, 1), 'w1 and w2 interchanged for k = 2')
    run4((1, 2, 3), ((0, 90), (-90, 90), (-180, 180)), 12, 'all parameters, equations k = 1, 2, 3')
    run4((1, 2), ((0, 45), (-90, 90), (-180, 180)), 12, 'region of (c), 0 <= alpha <= 45, equations k = 1, 2 only')
    run4((1, 2, 3), ((45, 90), (-45, 45), (-180, 180)), 12, 'region of (d), 45 <= alpha <= 90, |delta| <= 45, k = 1, 2, 3')
    run4((1, 2), ((45, 90), (-45, 45), (-180, 180)), 5, 'region of (d) with k = 1, 2 only (k = 3 is needed: cells must remain)')
    print('neighbourhoods of the squares')
    near_squares()
    print('first-order analysis at the squares')
    first_order()
