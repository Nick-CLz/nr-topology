"""L2-small-n-first, script 2: numerical checks of
  (A) the weights w_j(k) = |x_j|^k g_k(|x_j|^2): strictly increasing in |x_j|, also for
      functions g_k that are constant on intervals or vanish at 0;
  (B) the reduction to nonzero coordinates: a regular q-gon plus n-q zeros violates E_q;
  (C) n = 3: angles, orientation, arcs, weights proportional to sin 2A_j, opposite orders;
  (D) n = 4: existence of the normal form (alpha, delta, Delta) for every quadruple, in
      particular with coincident or antipodal points and delta = 90 degrees; effect of the
      complex conjugation; "square => regular 4-gon".
Random seeds are fixed.
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '1'                              # one core
import numpy as np

rng = np.random.default_rng(20261227)
deg = np.pi / 180


# ------------------------------------------------------------------ (A)
def random_g(rng):
    """random nondecreasing piecewise C^1 function on [0, 9], positive on (0,oo); flat pieces and g(0)=0 allowed.
    g = c + integral of a nonnegative continuous piecewise linear density."""
    knots = np.linspace(0, 9, 10)
    dens = rng.exponential(size=10) * (rng.random(10) < 0.5)        # many zeros -> flat pieces
    c = 0.0 if rng.random() < 0.3 else rng.exponential()
    if c == 0.0:
        dens[0] = rng.exponential() + 0.1                            # positive on (0,oo)

    def g(t):
        t = np.asarray(t, float)
        i = np.minimum((t).astype(int), 8)
        cum = np.concatenate([[0], np.cumsum((dens[1:] + dens[:-1]) / 2)])
        s = t - knots[i]
        return c + cum[i] + dens[i] * s + (dens[i + 1] - dens[i]) * s * s / 2
    return g


bad = 0
flat = 0
tot = 0
for _ in range(4000):
    g = random_g(rng)
    r = np.sort(rng.uniform(0, 3, 40))
    r = r[r > 1e-3]
    gv = g(r ** 2)
    flat += np.sum(np.diff(gv) == 0)
    for k in (1, 2, 3):
        w = r ** k * gv
        tot += len(w) - 1
        bad += np.sum(~(np.diff(w) > 0)) + np.sum(~(w > 0))
print(f'(A) {tot} neighbouring pairs |x_i|<|x_j|, among them {3*flat} with g_k(|x_i|^2)=g_k(|x_j|^2): '
      f'{bad} violations of 0 < w_i(k) < w_j(k)')

# ------------------------------------------------------------------ (B)
mn = np.inf
for _ in range(20000):
    n = rng.integers(3, 5)
    q = rng.integers(1, n)
    R = rng.uniform(0.2, 2.5)
    x = np.zeros(n, complex)
    x[:q] = R * np.exp(1j * (rng.uniform(0, 2 * np.pi) + 2 * np.pi * np.arange(q) / q))
    x = x[rng.permutation(n)]
    g = random_g(rng)
    # E_1..E_{q-1} vanish, E_q does not; q <= n-1, so E_q is one of the equations
    lower = max([abs(np.sum(x ** k * g(abs(x) ** 2))) for k in range(1, q)] + [0.0])
    assert lower < 1e-9 * max(1, R ** 3 * float(g(R * R)))
    val = abs(np.sum(x ** q * g(abs(x) ** 2)))
    ref = q * R ** q * float(g(R * R))
    assert abs(val - ref) < 1e-9 * max(1, ref)
    mn = min(mn, val / ref)
print(f'(B) 20000 regular q-gons with n-q zero coordinates (n=3,4; 1<=q<n): |E_q| = q R^q g_q(R^2) in all cases '
      f'(smallest quotient {mn:.12f})')


# ------------------------------------------------------------------ (C)
def arc_ccw(a, b):
    """length of the arc from a to b, counterclockwise, in [0, 2 pi)"""
    return np.mod(np.angle(b / a), 2 * np.pi)


N = 0
acute = 0
wa = wb = wc = wd = we = 0.0
order_bad = 0
for _ in range(100000):
    # random nondegenerate triangle with sides w1<=w2<=w3 (weights for k=1)
    w = np.sort(rng.uniform(0, 1, 3))
    if w[0] + w[1] <= w[2] * (1 + 1e-6):
        continue
    N += 1
    # directions from the law of cosines, computed independently of the text:
    # w1 z1 + w2 z2 + w3 z3 = 0
    phi = rng.uniform(0, 2 * np.pi)
    c12 = (w[2] ** 2 - w[0] ** 2 - w[1] ** 2) / (2 * w[0] * w[1])   # cos of the angle between z1 and z2
    s = rng.choice([-1, 1])
    z1 = np.exp(1j * phi)
    z2 = z1 * (c12 + 1j * s * np.sqrt(max(0, 1 - c12 ** 2)))
    z3 = -(w[0] * z1 + w[1] * z2) / w[2]
    assert abs(abs(z3) - 1) < 1e-7
    # interior angles opposite to the sides
    A = np.array([np.arccos((w[1] ** 2 + w[2] ** 2 - w[0] ** 2) / (2 * w[1] * w[2])),
                  np.arccos((w[0] ** 2 + w[2] ** 2 - w[1] ** 2) / (2 * w[0] * w[2])),
                  np.arccos((w[0] ** 2 + w[1] ** 2 - w[2] ** 2) / (2 * w[0] * w[1]))])
    assert A[0] <= A[1] + 1e-12 and A[1] <= A[2] + 1e-12
    z = np.array([z1, z2, z3])
    if np.imag(z2 / z1) < 0:                     # "after a complex conjugation, if necessary"
        z = np.conj(z)
    wa = max(wa, abs(z[1] - z[0] * np.exp(1j * (np.pi - A[2]))), abs(z[2] - z[1] * np.exp(1j * (np.pi - A[0]))),
             abs(z[0] - z[2] * np.exp(1j * (np.pi - A[1]))))
    # arcs between the squares; the arc between z_i^2 and z_j^2 that does not contain z_l^2 has length 2A_l
    u = z ** 2
    wb = max(wb, abs(arc_ccw(u[1], u[0]) - 2 * A[2]), abs(arc_ccw(u[2], u[1]) - 2 * A[0]), abs(arc_ccw(u[0], u[2]) - 2 * A[1]))
    # positive solution of sum w_j(2) z_j^2 = 0 exists iff all A_j < 90 degrees
    v = np.array([np.imag(np.conj(u[1]) * u[2]), np.imag(np.conj(u[2]) * u[0]), np.imag(np.conj(u[0]) * u[1])])
    v = v if v.sum() > 0 else -v
    pos = v.min() > 0
    assert pos == (A.max() < np.pi / 2) or abs(A.max() - np.pi / 2) < 1e-9
    if pos:
        acute += 1
        wc = max(wc, abs(np.sum(v * u)))
        wd = max(wd, np.max(np.abs(v / v.sum() - np.sin(2 * A) / np.sin(2 * A).sum())))
        we = max(we, abs(np.sum(np.pi - 2 * A) - np.pi))
        # the weights for k=2 must have the opposite order
        if not (v[0] >= v[1] - 1e-12 and v[1] >= v[2] - 1e-12):
            order_bad += 1
print(f'(C) n=3: {N} random triangles, {acute} of them acute (exactly those for which the k=2 equation has a positive solution)')
print(f'    max errors: exterior angles {wa:.1e}, arcs 2A_j {wb:.1e}, k=2 equation {wc:.1e}, w_j(2) ~ sin 2A_j {wd:.1e}, '
      f'sum(pi-2A_j)=pi {we:.1e}; order of w_j(2) not reversed: {order_bad}')


# ------------------------------------------------------------------ (D)
def ang(q):
    """argument in (-pi, pi]; values within 1e-12 of -pi are read as +pi (rounding of antipodal points)"""
    t = np.angle(q)
    return np.pi if t < -np.pi + 1e-12 else t


def normal_form(z):
    """z = (z1,z2,z3,z4) on the unit circle -> conj?, u, alpha, delta, Delta (radians)"""
    z = np.array(z, complex)
    two_al = ang(z[2] / z[3])                # in (-pi, pi]
    conj = two_al < 0
    if conj:
        z = np.conj(z)
        two_al = -two_al
    alpha = two_al / 2                       # in [0, pi/2]
    u = np.exp(-1j * alpha) / z[3]           # the rotation
    y = u * z
    delta = ang(y[0] / y[1]) / 2             # in (-pi/2, pi/2]
    Delta = np.angle(-y[1] * np.exp(1j * delta))
    return conj, u, alpha, delta, Delta


err = 0.0
cnt = dict(total=0, conj=0, delta90=0, alpha0=0, alpha90=0)
special = [0, np.pi / 2, np.pi, -np.pi / 2, np.pi / 4, 3 * np.pi / 4]
for it in range(200000):
    if it % 4:
        a = rng.uniform(-np.pi, np.pi, 4)
    else:                                    # degenerate positions: coincident / antipodal / right angles
        a = rng.choice(special, 4) + rng.uniform(-np.pi, np.pi)
        a = np.round(a * 4 / np.pi) * np.pi / 4 if rng.random() < 0.5 else a
    z = np.exp(1j * a)
    c, u, al, de, De = normal_form(z)
    assert -1e-12 <= al <= np.pi / 2 + 1e-12 and -np.pi / 2 < de <= np.pi / 2 + 1e-12
    y = u * (np.conj(z) if c else z)
    model = np.array([-np.exp(1j * (De + de)), -np.exp(1j * (De - de)), np.exp(1j * al), np.exp(-1j * al)])
    err = max(err, np.max(abs(y - model)))
    cnt['total'] += 1
    cnt['conj'] += bool(c)
    cnt['delta90'] += abs(de - np.pi / 2) < 1e-9
    cnt['alpha0'] += abs(al) < 1e-9
    cnt['alpha90'] += abs(al - np.pi / 2) < 1e-9
print(f'(D) normal form found for {cnt["total"]} quadruples (conjugated {cnt["conj"]}, delta=90: {cnt["delta90"]}, '
      f'alpha=0: {cnt["alpha0"]}, alpha=90: {cnt["alpha90"]}); max |z - model| = {err:.1e}')

# conjugation: w_j unchanged, E_k(conj x) = conj E_k(x); a rotation multiplies E_k by u^k
e1 = e2 = 0
for _ in range(2000):
    x = rng.normal(size=4) + 1j * rng.normal(size=4)
    g = random_g(rng)
    x = x / max(1, np.max(abs(x)) / 2.9)
    uu = np.exp(1j * rng.uniform(0, 7))
    for k in (1, 2, 3):
        Ek = np.sum(x ** k * g(abs(x) ** 2))
        e1 = max(e1, abs(np.sum(np.conj(x) ** k * g(abs(x) ** 2)) - np.conj(Ek)))
        e2 = max(e2, abs(np.sum((uu * x) ** k * g(abs(uu * x) ** 2)) - uu ** k * Ek))
print(f'    E_k(conj x) = conj E_k(x): error {e1:.1e};  E_k(ux) = u^k E_k(x): error {e2:.1e}')

# "square => regular": for each labelling of the square, the ordered positive weights solving k=1 satisfy w_a=w_c, w_b=w_d
# (a,c and b,d opposite), and the k=2 equation is w_a+w_c = w_b+w_d. Solve both linear systems exactly.
import itertools
ok = True
for perm in itertools.permutations(range(4)):
    z = np.array([1j ** p for p in perm])
    M1 = np.array([z.real, z.imag])
    M2 = np.array([(z ** 2).real, (z ** 2).imag])
    opp = [(i, j) for i in range(4) for j in range(i) if abs(z[i] + z[j]) < 1e-12]
    # null space of M1 must be spanned by e_a+e_c, e_b+e_d
    for (i, j) in opp:
        v = np.zeros(4)
        v[i] = v[j] = 1
        ok &= np.allclose(M1 @ v, 0)
    ok &= np.linalg.matrix_rank(M1) == 2
    s = np.zeros(4)
    s[list(opp[0])] = 1
    s[list(opp[1])] = -1
    ok &= np.linalg.matrix_rank(np.vstack([M2, s])) == 1        # k=2 is exactly the equation w_a+w_c = w_b+w_d
print(f'    square => (k=1: opposite weights equal) and (k=2: w_a+w_c = w_b+w_d) for all 24 labellings: {ok}')
