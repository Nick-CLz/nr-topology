"""L2-small-n-first, script 1: exact (sympy) check of every identity used in the
proof of Theorem thm:limits(i) from the beginning up to case (d) for n = 4.

Each line prints the name of the identity and whether the difference of the two
sides simplifies to 0 exactly.
"""
import sympy as sp

al, de, De, psi, w, wp, ap, phi = sp.symbols('alpha delta Delta psi w wp alphap phi', real=True)
w1, w2, w3, w4 = sp.symbols('w1 w2 w3 w4', positive=True)
I = sp.I
E = lambda t: sp.cos(t) + I * sp.sin(t)      # e^{it}, written with cos and sin

n_ok = n_bad = 0


def zero(name, expr):
    """expr is a trigonometric polynomial: test that it vanishes identically."""
    global n_ok, n_bad
    e = sp.expand(expr)
    ok = True
    for part in (sp.re(e), sp.im(e)):
        p = sp.expand(sp.expand_trig(sp.expand(part)))
        p = sp.simplify(sp.expand(p.rewrite(sp.exp)))
        if sp.simplify(p) != 0:
            ok = False
    n_ok += ok
    n_bad += (not ok)
    print(('ok   ' if ok else 'FAIL ') + name)


# ---------------------------------------------------------------- normal form n = 4
z4, z3, z2, z1 = E(-al), E(al), -E(De - de), -E(De + de)


def pw(z, k):
    r = sp.Integer(1)
    for _ in range(k):
        r = sp.expand(r * z)
    return r


for k in (1, 2, 3):
    Pk = w4 * E(-k * al) + w3 * E(k * al)
    Rk = w2 * E(-k * de) + w1 * E(k * de)
    total = w1 * pw(z1, k) + w2 * pw(z2, k) + w3 * pw(z3, k) + w4 * pw(z4, k)
    # equation sum = 0 is P_k = (-1)^(k-1) e^{ik Delta} R_k
    zero(f'k={k}: sum_j w_j z_j^k = P_k - (-1)^(k-1) e^(ik Delta) R_k',
         total - (Pk - (-1) ** (k - 1) * E(k * De) * Rk))

# ---------------------------------------------------------------- Lengths
P = w4 * E(-psi) + w3 * E(psi)
absP2 = sp.expand(sp.re(sp.expand(P)) ** 2 + sp.im(sp.expand(P)) ** 2)
zero('|w4 e^(-i psi)+w3 e^(i psi)|^2 = (w4-w3)^2 + 4 w3 w4 cos^2 psi',
     absP2 - ((w4 - w3) ** 2 + 4 * w3 * w4 * sp.cos(psi) ** 2))
# lower bound: difference to 4 w3^2 cos^2 is (w4-w3)^2 + 4 w3 (w4-w3) cos^2 >= 0
zero('(w4-w3)^2+4w3w4 c^2 - 4w3^2c^2 = (w4-w3)^2+4w3(w4-w3)c^2',
     (w4 - w3) ** 2 + 4 * w3 * w4 * sp.cos(psi) ** 2 - 4 * w3 ** 2 * sp.cos(psi) ** 2
     - ((w4 - w3) ** 2 + 4 * w3 * (w4 - w3) * sp.cos(psi) ** 2))
c = sp.symbols('c', real=True)
# 2 w2 c - [(w2-w1) + 2 w1 c] = (w2-w1)(2c-1)  ; >= 0 iff c >= 1/2 (or w1 = w2)
zero('2w2c - [(w2-w1)+2w1c] = (w2-w1)(2c-1)', 2 * w2 * c - ((w2 - w1) + 2 * w1 * c) - (w2 - w1) * (2 * c - 1))
# w2 - [(w2-w1) + 2 w1 c] = w1 (1-2c) ; > 0 iff c < 1/2
zero('w2 - [(w2-w1)+2w1c] = w1(1-2c)', w2 - ((w2 - w1) + 2 * w1 * c) - w1 * (1 - 2 * c))

# ---------------------------------------------------------------- Directions
zero('w e^(-i psi)+w\' e^(i psi) = 2w\' cos psi + (w-w\') e^(-i psi)',
     w * E(-psi) + wp * E(psi) - (2 * wp * sp.cos(psi) + (w - wp) * E(-psi)))

# ---------------------------------------------------------------- (a): alpha = 90 degrees
z4a, z3a = z4.subs(al, sp.pi / 2), z3.subs(al, sp.pi / 2)
print('ok   ' if (sp.simplify(z4a + I) == 0 and sp.simplify(z3a - I) == 0) else 'FAIL ', '(a) z4 = -i, z3 = i')
# ---------------------------------------------------------------- (b): alpha = |delta| = 45 degrees
P1 = (w4 * E(-al) + w3 * E(al)).subs(al, sp.pi / 4)
zero('(b) |P_1|^2 = w3^2+w4^2 for alpha = 45 degrees',
     sp.re(sp.expand(P1)) ** 2 + sp.im(sp.expand(P1)) ** 2 - (w3 ** 2 + w4 ** 2))
# ---------------------------------------------------------------- (c): alpha = 45 degrees, k = 2
P2 = (w4 * E(-2 * al) + w3 * E(2 * al)).subs(al, sp.pi / 4)
zero('(c) P_2 = -i (w4-w3) for alpha = 45 degrees', P2 + I * (w4 - w3))
# ---------------------------------------------------------------- (d)
zero('(d) cos 2 alpha = - cos 2 alpha\'', sp.cos(2 * (sp.pi / 2 - ap)) + sp.cos(2 * ap))
zero('(d) cos 3 alpha = - sin 3 alpha\'', sp.cos(3 * (sp.pi / 2 - ap)) + sp.sin(3 * ap))
R3 = w2 * E(-3 * de) + w1 * E(3 * de)
zero('(d) e^(3i Delta) R_3 = 2 w1 cos(3 delta) e^(3i Delta) + (w2-w1) e^(3i(Delta-delta))',
     E(3 * De) * R3 - (2 * w1 * sp.cos(3 * de) * E(3 * De) + (w2 - w1) * E(3 * (De - de))))
P3 = w4 * E(-3 * al) + w3 * E(3 * al)
zero('(d) Re P_3 = (w3+w4) cos 3 alpha', sp.re(sp.expand(P3)) - (w3 + w4) * sp.cos(3 * al))

# ---------------------------------------------------------------- n = 3
A1, A3 = sp.symbols('A1 A3', real=True)
A2 = sp.pi - A1 - A3
y1 = sp.Integer(1)
y2 = E(sp.pi - A3)
y3 = sp.expand(y2 * E(sp.pi - A1))
zero('n=3: the three exterior rotations close up (z_1 = z_3 e^(i(pi-A_2)))', sp.expand(y3 * E(sp.pi - A2)) - 1)
zero('n=3: sum_j sin(A_j) z_j = 0 (sides proportional to sin A_j)',
     sp.expand(sp.sin(A1) * y1 + sp.sin(A2) * y2 + sp.sin(A3) * y3))
zero('n=3: sum_j sin(2A_j) z_j^2 = 0 (weights w_j(2) proportional to sin 2A_j)',
     sp.expand(sp.sin(2 * A1) * y1 + sp.sin(2 * A2) * sp.expand(y2 ** 2) + sp.sin(2 * A3) * sp.expand(y3 ** 2)))
zero('n=3: z_2^2 = z_1^2 e^(-2iA_3)', sp.expand(y2 ** 2) - E(-2 * A3))
zero('n=3: z_3^2 = z_2^2 e^(-2iA_1)', sp.expand(y3 ** 2) - sp.expand(sp.expand(y2 ** 2) * E(-2 * A1)))
zero('n=3: z_1^2 = z_3^2 e^(-2iA_2)', 1 - sp.expand(sp.expand(y3 ** 2) * E(-2 * A2)))
# determinants of pairs of the z_j^2: all have the same orientation, |det| = sin 2A_j
cr = lambda u, v: sp.re(u) * sp.im(v) - sp.im(u) * sp.re(v)
u1, u2, u3 = y1, sp.expand(y2 ** 2), sp.expand(y3 ** 2)
zero('n=3: det(z_2^2,z_3^2) = - sin 2A_1', cr(u2, u3) + sp.sin(2 * A1))
zero('n=3: det(z_3^2,z_1^2) = - sin 2A_2', cr(u3, u1) + sp.sin(2 * A2))
zero('n=3: det(z_1^2,z_2^2) = - sin 2A_3', cr(u1, u2) + sp.sin(2 * A3))

good, bad = n_ok, n_bad
print('\nnegative control (two deliberately wrong identities, both must FAIL):')
zero('wrong sign in the k = 2 equation', w1 * pw(z1, 2) + w2 * pw(z2, 2) + w3 * pw(z3, 2) + w4 * pw(z4, 2)
     - (w4 * E(-2 * al) + w3 * E(2 * al) - E(2 * De) * (w2 * E(-2 * de) + w1 * E(2 * de))))
zero('cos 3 alpha = + sin 3 alpha\'', sp.cos(3 * (sp.pi / 2 - ap)) - sp.sin(3 * ap))
print(f'\n{good} identities verified (and the two values in (a)), {bad} failed; '
      f'control: {n_bad - bad} of 2 wrong identities rejected')
