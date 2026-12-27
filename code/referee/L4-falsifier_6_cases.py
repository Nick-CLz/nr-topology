"""Checker L4, part 6: every intermediate claim in the proof of the case n = 4 against the exact criterion of part 1.

Coordinates of the draft: z_4 = e^{-ia}, z_3 = e^{ia}, z_2 = -e^{i(D-d)}, z_1 = -e^{i(D+d)} (a = alpha, D = Delta, d = delta), or in
case (e) z_1 = u e^{i eta}, z_2 = -u e^{-i eta}, u = e^{i phi}, a = 90 - a'.  "feasible(k)" means: there are weights
0 < w_1 <= ... <= w_4 which satisfy the equation k (random points, so that the borderline cases have probability 0).
Each line counts the points at which the hypothesis of a claim holds, and the violations of the claim.
"""
import os
for v in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import time
import numpy as np

T0 = time.time()
rng = np.random.default_rng(6)
N = 2000000
D2R = np.pi / 180
cosd = lambda x: np.cos(x * D2R)
wrap = lambda x: np.mod(x + 180, 360) - 180


def feasible(z, k):
    """0 is in the interior of the convex hull of the partial sums V_i(k): no open half-plane contains them all"""
    V = np.cumsum(z[:, ::-1] ** k, axis=1)                     # V_n, ..., V_1
    a = np.sort(np.angle(V), axis=1)
    gap = np.diff(np.hstack([a, a[:, :1] + 2 * np.pi]), axis=1)
    return gap.max(axis=1) < np.pi


def z_of(al, De, de):
    e = lambda x: np.exp(1j * x * D2R)
    return np.stack([-e(De + de), -e(De - de), e(al), e(-al)], 1)


def show(name, hyp, viol):
    print(f"   {name:86s} hypothesis {int(hyp.sum()):7d}, violations {int((hyp & viol).sum())}")
    return int((hyp & viol).sum())


bad = 0
print("lengths: feasible(k) implies |cos k alpha| <= |cos k delta| or |cos k alpha| < 1/2")
al, De, de = rng.uniform(0, 90, N), rng.uniform(-180, 180, N), rng.uniform(-90, 90, N)
z = z_of(al, De, de)
f = {k: feasible(z, k) for k in (1, 2, 3)}
for k in (1, 2, 3):
    bad += show(f"k={k}", f[k], ~((np.abs(cosd(k * al)) <= np.abs(cosd(k * de))) | (np.abs(cosd(k * al)) < 0.5)))
bad += show("all three equations feasible (theorem: never)", np.ones(N, bool), f[1] & f[2] & f[3])

print("directions: argument -sigma of w e^{-i psi}+w' e^{i psi}, sigma between c and psi")
w1 = rng.exponential(size=N)
w = w1 + rng.exponential(size=N) * 10 ** rng.uniform(-3, 2, N)
psi = rng.uniform(-720, 720, N)
c = 180 * np.round(psi / 180)
val = w * np.exp(-1j * psi * D2R) + w1 * np.exp(1j * psi * D2R)
sg = c + wrap(-np.degrees(np.angle(val)) - c)
lo, hi = np.minimum(c, psi), np.maximum(c, psi)
bad += show("sigma in [c, psi)", np.ones(N, bool), (sg < lo - 1e-7) | (sg > hi + 1e-7) | (np.abs(sg - psi) < 1e-9 * np.abs(psi - c)))

print("case (c): alpha <= 45")
al, De, de = rng.uniform(0, 45, N), rng.uniform(-180, 180, N), rng.uniform(-90, 90, N)
z = z_of(al, De, de)
f1, f2 = feasible(z, 1), feasible(z, 2)
bad += show("feasible(1) implies |delta| <= alpha", f1, np.abs(de) > al)
bad += show("feasible(1) implies Delta in [-alpha, 0] + [0, delta]", f1, (De < -al + np.minimum(de, 0)) | (De > np.maximum(de, 0)))
bad += show("feasible(1) excludes feasible(2)", f1, f2)

print("case (d): 45 < alpha < 90, |delta| <= 45")
al, De, de = rng.uniform(45, 90, N), rng.uniform(-180, 180, N), rng.uniform(-45, 45, N)
z = z_of(al, De, de)
f1, f2, f3 = (feasible(z, k) for k in (1, 2, 3))
bad += show("feasible(2) and alpha' <= 30 imply |delta| <= alpha'", f2 & (90 - al <= 30), np.abs(de) > 90 - al)
bad += show("feasible(3) and alpha' > 30 imply |delta| < 15", f3 & (90 - al > 30), np.abs(de) >= 15)
sm = np.abs(de) <= 30
bad += show("|delta| <= 30, feasible(1) and feasible(2) imply Delta between 0 and delta", sm & f1 & f2, (De < np.minimum(0, de)) | (De > np.maximum(0, de)))
De2 = de * rng.uniform(0, 1, N)
z = z_of(al, De2, de)
bad += show("|delta| <= 30 and Delta between 0 and delta exclude feasible(3)", sm, feasible(z, 3))
print("      share of the points with |delta| <= 30, Delta between 0 and delta that satisfy the equations 1 and 2:",
      round(float((feasible(z, 1) & feasible(z, 2))[sm].mean()), 4))

print("case (e): 45 < alpha < 90, |delta| > 45")
ap, eta, phi = rng.uniform(0, 45, N), rng.uniform(-45, 45, N), rng.uniform(-180, 180, N)


def z_e(ap, eta, phi):
    e = lambda x: np.exp(1j * x * D2R)
    return np.stack([e(phi + eta), -e(phi - eta), 1j * e(-ap), -1j * e(ap)], 1)


z = z_e(ap, eta, phi)
f1, f2 = feasible(z, 1), feasible(z, 2)
p180 = np.mod(phi + 90, 180) - 90                             # representative of phi mod 180 in [-90, 90)
neg, pos = eta < 0, eta > 0
bad += show("feasible(2) implies phi in [0, alpha') + [0, eta) mod 180", f2, (p180 < np.minimum(eta, 0)) | (p180 > ap + np.maximum(eta, 0)))
bad += show("eta < 0, feasible(1) imply phi in (-180+alpha', -|eta|)", neg & f1, (phi < -180 + ap) | (phi > eta))
bad += show("eta > 0, feasible(1) imply phi in (-90+alpha'+eta, 90]", pos & f1, (phi < -90 + ap + eta) | (phi > 90))
bad += show("eta < 0: feasible(1) excludes feasible(2)", neg & f1, f2)
bad += show("eta > 0, feasible(1) and feasible(2) imply 0 <= phi < alpha'+eta", pos & f1 & f2, (phi < 0) | (phi > ap + eta))
eta2 = np.abs(eta)
phi2 = (ap + eta2) * rng.uniform(0, 1, N)
z = z_e(ap, eta2, phi2)
bad += show("eta > 0, 0 <= phi < alpha'+eta exclude feasible(3)", np.ones(N, bool), feasible(z, 3))
print("      share of these points that satisfy the equations 1 and 2:", round(float((feasible(z, 1) & feasible(z, 2)).mean()), 4))
z = z_e(ap, 0 * ap, 0 * ap)
z3 = z ** 3
sr = np.cumsum(z3[:, ::-1], axis=1).real
bad += show("eta = 0, phi = 0: all partial sums of the k=3 equation have real part <= 0, the full sum < 0", np.ones(N, bool), (sr.max(1) > 1e-12) | (sr[:, 3] >= 0))
print(f"total number of violations: {bad};  time {time.time() - T0:.1f}s")
