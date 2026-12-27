# L6-sceptic, script 3b: part (i) of Theorem thm:limits for n = 4 by exhaustive scan.
# The weights 0 <= w_1 <= ... <= w_4 form the cone spanned by (0,0,0,1),(0,0,1,1),(0,1,1,1),(1,1,1,1).
# So sum_j w_j z_j^k = 0 has an ordered solution iff 0 lies in the convex hull of
#   S_1 = z_4^k, S_2 = z_4^k+z_3^k, S_3 = z_4^k+z_3^k+z_2^k, S_4 = z_4^k+...+z_1^k.
# With w_1 >= lam*w_4 the points are lam*S_4+(1-lam)*S_i.  We scan all directions (up to rotation and
# conjugation) and print the smallest value of  F = max_{k=1,2,3} dist(0, hull_k)  away from the squares.
import os
for v in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np, itertools, time
t0 = time.time()
def cross(a, b): return a.real*b.imag - a.imag*b.real
def dist_hull(S):                              # S: list of 4 complex arrays
    d = np.full(S[0].shape, np.inf); inside = np.zeros(S[0].shape, bool)
    for a, b in itertools.combinations(S, 2):
        ab = b-a; L = np.abs(ab)**2
        t = np.clip(np.where(L > 0, -(a*np.conj(ab)).real/np.where(L > 0, L, 1), 0), 0, 1)
        d = np.minimum(d, np.abs(a+t*ab))
    for a, b, c in itertools.combinations(S, 3):
        s1, s2, s3 = cross(a, b), cross(b, c), cross(c, a)
        inside |= ((s1 > 0) & (s2 > 0) & (s3 > 0)) | ((s1 < 0) & (s2 < 0) & (s3 < 0))
    return np.where(inside, 0.0, d)
step = 1.5
g = np.deg2rad(np.arange(0, 360, step))
half = np.deg2rad(np.arange(0, 180+step/2, step))          # z_4 = 1, z_3 = e^{i a}, 0 <= a <= 180 (conjugation)
Z1, Z2 = np.meshgrid(g, g, indexing='ij')
for lam in (0.05, 0.0):
    best = []; tot = 0; small = []
    for a in half:
        th = [Z1, Z2, np.full_like(Z1, a), np.zeros_like(Z1)]
        F = np.zeros_like(Z1)
        for k in (1, 2, 3):
            z = [np.exp(1j*k*t) for t in th]; S1 = z[3]; S2 = S1+z[2]; S3 = S2+z[1]; S4 = S3+z[0]
            S = [lam*S4+(1-lam)*s for s in (S1, S2, S3, S4)]
            F = np.maximum(F, dist_hull(S))
        # deviation of the four directions from a square (labels free)
        A = np.sort(np.mod(np.stack(th), 2*np.pi), axis=0); gaps = np.diff(np.concatenate([A, A[:1]+2*np.pi]), axis=0)
        dev = np.abs(gaps-np.pi/2).max(0)
        tot += F.size
        far = dev > np.deg2rad(6)
        i = np.unravel_index(np.argmin(np.where(far, F, np.inf)), F.shape)
        best.append((F[i], np.rad2deg(a), np.rad2deg(Z2[i]), np.rad2deg(Z1[i]), np.rad2deg(dev[i])))
        r = np.where(dev > 1e-9, F/np.maximum(dev, 1e-9), np.inf); small.append(r.min())
    best.sort()
    print(f"lam={lam}: {tot} configurations; smallest F with deviation from every square > 6 deg: {best[0][0]:.5f} at z4=0, z3={best[0][1]:.1f}, z2={best[0][2]:.1f}, z1={best[0][3]:.1f} deg;"
          f" smallest F/deviation over all non-squares: {min(small):.5f}")
print("lam=0 allows w_1(k)=0 for some k; the zero of F there is the excluded limit z=(i,i,-1,1) with w(1)=w(3)=(0,0,1,1), w(2)=(1,1,1,1).")
print("time %.1f s" % (time.time()-t0))
