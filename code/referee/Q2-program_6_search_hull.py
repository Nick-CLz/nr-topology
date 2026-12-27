#!/usr/bin/env python3
"""Checker Q2-program, part (d), first half: search for irregular zeros of systems with deg g_k <= n-1-k.   NUMERICAL.

x is a zero of some system sum_j x_j^k g_k(|x_j|^2) = 0 (1 <= k <= m), g_k != 0 with nonnegative coefficients and deg g_k <= m-k,
if and only if for every k the point 0 lies in the convex hull of S_{k,p} = sum_j x_j^k |x_j|^{2p}, 0 <= p <= m-k.  With the weighted means
Z_{k,p} = S_{k,p}/sum_j |x_j|^{k+2p} (positive factors do not matter) let d_k be the distance of 0 from the hull of Z_{k,0..m-k} and
            R(x) = sum_k d_k^2 / sum_k |Z_{k,0}|^2  in [0,1].
The denominator vanishes only at regular n-gons (Newton's identities).  Irregular zeros are the points with R = 0.  R is scale and
rotation invariant.  We minimise R with L-BFGS (exact gradient by the envelope theorem) from the best of many random points, among them
points which are symmetric under complex conjugation, points with repeated or vanishing coordinates, and perturbed regular polygons.

Near a regular n-gon x_j = w^j(1+a_j+i b_j) the quotient tends to that of the linearised problem, whose minimum is computed as well.

Positive control: with larger degrees the same search must find irregular zeros (Theorem thm:limits(ii)).
usage: python3 Q2-program_6_search_hull.py main [n ...] | control | larger [n ...] | vectors PATH/degree_examples.json
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import sys, time
import numpy as np
from scipy.optimize import minimize

class Hull:
    def __init__(self, n, plist=None):
        """plist(k) = list of the exponents p allowed for g_k; default 0..m-k"""
        self.n = n; m = self.m = n-1
        plist = plist or (lambda k: range(0, m-k+1))
        K, Pp, start, I, J, pst = [], [], [], [], [], []
        for k in range(1, m+1):
            ps = list(plist(k)); start.append(len(K)); base = len(K)
            K += [k]*len(ps); Pp += ps; pst.append(len(I))
            if len(ps) == 1: I.append(base); J.append(base)
            for a in range(len(ps)):
                for b in range(a+1, len(ps)): I.append(base+a); J.append(base+b)
        self.K = np.array(K, float); self.e = self.K+2*np.array(Pp, float); self.start = np.array(start); self.I = np.array(I); self.J = np.array(J); self.pst = np.array(pst)
        self.cnt = np.diff(np.r_[self.start, len(K)]); self.owner = np.repeat(np.arange(m), self.cnt); self.powner = np.repeat(np.arange(m), np.diff(np.r_[self.pst, len(I)]))
        self.k = np.arange(1, m+1.)
    def Z(self, rho, th):
        L = np.multiply.outer(self.e, rho); L -= L.max(1, keepdims=True); w = np.exp(L); w /= w.sum(1, keepdims=True)
        E = np.exp(1j*np.multiply.outer(self.K, th)); return w, E, (w*E).sum(1)
    def near(self, Z):
        """nearest points z*_k of the hulls to 0 and the convex weights lam (flat)"""
        zi, zj = Z[self.I], Z[self.J]; D = zj-zi; n2 = abs(D)**2
        t = np.clip(np.where(n2 > 0, -(zi.conj()*D).real/np.where(n2 > 0, n2, 1), 0), 0, 1); q = zi+t*D; a = abs(q)**2
        mn = np.minimum.reduceat(a, self.pst); hit = np.flatnonzero(a == mn[self.powner]); _, f = np.unique(self.powner[hit], return_index=True); s = hit[f]
        zs = q[s]; sup = np.minimum.reduceat((zs[self.owner].conj()*Z).real, self.start); inside = sup < mn*(1-1e-9)-1e-300
        lam = np.zeros(len(Z)); np.add.at(lam, self.I[s], 1-t[s]); np.add.at(lam, self.J[s], np.where(self.I[s] == self.J[s], 0, t[s]))
        zs = np.where(inside, 0, zs); return zs, lam, inside
    def R(self, v, grad=True):
        n = self.n; rho, th = v[:n], v[n:]; w, E, Z = self.Z(rho, th); zs, lam, ins = self.near(Z)
        num = (abs(zs)**2).sum(); z0 = Z[self.start]; den = (abs(z0)**2).sum()
        if not grad: return num/den, zs, den
        dr = self.e[:, None]*w*(E-Z[:, None]); dt = 1j*self.K[:, None]*w*E
        c = zs[self.owner].conj()*lam; gn = 2*np.r_[(c@dr).real, (c@dt).real]
        c0 = z0.conj(); gd = 2*np.r_[(c0@dr[self.start]).real, (c0@dt[self.start]).real]
        return num/den, (gn*den-num*gd)/den**2

def irregularity(v, n):
    """distance of x/|x|_max to the nearest regular n-gon (matching by the order of the arguments), relative to the norm"""
    rho, th = v[:n]-v[:n].max(), v[n:]; x = np.exp(rho+1j*th); x = x[np.argsort(np.angle(x))]; w = np.exp(2j*np.pi*np.arange(n)/n)
    a = max(abs((x*np.roll(w, s).conj()).sum()) for s in range(n))/n
    return np.sqrt(max(0, 1-n*a*a/(abs(x)**2).sum()))

def starts(H, rng, N):
    n = H.n; out = []
    for i in range(N):
        typ = i % 6; sc = rng.choice([.02, .1, .3, 1.])
        if typ == 0: v = np.r_[rng.normal(0, sc, n), rng.uniform(-np.pi, np.pi, n)]
        elif typ == 1: v = np.r_[rng.normal(0, sc, n), 2*np.pi*np.arange(n)/n+rng.normal(0, rng.choice([.05, .2, .5]), n)]
        elif typ in (2, 3):                                    # symmetric under conjugation
            real = n % 2 if rng.random() < .5 or n < 4 else (2 if n % 2 == 0 else 1); q = (n-real)//2
            if typ == 2: ps = np.sort(rng.uniform(0, np.pi, q))
            else: ps = np.pi*(2*np.arange(q)+1+real % 2)/n+rng.normal(0, .15, q)
            rh = rng.normal(0, sc, q); re = rng.normal(0, sc, real); an = [0, np.pi][:real] if real == 2 else [np.pi*rng.integers(0, 2)]*real
            v = np.r_[rh, rh, re, ps, -ps, an]
        elif typ == 5 and n > 4:                               # shape of the known zeros for n >= 45: a > 0 repeated c times, an arc of conjugate pairs around -1
            real = rng.integers(0, 2); c = int(rng.integers(1, n-real-1)); c += (n-real-c) % 2; q = (n-real-c)//2
            if q == 0: c -= 2; q = 1
            ps = np.pi-(np.arange(q)+(1. if real else .5))*rng.uniform(.6, 1.5)*2*np.pi/n; rh = np.sort(rng.normal(0, .3*sc, q))[::-1]
            v = np.r_[rh, rh, [-abs(rng.normal(0, .3*sc))]*c, [rh[0]]*real, ps, -ps, np.zeros(c), [np.pi]*real]
        else:                                                  # clusters / repeated points / nearly vanishing coordinates
            q = rng.integers(2, n); idx = rng.integers(0, q, n); r0 = rng.normal(0, sc, q); t0 = rng.uniform(-np.pi, np.pi, q)
            v = np.r_[r0[idx]+rng.normal(0, .01, n), t0[idx]+rng.normal(0, .01, n)]
            if rng.random() < .3: v[rng.integers(0, n)] -= 3
        out.append(v)
    return out

def search(n, budget, rng, plist=None, nstart=4000, tol=1e-13):
    H = Hull(n, plist); t0 = time.time(); S = starts(H, rng, nstart); val = np.array([H.R(v, False)[0] for v in S]); runs = 0; res = []
    order = np.argsort(val); mix = np.r_[order[:nstart//4], rng.permutation(nstart)]
    for i in mix:
        if time.time()-t0 > budget: break
        r = minimize(H.R, S[i], jac=True, method="L-BFGS-B", options=dict(maxiter=500, maxfun=700, ftol=1e-15, gtol=1e-10)); runs += 1
        R, zs, den = H.R(r.x, False)
        if den < 1e-9: continue                                # at a regular polygon: 0/0; that region is covered by the linearised problem
        res.append((R, runs, r.x))
        if R < tol: break
    res.sort(key=lambda z: z[0]); return H, res, runs, time.time()-t0

def linearised(n):
    """min of R for infinitesimal perturbations of the regular n-gon: pairs (k,n-k) decouple, unknown A = hat a_k, B = i hat b_k in C;
    Z_{k,p} ~ (k+2p)A+kB, Z_{n-k,p} ~ conj( (n-k+2p)A-(n-k)B ); a common phase and scale of (A,B) are irrelevant"""
    best = np.inf
    for k in range(1, n//2+1):
        l = n-k
        def f(z):
            A = np.cos(z[0]); B = np.sin(z[0])*np.exp(1j*z[1])
            if k == l: A = A*1.; B = 1j*np.sin(z[0])               # k = n/2: hat a, hat b are real, so B is purely imaginary
            def seg(u, v):
                D = v-u; t = 0 if D == 0 else min(1, max(0, -(np.conj(u)*D).real/abs(D)**2)); return abs(u+t*D)**2
            num = seg(k*(A+B), (k+2*(n-1-k))*A+k*B); den = abs(k*(A+B))**2
            if k != l: num += seg(l*(A-B), (l+2*(n-1-l))*A-l*B); den += abs(l*(A-B))**2
            return num/den if den > 1e-14 else 1.
        g = [(f((a, b)), a, b) for a in np.linspace(0, np.pi, 121) for b in np.linspace(0, np.pi, 61)]
        for v, a, b in sorted(g)[:5]: best = min(best, v, minimize(f, (a, b), method="Nelder-Mead", options=dict(xatol=1e-10, fatol=1e-14)).fun)
    return best

def gradient_test():
    rng = np.random.default_rng(1); worst = 0
    for n in (6, 9):
        H = Hull(n)
        for v in starts(H, rng, 25):
            g = H.R(v)[1]; u = rng.normal(0, 1, 2*n); h = 1e-6; num = (H.R(v+h*u, False)[0]-H.R(v-h*u, False)[0])/(2*h); worst = max(worst, abs(num-g@u)/(1e-3+abs(num)))
    # hull distance against a brute-force minimisation over convex combinations
    H = Hull(7); w2 = 0
    for v in starts(H, rng, 40):
        Z = H.Z(v[:7], v[7:])[2]; zs = H.near(Z)[0]
        for k in range(6):
            P = Z[H.start[k]:H.start[k]+H.cnt[k]]; g = lambda a: (np.multiply.outer(np.exp(-1j*a), P).real).min(1)   # distance = max over directions of the minimum
            a = np.linspace(0, 2*np.pi, 2001); h = a[1]
            for _ in range(4): b = a[g(a).argmax()]; a = np.linspace(b-h, b+h, 401); h = a[1]-a[0]
            sup = max(0, g(a).max())
            w2 = max(w2, abs(sup-abs(zs[k])))
    print("self-test: gradient, relative error <= %.1e; distance from the hull against the dual formula, error <= %.1e" % (worst, w2)); assert w2 < 1e-6

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "main"; ns = [int(a) for a in sys.argv[2:]]
    if mode == "main":
        gradient_test()
        for n in ns or (5, 6, 7, 8, 9, 10):
            rng = np.random.default_rng(100+n); H, res, runs, t = search(n, 8.5, rng); R, _, x = res[0]; _, zs, den = H.R(x, False)
            print("n=%2d: %4d minimisations (%.0f s): smallest R = %.6f (max_k d_k = %.4f, irregularity %.3f); next ones %s; linearised problem at the regular n-gon: %.6f"
                  % (n, runs, t, R, abs(zs).max(), irregularity(x, n), ["%.5f" % r[0] for r in res[1:4]], linearised(n))); sys.stdout.flush()
    elif mode == "control":
        for n, exs in ((5, (25, 2000)), (6, (25, 600)), (7, (15, 150)), (8, (10, 40)), (9, (10, 40)), (10, (10, 60))):
            for ex in exs:
                rng = np.random.default_rng(7*n+ex); pl = lambda k: sorted({*range(0, n-k), *[n-1-k+int(round(ex*f)) for f in (.02, .05, .1, .2, .35, .6, 1.)]})
                H, res, runs, t = search(n, 7. if ex > 30 else 2., rng, pl, nstart=700); R, _, x = res[0]
                print("n=%2d, deg g_k <= n-1-k+%4d: smallest R = %.1e%s  (%d minimisations, irregularity %.3f)" % (n, ex, R, "  -> irregular zero" if R < 1e-12 else "", runs, irregularity(x, n))); sys.stdout.flush()
    elif mode == "vectors":                                    # the vectors for n >= 45 (path of degree_examples.json on the command line)
        import json
        J = json.load(open(sys.argv[2])); D = J["unit"]; out = []
        for e in J["examples"]:
            if e["order"] != e["N"]-1: continue
            c, A = e["positive"]; q = e["pairs"]; ne = e["negative"]; r = np.array([z[0] for z in q])/D; ps = np.pi-2*np.arctan(np.array([z[1] for z in q])/D)
            v = np.r_[np.log(r), np.log(r), [np.log(A/D)]*c, [np.log(ne/D)] if ne else [], ps, -ps, np.zeros(c), [np.pi] if ne else []]
            H = Hull(e["N"]); assert len(v) == 2*e["N"]; R, zs, den = H.R(v, False); out.append((e["N"], R, irregularity(v, e["N"])))
        print("vectors of order N-1 in the file: " + "; ".join("n=%d: R=%.1e, irregularity %.2f" % z for z in out))
    elif mode == "larger":
        for n in ns or (11, 12, 14, 16):
            rng = np.random.default_rng(100+n); H, res, runs, t = search(n, 12, rng, nstart=2500); R, _, x = res[0]
            print("n=%2d: %4d minimisations: smallest R = %.6f (irregularity %.3f); next ones %s" % (n, runs, R, irregularity(x, n), ["%.5f" % r[0] for r in res[1:4]])); sys.stdout.flush()
