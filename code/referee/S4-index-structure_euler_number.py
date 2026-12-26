"""S4-index-structure_euler_number.py -- numerical test of Theorem thm:index(i) and of the sign/orientation conventions.

Poincare-Hopf for sections: for a section of L = O(1)+...+O(m) over CP^{n-1} with nondegenerate zeros, the number of
zeros counted with sign det(D sigma) (complex orientations of base and fibre) is the Euler number, claimed to be (n-1)!.

We count the zeros of sections that are NOT holomorphic (so that zeros of both signs can occur):
    sigma_k(a) = theta * Phi_k(a; eps, s) + tau_k(a),
    tau_k = random combination of monomials a^alpha conj(a)^beta with (|alpha|, |beta|) in {(k,0), (k+1,1)}
(each tau_k satisfies tau_k(lambda a) = lambda^k tau_k(a), so tau is a smooth section of L).
 theta = 0: a generic section;   theta = 1: a (large) perturbation of the section sigma_mu of the paper.
Zeros are found by multi-start least squares on the unit sphere with a gauge condition (float); the count is evidence,
not proof: a missed zero would show up as a total different from (n-1)!.
The intrinsic derivative is computed as the restriction of the real differential to (C a)^perp, in the bases
(u, iu), (e, ie) -- exactly the identification used in the proof of thm:index.
"""
import importlib.util
import itertools
import os
import sys
import time
from math import factorial

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
_s = importlib.util.spec_from_file_location('s4lib', os.path.join(HERE, 'S4-index-structure_lib.py'))
L = importlib.util.module_from_spec(_s)
_s.loader.exec_module(L)

t0 = time.time()
ok_all = True


def check(name, cond):
    global ok_all
    ok_all &= bool(cond)
    print(('PASS ' if cond else 'FAIL ') + name)


def monomials(n, da, db):
    """exponent pairs (alpha, beta) with |alpha| = da, |beta| = db"""
    def comps(total):
        return [c for c in itertools.product(range(total + 1), repeat=n) if sum(c) == total]
    return [(al, be) for al in comps(da) for be in comps(db)]


class Section:
    def __init__(self, n, theta, par, rng, amp_hol=1.0, amp_mixed=1.0, nterms=6, real_coef=False):
        self.n = n
        self.m = n - 1
        self.theta = theta
        self.par = par
        self.terms = []            # per k: list of (coef, alpha, beta)
        im = 0.0 if real_coef else 1.0     # real coefficients: sigma(conj a) = conj sigma(a)
        for k in range(1, n):
            tk = []
            hol = monomials(n, k, 0)
            mix = monomials(n, k + 1, 1)
            for idx in rng.choice(len(hol), size=min(nterms, len(hol)), replace=False):
                tk.append((amp_hol * (rng.normal() + im * 1j * rng.normal()), hol[idx][0], hol[idx][1]))
            for idx in rng.choice(len(mix), size=min(nterms, len(mix)), replace=False):
                tk.append((amp_mixed * (rng.normal() + im * 1j * rng.normal()), mix[idx][0], mix[idx][1]))
            self.terms.append(tk)

    def value(self, a):
        a = np.asarray(a, complex)
        ab = a.conj()
        out = []
        base = L.sysval(list(a), self.par) if self.theta else [0j] * self.m
        for k in range(self.m):
            v = self.theta * base[k]
            for c, al, be in self.terms[k]:
                v += c * np.prod(a ** np.array(al)) * np.prod(ab ** np.array(be))
            out.append(v)
        return out

    def deriv(self, a, v):
        """directional derivative d sigma(a)[v] (real-linear in v)"""
        a = np.asarray(a, complex)
        v = np.asarray(v, complex)
        ab = a.conj()
        vb = v.conj()
        out = []
        base = L.dsys(list(a), list(v), self.par) if self.theta else [0j] * self.m
        for k in range(self.m):
            d = self.theta * base[k]
            for c, al, be in self.terms[k]:
                al = np.array(al)
                be = np.array(be)
                for j in range(self.n):
                    if al[j] > 0:
                        e = al.copy()
                        e[j] -= 1
                        d += c * al[j] * np.prod(a ** e) * np.prod(ab ** be) * v[j]
                    if be[j] > 0:
                        e = be.copy()
                        e[j] -= 1
                        d += c * be[j] * np.prod(a ** al) * np.prod(ab ** e) * vb[j]
            out.append(d)
        return out

    def intrinsic(self, a):
        U = L.perp_basis_np(a)
        D = np.zeros((2 * self.m, 2 * self.m))
        for l in range(self.m):
            for q, fac in enumerate((1.0, 1j)):
                D[:, 2 * l + q] = L.realvec(self.deriv(a, fac * U[:, l]))
        return D

    def solve(self, a0):
        a0 = np.asarray(a0, complex)
        a0 = a0 / np.linalg.norm(a0)
        n = self.n

        def F(u):
            a = u[0::2] + 1j * u[1::2]
            out = L.realvec(self.value(a))
            out.append(np.vdot(a, a).real - 1)
            out.append(np.vdot(a0, a).imag)
            return np.array(out, float)

        r = least_squares(F, np.array(L.realvec(list(a0)), float), xtol=1e-15, ftol=1e-15, gtol=1e-15)
        a = r.x[0::2] + 1j * r.x[1::2]
        return a, float(np.abs(F(r.x)).max())

    def zeros(self, tries, rng):
        zs = []
        for _ in range(tries):
            a, res = self.solve(rng.normal(size=self.n) + 1j * rng.normal(size=self.n))
            if res < 1e-11 and not any(abs(abs(np.vdot(a, b)) - 1) < 1e-7 for b in zs):
                zs.append(a)
        return zs


def equivariance_test(sec, rng):
    a = rng.normal(size=sec.n) + 1j * rng.normal(size=sec.n)
    lam = np.exp(1j * rng.uniform(0, 6.28))
    v1 = sec.value(lam * a)
    v0 = sec.value(a)
    return max(abs(v1[k] - lam ** (k + 1) * v0[k]) for k in range(sec.m)) / max(abs(q) for q in v0)


def deriv_test(sec, rng):
    a = rng.normal(size=sec.n) + 1j * rng.normal(size=sec.n)
    v = rng.normal(size=sec.n) + 1j * rng.normal(size=sec.n)
    h = 1e-6
    fd = (np.array(sec.value(a + h * v)) - np.array(sec.value(a - h * v))) / (2 * h)
    an = np.array(sec.deriv(a, v))
    return np.abs(fd - an).max() / np.abs(an).max()


rng = np.random.default_rng(2026)
cases = [  # (n, theta, (eps, s), amp_hol, amp_mixed, tries)
    (2, 0, (0.5, 0.5), 1.0, 2.0, 60),
    (2, 1, (0.5, 0.5), 0.5, 3.0, 60),
    (3, 0, (0.5, 0.5), 1.0, 0.0, 100),      # holomorphic: Bezout, 2 zeros of index +1
    (3, 0, (0.5, 0.5), 1.0, 1.5, 150),
    (3, 0, (0.5, 0.5), 0.3, 3.0, 200),
    (3, 1, (0.6, 0.4), 0.5, 4.0, 200),
    (3, 1, (1.0, 0.1), 1.0, 8.0, 200),
    (4, 0, (0.5, 0.5), 1.0, 0.0, 120),      # holomorphic: 6 zeros of index +1
    (4, 0, (0.5, 0.5), 1.0, 1.0, 250),
    (4, 1, (0.7, 0.5), 1.0, 6.0, 300),
]
for (n, theta, mu, ah, am, tries) in cases:
    sec = Section(n, theta, L.params_Phi(*mu), rng, ah, am)
    eq = equivariance_test(sec, rng)
    dt = deriv_test(sec, rng)
    zs = sec.zeros(tries, rng)
    signs = []
    cond = []
    for a in zs:
        D = sec.intrinsic(a)
        sv = np.linalg.svd(D, compute_uv=False)
        cond.append(sv[-1] / sv[0])
        signs.append(int(np.sign(np.linalg.det(D))))
    tot = sum(signs)
    label = 'n=%d theta=%d mu=%s amp(hol,mixed)=(%.1f,%.1f)' % (n, theta, mu, ah, am)
    print('%s: %d zeros (%d of index +1, %d of index -1), total %+d; (n-1)! = %d; min cond %.1e; equivariance %.0e, d-check %.0e  [%.0fs]'
          % (label, len(zs), signs.count(1), signs.count(-1), tot, factorial(n - 1), min(cond) if cond else 0, eq, dt, time.time() - t0))
    check('  signed count = (n-1)!', tot == factorial(n - 1))
    check('  section is equivariant and its derivative is right', eq < 1e-12 and dt < 1e-7)
    if am == 0.0:
        check('  holomorphic section: exactly (n-1)! zeros, all of index +1', len(zs) == factorial(n - 1) and signs.count(-1) == 0)

# ---- complex conjugation preserves the index (remark after lem:rank): sections with REAL coefficients ----------------
# For such a section sigma(conj a) = conj(sigma(a)), so conj(a) is a zero whenever a is.  Claim of the paper: the index is
# the same (both orientations change by (-1)^m).  m = 1 and m = 3 are the cases in which a wrong bookkeeping would show.
print('--- conjugation: sections with real coefficients ---')
for (n, theta, mu, ah, am, tries) in [(2, 0, (0.5, 0.5), 1.0, 2.5, 60), (3, 1, (0.6, 0.4), 0.5, 5.0, 150),
                                      (4, 1, (0.7, 0.5), 1.0, 6.0, 250), (4, 0, (0.5, 0.5), 1.0, 2.0, 200)]:
    sec = Section(n, theta, L.params_Phi(*mu), rng, ah, am, real_coef=True)
    zs = sec.zeros(tries, rng)
    same = True
    nonreal = 0
    signs = []
    for a in zs:
        sg = int(np.sign(np.linalg.det(sec.intrinsic(a))))
        signs.append(sg)
        ac = a.conj()
        resc = max(abs(q) for q in sec.value(ac))
        sgc = int(np.sign(np.linalg.det(sec.intrinsic(ac))))
        same &= (resc < 1e-9 and sgc == sg)
        if abs(abs(np.vdot(a, ac)) - 1) > 1e-6:
            nonreal += 1
    print('n=%d (m=%d) theta=%d: %d zeros (%d of index +1, %d of -1; %d not conjugation-invariant), total %+d  [%.0fs]'
          % (n, n - 1, theta, len(zs), signs.count(1), signs.count(-1), nonreal, sum(signs), time.time() - t0))
    check('  conj(a) is a zero with the same index, for every zero a (m = %d)' % (n - 1), same and len(zs) > 0)
    check('  signed count = (n-1)!', sum(signs) == factorial(n - 1))

print('ALL PASS' if ok_all else 'SOME FAILED', '(float; multi-start search; %.1f s)' % (time.time() - t0))
sys.exit(0 if ok_all else 1)
