#!/usr/bin/env python3
"""R04-ode: common code for the numerical tests of Section 9.3 (Lemmas lem:even, lem:exponent, lem:bobe).

Two independent ways to evaluate g_e, g_o, b_e, b_o and the nu-derivatives of b_e:

 Engine A ("series"): the power series of Lemma lem:even(i), summed in fixed-point integer
     arithmetic (P fractional bits), with the nu-dependence carried as a truncated Taylor
     polynomial (jet) in nu, so that d/dnu and d^2/dnu^2 are exact derivatives of the truncated
     series -- no numerical differentiation.
 Engine B ("hyp2f1"): mpmath's Gauss hypergeometric function,
         g_e   = 2F1((k-m)/2, (-k-m)/2; 1/2; z),      k = sqrt(nu), z = C^2/4,
         g_o/C = 2F1((k-m+1)/2, (-k-m+1)/2; 3/2; z),
     with z d/dz from the contiguous function and d/dnu, d^2/dnu^2 from central differences
     (step 1e-30, working precision 150 digits).

On 118 random and extreme points the two engines agree to 54 digits or more in every quantity of the three
lemmas, and to 44 digits in the auxiliary difference f_3 of Step 9 (R04-ode_2_crosscheck.py).

This file only defines functions; it is loaded by the other R04-ode_*.py scripts.
"""
from fractions import Fraction
import math
from mpmath import mp, mpf, mpc

WORK_DPS = 150
mp.dps = WORK_DPS

# ----------------------------------------------------------------------------- engine A
P_BITS = 900
TOL_BITS = 240

def _series_jets(m, nu, C, par, njet, P=P_BITS, tolbits=TOL_BITS):
    """G(z;nu) = sum_s z^s/(2s+par)! prod_{i<s} ((m-par-2i)^2 - nu),  z = C^2/4  (par=0: g_e, par=1: g_o/C).
    Returns (S, D, nterms): S[k] = (1/k!) d^k G/dnu^k,  D[k] = (1/k!) d^k (z dG/dz)/dnu^k   (mpf)."""
    z = C*C/4
    assert 0 < z < 1
    one = 1 << P
    z_fx = (z.numerator << P)//z.denominator
    nu_fx = (nu.numerator << P)//nu.denominator
    mm = m - par
    nuf = float(nu)
    # from s1 on, 0 <= ((mm-2s)^2-nu) <= (2s+1+par)(2s+2+par): terms decay at least like z^s
    s1 = max(int((mm + math.sqrt(max(nuf, 0.0)))/2) + 2, int((mm*mm - nuf)/(4*mm + 6)) + 2, 4)
    omz = float(1 - z)
    t = [one] + [0]*(njet - 1)
    S = [0]*njet
    D = [0]*njet
    s = 0
    thr = one >> tolbits
    while True:
        for k in range(njet):
            tk = t[k]
            S[k] += tk
            D[k] += s*tk
        den = (2*s + 1 + par)*(2*s + 2 + par)
        a = ((mm - 2*s)**2 << P) - nu_fx
        if njet == 1:
            t = [(((a*t[0]) >> P)*z_fx >> P)//den]
        else:
            new = [(((a*t[0]) >> P)*z_fx >> P)//den]
            for k in range(1, njet):
                new.append(((((a*t[k]) >> P) - t[k - 1])*z_fx >> P)//den)   # d/dnu of the factor is -1
            t = new
        s += 1
        if s >= s1 and (s & 7) == 0:
            T = sum(abs(x) for x in t)
            if T*(int((s + 1.0/omz)/omz) + 1) < thr:      # bound for the tails of all sums
                break
        if s > 3000000:
            raise RuntimeError("series did not converge")
    scale = mpf(2)**(-P)
    return [mpf(x)*scale for x in S], [mpf(x)*scale for x in D], s

def eval_A(m, nu, C, njet=3):
    """Engine A.  m int, nu and C Fractions.  Returns dict with ge, go, be, bo and (njet=3) dbe=d b_e/dnu, d2be=d^2 b_e/dnu^2."""
    S, D, n1 = _series_jets(m, nu, C, 0, njet)
    So, Do, n2 = _series_jets(m, nu, C, 1, 1)
    Cm = mpf(C.numerator)/C.denominator
    out = {}
    out['ge'] = S[0]
    out['go'] = Cm*So[0]
    q0 = D[0]/S[0]
    out['be'] = 2*q0
    out['bo'] = 1 + 2*Do[0]/So[0]
    out['dge'] = 2*D[0]/Cm                      # d g_e/dC
    out['dgo'] = So[0] + 2*Do[0]                # d g_o/dC = G + 2 z G'
    if njet >= 2:
        q1 = (D[1] - q0*S[1])/S[0]
        out['dbe'] = 2*q1
    if njet >= 3:
        q2 = (D[2] - q0*S[2] - q1*S[1])/S[0]
        out['d2be'] = 4*q2
    out['nterms'] = (n1, n2)
    return out

# ----------------------------------------------------------------------------- engine B
MAXTERMS = 10**6      # (mpmath's default is enough on the tested range nu >= -5 m^2, m <= 60)

def _F_pair(m, nu, z):
    """(g_e, z d g_e/dz) by hypergeometric functions; nu, z mpf."""
    kap = mp.sqrt(mpc(nu))
    a = (kap - m)/2
    b = (-kap - m)/2
    F0 = mp.hyp2f1(a, b, mpf(1)/2, z, maxterms=MAXTERMS)
    F1 = mp.hyp2f1(a + 1, b + 1, mpf(3)/2, z, maxterms=MAXTERMS)
    v = m*m - nu
    return mp.re(F0), mp.re(F1)*v*z/2       # d/dz 2F1(a,b;1/2;z) = 2ab 2F1(a+1,b+1;3/2;z), ab = v/4

def _be_B(m, nu, z):
    f, zfz = _F_pair(m, nu, z)
    return 2*zfz/f

def eval_B(m, nu, C, njet=3, h=mpf(10)**(-30)):
    """Engine B.  m int, nu and C Fractions."""
    num = mpf(nu.numerator)/nu.denominator
    Cm = mpf(C.numerator)/C.denominator
    z = Cm*Cm/4
    out = {}
    f, zfz = _F_pair(m, num, z)
    out['ge'] = f
    out['be'] = 2*zfz/f
    out['dge'] = 2*zfz/Cm
    kap = mp.sqrt(mpc(num))
    a = (kap - m + 1)/2
    b = (-kap - m + 1)/2
    G0 = mp.re(mp.hyp2f1(a, b, mpf(3)/2, z, maxterms=MAXTERMS))
    G1 = mp.re(mp.hyp2f1(a + 1, b + 1, mpf(5)/2, z, maxterms=MAXTERMS))*(a*b).real*2/3      # dG/dz = ab/c * ..., c = 3/2
    out['go'] = Cm*G0
    out['bo'] = 1 + 2*z*G1/G0
    out['dgo'] = G0 + 2*z*G1
    if njet >= 2:
        bp = _be_B(m, num + h, z)
        bm = _be_B(m, num - h, z)
        out['dbe'] = (bp - bm)/(2*h)
        if njet >= 3:
            out['d2be'] = (bp - 2*out['be'] + bm)/(h*h)
    return out

# ----------------------------------------------------------------------------- derived quantities
def derived(m, nu, C, ev):
    """All quantities of Lemmas lem:even, lem:exponent, lem:bobe at one point, from the output ev of eval_A/eval_B.
    Quantities that need nu < m^2 are present only if v > 0 and the jets are available."""
    num = mpf(nu.numerator)/nu.denominator
    Cm = mpf(C.numerator)/C.denominator
    z = Cm*Cm/4
    rho = (1 - z)/z
    v = m*m - num
    q = {}
    # Lemma lem:even (iii), (iv)
    q['ge_over_bound'] = ev['ge']/(1 - z)**(mpf(m)/2)                 # claimed >= 1
    s = mp.asin(Cm/2)
    q['go_over_2s_cos'] = ev['go']/(2*s*mp.cos(s)**m)                # proof: Psi_1(s) >= 2s, i.e. >= 1
    q['go_over_C'] = ev['go']/Cm                                      # claimed > 0
    Wex = (1 - z)**(mpf(m) - mpf(1)/2)
    W = ev['ge']*ev['dgo'] - ev['go']*ev['dge']
    # (iv); W is a difference of two products which can be huge, so the error is measured against their size
    # (g_o' = g_o/C + 2 z d(g_o/C)/dz can itself cancel to nothing when (1-z)^(m-1/2) < 1e-150, hence the term g_e g_o/C)
    q['wronskian_err'] = abs(W - Wex)/(abs(ev['ge']*ev['dgo']) + abs(ev['go']*ev['dge']) + abs(ev['ge']*ev['go'])/Cm)
    # Lemma lem:bobe: d = b_o - b_e = C (1-z)^(m-1/2)/(g_e g_o); the second form has no cancellation
    q['d'] = Cm*Wex/(ev['ge']*ev['go'])                               # claimed 0 < d < 1 for nu <= m^2
    q['d_direct'] = ev['bo'] - ev['be']
    q['d_direct_abserr'] = abs(q['d_direct'] - q['d'])
    if v > 0 and 'd2be' in ev:
        b = ev['be']
        eta = -ev['dbe']
        eta2 = ev['d2be']
        c0 = mpf(2*m + 1)/3
        q['b_over_vz'] = b/(v*z)                                      # (i)  b > 0
        q['i_upper'] = b*(rho + c0)/v                                 # (i)  claimed < 1
        q['varpi2'] = rho*b*b/v                                       # (i)  claimed < 1   (Step 3)
        q['eta_over_z'] = eta/z                                       # (ii) claimed > 0   (Step 2)
        sig = v*eta/b
        q['sigma'] = sig                                              # (ii) claimed in (1/2,1)
        eps = 1/sig - 1
        q['eps'] = eps
        q['iii_ratio'] = eps*(8*m + 4)/(3*v)                          # (iii) claimed < 1  (Step 6)
        epsv = 1/v - b/(v*v*eta) - b*eta2/(v*eta*eta)
        q['iv_ratio'] = v*epsv/eps                                    # (iv) claimed in (0,1): = d_nu sigma * v/(sigma(1-sigma))
        q['dsigma_dnu'] = sig*sig*epsv
        q['rb2_ratio'] = rho*b*b*(8*m + 4)/(3*v*v)                    # eq:rb2 claimed < 1
        q['f2_ratio'] = (rho*b*b + m*b)/v                             # Step 7 claimed < 1
        q['eps_over_varpi'] = eps/mp.sqrt(rho*b*b/v)                  # Step 8 claimed < 1
        q['f1_norm'] = (v/(rho + c0) - b)*3/(v*v*z*z)                 # Step 4: -> 1 as z -> 0
        q['f3_norm'] = (eps/v - epsv)*45/(2*v*z*z)                    # Step 9: -> 1 as z -> 0
        # residuals of the differential equations are checked in R04-ode_2_crosscheck.py
    return q

def nu_grid(m):
    """nu values < m^2 used for Lemma lem:exponent (Fractions), from -5 m^2 to m^2 (1 - 1e-8)."""
    M2 = m*m
    F = Fraction
    vals = [F(-5*M2), F(-3*M2), F(-2*M2), F(-M2), F(-M2, 2), F(-m), F(-1), F(-1, 100), F(0), F(1, 100), F(1),
            F(m), F(M2, 4), F(M2, 2), F(3*M2, 4), F((m - 2)**2) + F(1, 2), F((m - 1)**2) - F(1, 2),
            F((m - 1)**2), F((m - 1)**2) + F(1, 100), F((m - 1)**2) + F(2*m - 1, 4), F((m - 1)**2) + F(2*m - 1, 2),
            F((m - 1)**2) + F(3*(2*m - 1), 4), F(M2) - 1, F(M2) - F(1, 10),
            F(M2)*(1 - F(1, 10**2)), F(M2)*(1 - F(1, 10**4)), F(M2)*(1 - F(1, 10**6)), F(M2)*(1 - F(1, 10**8))]
    vals = sorted(set(x for x in vals if x < M2))
    return vals

def nu_grid_beyond(m):
    """nu values in [m^2, m(m+1)) for Lemma lem:even(iii) (and nu = m^2 for Lemma lem:bobe)."""
    M2 = m*m
    F = Fraction
    return [F(M2), F(M2) + F(m, 4), F(M2) + F(m, 2), F(M2) + F(9*m, 10), F(M2 + m)*(1 - F(1, 10**8))]

C_GRID = [Fraction(s) for s in ("0.001 0.003 0.01 0.03 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 1 1.1 1.2 1.3 1.4 1.5 "
                                "1.6 1.7 1.8 1.9 1.95 1.98 1.99 1.999").split()]
