# R2-limits-transfer — referee report on Sections 5 and 6 (`sec:limits`, `sec:transfer`) of `paper/main.tex`

Scope: lines 332–439 of `paper/main.tex` (939 lines, unchanged during the review): the blow-up claim and the
orthogonal-polynomial reformulation, Theorem `thm:A`, Remark `rem:poisson`, Theorem `thm:B`, Theorem `thm:transfer`,
Corollary `cor:606`. Labels used below follow rule 1 of the brief: PROVED (complete written argument, re-derived by
me), MACHINE-CHECKED (exact computer algebra / exact rational arithmetic), NUMERICAL EVIDENCE (grids, high precision
or float as stated).

## Verdict

**No fatal error and no gap found in Sections 5 and 6. The statements of `thm:A`, `rem:poisson`, `thm:B`,
`thm:transfer` are correct as written and their proofs are complete; `cor:606` is a correct conditional statement.
What I found are minor imprecisions of wording and attribution (issues 1–9 below), none of which affects a theorem.**

I found no error in the statements of the brief (`notes/BRIEF.md`, sections 2–3) that concern this part: Lemma C,
Theorems A, B and C there agree with what I verified.

What I did, statement by statement:

| statement | by hand | exact machine check | numerical |
|---|---|---|---|
| `eq:Vinf` from `eq:K`, `eq:V`, `eq:Vcosh` | re-derived (PROVED) | – | raw definition vs `eq:Vinf`, 60 digits, rel. diff <= 4.3e-60 |
| proof of `thm:A`: phi'' formula, D_j > 0 (1 <= j <= m-1), D_m = (2/n)(cosh tau - 1), D_n = 1/n, D_j = 0 (j > n), case n = 2, case n = 3 | re-derived, every line (PROVED) | – | all D_j, n in {2,3,4,7,19,100,607,2000,32769}; Abel identity to 4e-60 |
| `thm:A`: V_inf(tau,theta) >= D_1 > 0 for tau != 0 | follows from the above and `lem:convex` (PROVED) | – | fixed point 2^-400 on 112 tau x (1441..2401) theta, n in {2,3,4,7,19,100}: 0 violations |
| `thm:A`, the statement itself | via `prop:criterion` (re-derived, incl. points at 0, repeated points, n = 2) | n = 3: the real solution set with a_1 = 1 is exactly the two labelled regular triangles (MACHINE-CHECKED) | multi-start search n = 3..7: only regular n-gons (float) |
| orthogonal-polynomial reformulation | identity re-derived (PROVED) | – | Gram-matrix check, 50 digits |
| `rem:poisson`: A_k formula, Poisson summation, `eq:Vinfpoisson` | re-derived; n = 2 done by hand in closed form (PROVED) | identity in rho and e^{i theta} for n in {2,3,4,5,7} (MACHINE-CHECKED, sympy) | 70 digits, n <= 100, rel. err <= 2.4e-67 |
| `rem:poisson`: consecutive translates have no common zero | proved (two lines, given in issue 4) | 2 <= n <= 3000, exact rational arithmetic (MACHINE-CHECKED) | – |
| `rem:poisson`: Toeplitz matrix PSD | proved; it is even positive definite (issue 5) | – | Cholesky at 80–200 digits, n <= 100; lambda_min for n <= 19 |
| large-shift limit, "only the term b = 0 survives" | re-derived (PROVED) | – | deviation ~ 1/H confirmed |
| `thm:B`: phi_k = r^m (2 sqrt(alpha) cosh u)^{m-k}, Lambda_k - Lambda_m = (m-k) sigma, Lambda_m = m(u-v), decomposition, \|sigma\| < \|u-v\| | re-derived (PROVED) | n = 3, alpha in {1,3}, six slices x_1 = t (MACHINE-CHECKED) | identities to 3e-59; 24006 pairs for \|sigma\| < \|u-v\|; grid 165 pairs x (1441..2401) theta: 0 violations of V >= bracket + D_1(sigma) > 0 |
| `thm:transfer`: `eq:transfer`, sign of bracket, case Y_H(r) = Y_H(s), r != s | re-derived, incl. `lem:reduction`/`eq:Ylip` (PROVED) | – | from raw `eq:fk` at shift H and at shift 0, 60 digits, rel. err <= 2.7e-59, n <= 100, H in {0,1e-6,0.3,1,7.5,1000} |
| `cor:606` | logic correct | – | hypothesis NOT verifiable by me (literature) |

Edge cases examined explicitly: n = 2 (m = 1: D_1 = cosh tau - 1, D_2 = 1/2; V_inf = cosh tau + cos theta, so the
bound V_inf >= D_1 is attained at theta = pi; `eq:Vinfpoisson` checked in closed form; 2x2 Toeplitz matrix;
`thm:B` and `thm:transfer` reduce to cosh(.) + cos theta); n = 3 (only j = 1 in the convexity range, D_2 = D_m,
D_3 = D_n); k = m (coefficient c_m cosh 0 = 1/n); equal radii (V = F_n, zeros at the Fejér zeros, handled by
`prop:criterion`); points at the origin (n' < n in `prop:criterion`; phi_k(0) = 0 for both limit systems because
2m - k >= m >= 1 and k >= 1); r = 1 and H = 0 (Y_0(1) = 0, mapped radius 1, covered by `def:PC` since it allows
s = 1); tau -> 0 (D_1 ~ tau^2 (3n-5)/n > 0); sigma = 0 with u != v (v = -u: V = cosh(2mu) - 1 + F_n > 0); r s = H + 1
(equal mapped radii, r != s); strict versus non-strict inequalities (all correct as stated: bracket >= 0, > 0 iff
H > 0 and r != s, or H = 0 and r, s on opposite sides of 1).

One structural observation, not an error: for n = 3 (and n = 2) the sum in `eq:fk` has only the term b = 0, so the
shifted system `eq:Ek` *is* S_alpha with alpha = H + 1 (f_1 = 2 r (H+1+r^2), f_2 = r^2). Hence `thm:B` alone proves
NR(3, H) for all H >= 0 without any pair criterion; I confirmed numerically that the two decompositions
(`eq:transfer` and the one in the proof of `thm:B`) agree for n = 3 (script `..._transfer.py`, part 8).

## Issues

No issue is fatal and none is a gap in a proof. Severity scale: fatal | gap | minor | typo.

**1. Lines 337–342 (opening of `sec:limits`) — minor.**
Quoted: "If a sequence of solutions escapes to infinity, then after division by the largest modulus it converges to a
solution of the homogeneous system [...] because `$f_k(Lr)/L^{2m-k}\to\binom mk r^{2m-k}$ as $L\to\infty$, locally
uniformly in $r$`".
Why it is imprecise: (a) the normalised sequence need not converge: x^(nu) = L_nu e^{i nu} P, with P a fixed regular
n-gon and L_nu -> infinity, is a sequence of solutions whose normalisations e^{i nu} P have no limit; only
subsequences converge. (b) The limit relation holds for fixed H, not along sequences with varying H (which the
paper considers in `sec:compact`): exactly,
f_k(Lr)/L^{2m-k} = sum_b gamma_{k,b} L^{-2b} r^{2b+k} ((H+1)/L^2 + r^2)^{m-2b-k},
which tends to binom(m,k) r^{2m-k} iff (H+1)/L^2 -> 0 (for n >= 3); if (H+1)/L^2 -> delta > 0 the limit is
binom(m,k) r^k (delta + r^2)^{m-k}, i.e. the system S_delta of Section 5.2. Numerically (n = 3, H = L^2, r = 0.6) the
quotient differs from the stated limit by the factor 3.78.
Corrected statement: "Fix H >= 0 (more generally, let (1+H)/L^2 -> 0). If x^(nu) are solutions with
L_nu = max_j |x_j^(nu)| -> infinity, then every limit point of x^(nu)/L_nu (limit points exist by compactness and
have largest modulus 1) is a solution of S_inf, because
f_k(Lr)/L^{2m-k} = sum_b gamma_{k,b} L^{-2b} r^{2b+k} ((H+1) L^{-2} + r^2)^{m-2b-k} -> binom(m,k) r^{2m-k} uniformly on
compact subsets of [0, infinity)." (The rigorous use in `thm:compact` is not affected: there the parameter
delta = (1+H)/||x||^2 -> 0 is the correct condition.)

**2. Lines 344–346 — minor.**
Quoted: "For distinct nonzero points, `$\Sinf$` is equivalent to the statement that `$z^m$` is orthogonal to all
polynomials of degree less than `$m$` in `$\ell^2(\{a_1,\dots,a_n\})$`, i.e. that the monic orthogonal polynomial of
degree `$n-1$` of the counting measure on `$\{a_j\}$` is `$z^{n-1}$`".
Why: the sentence is true, but its hypotheses are misplaced, and the second sentence of `thm:A` ("Equivalently: ... a
multiset of n points ..., not all zero") relies on the equivalence *without* them. The identity
sum_j a_j^k |a_j|^{2(m-k)} = sum_j a_j^m conj(a_j^{m-k}) holds for every configuration (repeated points and points at
0 included) when the inner product is <p,q> = sum_j p(a_j) conj(q(a_j)), i.e. the counting measure with
multiplicity. "Distinct" is needed only for the phrase "the monic orthogonal polynomial of degree n-1" (for
repeated points a monic polynomial of degree n-1 orthogonal to all lower degrees has norm zero, and it is not unique
if fewer than n-1 of the points are distinct); "nonzero" is not needed at all.
Corrected statement: "For every configuration a, S_inf says that z^m is orthogonal to all polynomials of degree less
than m in L^2(mu_a), mu_a = sum_j delta_{a_j} (points counted with multiplicity): indeed [identity]. If the a_j are
distinct, this means that the monic orthogonal polynomial of degree n-1 of mu_a is z^{n-1}."

**3. Line 359 and line 407 — minor.**
Quoted (l. 407): "while `$V_\infty(\sigma,\theta)\ge0$` by Theorem~\ref{thm:A}"; (l. 359) "Let `$\tau>0$`".
Why: the *statement* of Theorem `thm:A` is about solutions of S_inf; the inequality V_inf(tau,theta) >= D_1 > 0 is
established only inside its proof, and only for tau > 0. In `thm:B` the argument sigma may be negative, and in the
proof of `thm:A` itself `prop:criterion` needs all r != s, i.e. tau of both signs; the evenness of V_inf in tau is
used silently. The argument is referred to again at l. 567 ("the convexity argument of Theorem `thm:A`", Section 8)
and repeated in a variant at l. 857–863 (Section 10); both are outside my part, and I only note that a citable lemma
would serve them too.
Corrected step: state the inequality as a lemma before `thm:A` and cite it:
"Lemma. Let n >= 2. For all real tau, theta,
V_inf(tau,theta) >= D_1(tau) := cosh(m tau) - 2 c_1 cosh((m-1) tau) + c_2 cosh((m-2) tau)
 = 2 cosh((m-1) tau)(cosh tau - 1) + (2/n)(cosh((m-1) tau) - cosh((m-2) tau)) >= cosh tau - 1.
In particular V_inf(tau, .) > 0 for tau != 0, and V_inf(0, .) = F_n."
(Proof: the present proof for tau > 0; V_inf and D_1 are even in tau; tau = 0 is trivial. The closed form of D_1 and
the bound D_1 >= cosh tau - 1 are mine and optional: the closed form is cosh(m tau) + cosh((m-2) tau) =
2 cosh((m-1) tau) cosh tau together with c_1 = 1 - 1/n, c_2 = 1 - 2/n; for m >= 2 both terms are >= 0 and the first is
>= 2(cosh tau - 1); for n = 2 the expression equals cosh tau - 1. Both were also checked to 60 digits.)

**4. Lines 381–382 (`rem:poisson`) — minor.**
Quoted: "which is positive because consecutive translates of `$F_n$` by `$\pi/m$` have no common zero when `$n\ge2$`".
Why: true, but asserted without proof, and the word "consecutive" is essential: non-consecutive translates can share
zeros (for even n >= 4 the translates by pi do: n = 4, theta = pi/2), so a reader cannot simply wave it through.
Proof to insert: "The zeros of F_n are the points 2 pi l/n with l not divisible by n. If theta and theta + pi/m were
both zeros, then pi/m would be an integer multiple of 2 pi/n, i.e. n/(2(n-1)) would be an integer, which forces n = 2;
and for n = 2 the only zero is pi, while pi + pi = 0 (mod 2 pi) is not a zero."
(MACHINE-CHECKED for 2 <= n <= 3000 with exact rational arithmetic.)

**5. Lines 382–384 (`rem:poisson`) — minor.**
Quoted: "the Toeplitz matrix `$\bigl(\cosh((m-|i-j|)\tau)\bigr)_{i,j=0}^m$` is positive semidefinite, being a principal
submatrix of a positive semidefinite circulant".
Why: correct, but the circulant is not named and the conclusion is weaker than what the argument gives. The circulant
is C = (sinh(m tau) A_{i-j})_{i,j in Z/2m} (size 2m >= m+1; for n = 2 it coincides with the Toeplitz matrix); its
eigenvalues are sinh(m tau) P_rho(pi p/m) >= sinh(m tau) P_rho(pi) = sinh(m tau) tanh(tau/2) > 0. So both matrices
are positive *definite* for tau != 0, with lambda_min >= sinh(m|tau|) tanh(|tau|/2).
Suggested text: "... is positive definite, being a principal submatrix of the circulant (sinh(m tau) A_{i-j})_{i,j in
Z/2m}, whose eigenvalues are sinh(m tau) P_rho(pi p/m) > 0." Optional corollary (PROVED by the two lines that
follow; also checked numerically): since sum_{p=0}^{2m-1} F_n(theta + pi p/m) = 2m (only the mode k = 0 survives the
sum over p) and P_rho >= tanh(tau/2), `eq:Vinfpoisson` gives V_inf(tau,theta) >= sinh(m|tau|) tanh(|tau|/2). The ratio
of this bound to D_1 tends to n(n-1)/(2(3n-5)) as tau -> 0 (from sinh(m tau) tanh(tau/2) ~ m tau^2/2 and
D_1 ~ tau^2 (3n-5)/n; computed values 16.78 for n = 100, 3.29 for n = 19, 1.31 for n = 7, 0.857 for n = 4, 0.75 for
n = 3, 1 for n = 2), so near the diagonal it is the better bound for large n (about n/6 times D_1) and the weaker one
for n = 3, 4; for tau >= 1 the two bounds agree within about 20 per cent in all computed cases.

**6. Lines 427–428 (proof of `thm:transfer`) — minor.**
Quoted: "If `$Y_H(r)\ne Y_H(s)$`, the first term on the right of \eqref{eq:transfer} is positive by `$\PC(n)$`."
Why: `def:PC` is stated for 1 <= s < r only, while (e^{Y_H(r)}, e^{Y_H(s)}) can come in either order. The step uses
the symmetry V_0(R,S,theta) = V_0(S,R,theta), which is true (`eq:V` is symmetric in its two radii; checked) but not
mentioned. Fix: add "(V_0 is symmetric in its two radial arguments)".
Related strengthening worth stating (it also reduces the dependence on the exact form of the literature result,
issue 7): for H > 0 the bracket in `eq:transfer` is strictly positive when r != s, so the *non-strict* inequality
suffices: "Let H > 0. If V_0(R,S,theta) >= 0 for all R, S >= sqrt(H+1) + sqrt(H) and all theta, then every solution
x != 0 of `eq:Ek` with shift H is a regular n-gon." (Proof: the two cases of the present proof, with ">= 0" in the
first.) Only H = 0 needs strict positivity.

**7. Lines 433–439 (`cor:606` and the sentence after it) — minor (attribution; the source could not be checked by me).**
Quoted: "Assume the certified result of \cite{Khandhawit} that `$\PC(n)$` holds for `$3\le n\le606$`." and "Previously
the shifted conjecture was known for `$n\le18$` \cite{Shmalo}."
Why: as a conditional statement the corollary is correct; it is `thm:transfer` with the hypothesis PC(n). Two points
of wording remain.
(a) What has to be imported is exactly `def:PC`: the *strict* inequality V_0 > 0 for *all* 1 <= s < r (s = 1 and
r -> infinity included), for the kernel normalised as in `eq:V`. Non-strict positivity would not be enough at H = 0
(with V_0 >= 0 only, the argument of `prop:criterion` does not force equal radii). The paper describes the source only
as "a computer-assisted verification of a sufficient matrix condition" (l. 304–305); from this a reader cannot tell
whether strictness and the full range are covered. The project's archive summary of the preprint
(`reference/nr-conjecture/reports/preprints.md`; it says itself that the preprint was read only through a machine
paraphrase; I read the summary as data and did not see the preprint) reports that the computer-certified statement
is the positive definiteness of finitely many Toeplitz matrices, and that the scalar inequality V > 0 for all
0 < r < s is deduced from it through matrices that are positive definite for r != s. If that summary is accurate, the
imported inequality is strict, holds on a range containing that of `def:PC`, and uses the same kernel up to the
positive factor 2(rs)^m; then the hypothesis of `cor:606` is what the preprint claims. I could not verify this.
(b) "was known" overstates the status of an unrefereed preprint; the Introduction (l. 87–91) is careful on exactly
this point ("According to the preprints [...] We have not verified these computations").
Fix: (i) at l. 303–306 or in `cor:606`, cite the precise statements of the preprint that give V_0 > 0 for
1 <= s < r, and say that the computer-certified part is the matrix positivity from which this is deduced;
(ii) optionally use the strengthened form in issue 6, by which for H > 0 only V_0 >= 0 on
min(R,S) >= sqrt(H+1) + sqrt(H) is needed; (iii) replace "was known" by "had been announced in the preprint".

**8. Lines 360–361 and 373 — typo (notation).**
Quoted: "`$d_k=\varphi(k)$` [...] `$\varphi(t)=(1-t/n)\cosh((m-t)\tau)$`" next to "For `$\phi_k(r)=r^{2m-k}$`" in the same
proof, and "`$P_\rho(\varphi)=\sum_{k\in\Z}\rho^{|k|}e^{ik\varphi}$`" in `rem:poisson`.
Why: `\varphi` denotes an auxiliary function of t in the proof of `thm:A`, an angle in `rem:poisson` (and in the
proof of `lem:fourier`), while `\phi` is the radial system. Fix: rename the auxiliary function (e.g. g(t)) and the
angle in the Poisson kernel (e.g. P_rho(psi)).

**9. Lines 302–304 (Section 3, outside my assigned part; reported because the complete argument is in my part) — minor.**
Quoted: "`$V_0(r,s,\theta)\ge V_0(e^{|\log r|},e^{|\log s|},\theta)$`, with equality if `$\log r$` and `$\log s$` have the
same sign; so `$\PC(n)$` implies \eqref{eq:pairpos} for `$\phi=f$` at `$H=0$`".
Why: the displayed inequality does not cover the pairs s = 1/r != 1: there the right-hand side is
V_0(R,R,theta) = F_n(theta), which vanishes at the Fejér zeros, and PC(n) says nothing. The missing case is exactly
the second case of the proof of `thm:transfer` (bracket = cosh(2m log r) - 1 > 0), which is correct and covers H = 0.
Fix: replace "so PC(n) implies ..." by a forward reference: "so PC(n) implies \eqref{eq:pairpos} for phi = f at H = 0
(see the proof of Theorem `thm:transfer`, which treats also the case |log r| = |log s|)".

Suggestions that are not errors: (a) say in the proof of `thm:A` why D_m is computed separately (phi'' changes sign on
(m, n], so convexity of the interpolating function fails there; I checked this); (b) in `thm:transfer` one may add
the characterisation "for H = 0 the bracket vanishes iff (log r)(log s) >= 0"; (c) the Introduction (l. 101)
calls S_inf "the blow-up limit"; what is taken is the limit of configurations divided by their size (a blow-down, the
problem at infinity), as the title of Section 5.1 says correctly.

## Checks run

All scripts are in `code/referee/`, compute paths from `__file__`, need no input, print `RESULT: ALL CHECKS PASSED`
on the final run, and use < 100 MB. Wall times of the final runs (thmA, poisson, thmB, transfer, statement): 23 s,
44 s, 25 s, 16 s, 69 s (the last one needed up to 124 s while the machine was shared with other jobs).

| script | what it tested | result | arithmetic |
|---|---|---|---|
| `R2-limits-transfer_thmA.py` (1) | V_phi from the raw definitions `eq:K`, `eq:V` with phi_k = r^{2m-k} equals `eq:Vinf`; V(r,r,.) = F_n; n in {2,3,4,7,19,100} | max rel. diff 4.3e-60 | mpmath 60 digits |
| (2) | formula for phi'' against numerical differentiation; phi''/(tau^2 phi) >= 1 on [0,m]; phi'' < 0 somewhere on (m,n] | agree to 1e-38; min ratio 1.0; sign change beyond m confirmed for every n | mpmath 40 digits |
| (3),(4) | D_j > 0 for 1 <= j <= n, D_m = (2/n)(cosh tau - 1), D_n = 1/n, D_j = 0 for j > n, the n = 2 list; Abel identity of `lem:convex`; tau in {1e-12,...,8} | all true; identity to 4.1e-60; min_{j<=m-1} D_j/(tau^2 d_j) between 1.07 and 1.98 | mpmath 60 digits |
| (5) | fine grid V_inf(tau,theta) >= D_1(tau) > 0: 112 values of tau in [1e-12, 50], theta = pi j/N with N = 1440..2400 (all Fejér zeros on the grid) | 0 violations in 161392–268912 points per n; equality only for n = 2 at theta = pi; min_theta (V-D_1)/D_1 at tau = 1e-6: 0.25 (n=3), 0.143 (n=4), 0.956 (n=7), 3.88 (n=19), 24.1 (n=100) | tables by mpmath (150 digits), fixed point 2^-400, exact integer sums; error < (4m+8) 2^-400; not interval arithmetic |
| (6) | D_1 ~ tau^2 (3n-5)/n as tau -> 0; closed form of D_1 (issue 3); D_1 >= cosh tau - 1 | confirmed | mpmath 60 digits |
| (7) | independent implementation (trusted `nrcore.pair_V`, FFT): V_inf >= D_1 on 2000 tau x 64n theta, and sweep n = 2..60 | min (V-D_1)/D_1 >= -2.2e-12 (rounding at the n = 2 equality) | FLOAT ONLY |
| (8) | blow-up limit f_k(Lr)/L^{2m-k} -> binom(m,k) r^{2m-k}, H fixed; counter-illustration with H = L^2 | rate L^-2 confirmed; with H = L^2 the quotient does not tend to the stated limit (issue 1) | mpmath 40 digits |
| (9) | all D_j > 0 for n = 607, 2000, 32769 | true | mpmath 60 digits |
| `R2-limits-transfer_poisson.py` (1)–(3) | A_k identity and periodicity, Poisson summation, `eq:Vinfpoisson`; n in {2,3,4,5,7,19,100}, tau in {0.02,0.3,1,2.7}, random theta and Fejér zeros | errors <= 8e-71, 4.7e-67, 2.4e-67 | mpmath 70 digits |
| (3s) | `eq:Vinfpoisson` coefficientwise as an identity in rho, n in {2,3,4,5,7} | holds identically | EXACT (sympy) |
| (4) | consecutive translates of F_n by pi/m have no common zero, 2 <= n <= 3000; no theta kills all 2m translates (n <= 399) | no exception; (information) the translates by pi do share zeros for even n >= 4 | EXACT (rational arithmetic) |
| (5) | Toeplitz matrix = principal submatrix of the circulant; circulant eigenvalues = sinh(m tau) P_rho(pi p/m); Cholesky; lambda_min(T) >= sinh(m tau) tanh(tau/2); (1/n) z* T z = V_inf | all confirmed, n in {2,3,4,7,19,100}, tau in {1e-3,0.2,1,4} | mpmath 80–200 digits |
| (6) | V_inf >= sinh(m tau) tanh(tau/2) and comparison with D_1 (issue 5) | confirmed on a grid | mpmath 80 digits |
| `R2-limits-transfer_thmB.py` (0) | f_k(sqrt(1+H) x)/(1+H)^{m-k/2} -> binom(m,k) x^k (1+x^2)^{m-k} | deviation ~ 1/H (exactly 0 for n = 2, 3) | mpmath 40 digits |
| (1) | phi_k = r^m (2 sqrt(alpha) cosh u)^{m-k}; Lambda_k - Lambda_m = (m-k) sigma; Lambda_m = m(u-v); V_phi (raw definition, random alpha in [1e-3,1e3]) = [cosh m(u-v) - cosh m sigma] + V_inf(sigma,theta) | errors <= 3e-59 | mpmath 60 digits |
| (2) | \|sigma\| < \|u-v\| on 24006 pairs (random, near-diagonal down to 1e-25, \|u\| up to 120) | 0 violations; max ratio 1 - 5e-105 | mpmath 60–140 digits |
| (3) | fine grid: V_phi >= bracket + D_1(\|sigma\|) > 0 for 165 pairs (u,v) in [-8,8]^2 (8 with sigma = 0, r != s; 60 near-diagonal down to 1e-10) x (1441..2401) theta | 0 violations; the bound is attained (to rounding 1e-119) when sigma = 0 at Fejér zeros and for n = 2 at theta = pi | fixed point 2^-400 as above, coefficients from the raw phi_k |
| (4) | second differences of (cosh m(u-v), c_1 cosh((m-1)sigma), ..., c_m, 0) are >= 0 (the claim of the Introduction, l. 123–126) | true on 40 pairs per n | mpmath 60 digits |
| (5) | independent implementation (`nrcore.pair_V`): same bound on 20000 (6000 for n = 100) random pairs x 32n theta | min (V-LB)/LB >= -2.2e-10 | FLOAT ONLY |
| `R2-limits-transfer_transfer.py` (1) | `eq:fk`, `eq:hk`: explicit sums against quadrature (n <= 7); f_k(r) = r^m h_k(Y_H(r)) (n <= 100) | 1e-37; 1.3e-58 | mpmath 40/60 digits |
| (2) | `eq:Ylip` on 30000 pairs (strict for H > 0; equality for H = 0 on the same side of 1); Y_H >= arccosh sqrt(H+1); Y_H(r) = Y_H((H+1)/r) | 0 violations | mpmath 60 digits |
| (3)–(6) | `eq:transfer` with V_H from raw `eq:fk` at shift H and V_0 from raw `eq:fk` at shift 0 at the mapped radii; `eq:VH`; sign of the bracket; case r s = H+1: V_H = F_n + cosh(m log(r/s)) - 1; symmetry in (r,s); special pairs r = 1, s = 1, r = sqrt(H+1), r/s = 1 + 1e-12 | rel. errors <= 2.7e-59; 0 sign violations | mpmath 60 digits |
| (8) | n = 3: shifted system = S_{H+1}; the two decompositions agree | 4.6e-61 | mpmath 60 digits |
| (7) | V_H > 0 and V_H - V_0(mapped radii) = bracket on all 3240 pairs from 81 radii (r/sqrt(H+1) in [e^-4, e^4]) x 8n angles, n in {2,3,4,7}, H in {0,0.5,5,50} | positive; min of V_H/(cosh(m log(r/s)) - 1) over grid and the four H: 1.0000, 0.8340, 0.4473, 0.2545 for n = 2, 3, 4, 7; identity defect <= 3.2e-15 | FLOAT ONLY |
| `R2-limits-transfer_statement.py` (a) | n = 3: all real solutions of S_inf with a_1 = 1, and of S_alpha (alpha in {1,3}) on the slices x_1 = t in {1/3, 1, 5/2}: eliminants by lex Gröbner bases over Q, exact real-root isolation, exclusion of the other candidate boxes by interval arithmetic; positive control included | exactly the two labelled regular triangles in every case (9 candidate boxes, 7 excluded) | EXACT (sympy + mpmath.iv); relies on sympy's Gröbner bases and root isolation |
| (b) | multi-start least squares for S_inf (n = 3..7), S_alpha (n = 3..6, three norms), shifted system (n = 4, 5; H in {0, 2}; three norms); random, nested-polygon, near-origin and clustered starts | 2040 runs, all converged, all to regular n-gons | FLOAT ONLY |
| (c) | the pair identity of `prop:criterion` in its general form (any configuration, residuals E_k on the right) for S_inf, S_alpha, f at H = 0 and H = 2.5, with 0, 1, n-2 points at the origin | defect <= 2.3e-51 | mpmath 50 digits |
| (d) | S_inf residuals = <z^m, z^{m-k}>; monic orthogonal polynomial of degree n-1 is z^{n-1} for the regular n-gon and not for a perturbed one | confirmed | mpmath 50 digits |

Defects of my own scripts that were found and fixed during the work (a non-monotone series truncation, 15-digit
rounding of isolating-interval endpoints, a least-squares method that stalled at coordinates equal to 0, two
tolerances that were too tight at exact equality cases); none of them concerned the paper.

## What I could not verify

1. **The literature input of `cor:606`.** I had no access to the preprints cited as `Khandhawit` and `Shmalo` (this
   is not a literature task, so no web access). I could not check that the statement certified there is literally
   `def:PC` (strict, all 1 <= s < r, same kernel), nor the claim "previously known for n <= 18". The only information
   I have is the archive summary quoted in issue 7, which is second-hand and by its own account based on a machine
   paraphrase. See issues 6 and 7 for how to make the corollary less sensitive to this.
2. **Novelty** of `thm:A` (the orthogonal-polynomial characterisation of regular polygons) and of `thm:B`,
   `thm:transfer`: not examined.
3. **`prop:criterion`, `lem:convex`, `lem:reduction`, `lem:fourier`** belong to another referee's part. I re-derived
   them and my checks exercise them (general pair identity, Abel identity, f_k = r^m h_k(Y_H), `eq:Ylip`), but I did
   not referee their text line by line, apart from the remark in issue 9.
4. The kernel computations are on finite grids: they are NUMERICAL EVIDENCE for the inequalities, which are PROVED
   by the written arguments; they are not a computer proof on the continuum (no interval arithmetic over boxes).
5. Statement-level exact verification was possible only for n = 3 (a Gröbner basis for n = 4 did not finish within
   the time limit with sympy); for n = 4..7 the search for other solutions is float multi-start and cannot exclude
   solutions with tiny basins of attraction. The proofs do not depend on this.
6. The use of `thm:A` and `thm:B` on the sides of the parameter rectangle in `thm:compact` (Section 7) was checked
   only for matching hypotheses (a != 0; alpha = delta in (0, infinity)), not refereed.
7. The LaTeX was read as source; it was not compiled (no LaTeX installation).
