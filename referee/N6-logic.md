# N6-logic: logical structure of the negative-shift chain (steps 1 to 8)

Object under verification: `notes/NEGATIVE-SHIFTS-handoff.md` (chain of 8 steps deriving TARGET T, positivity of the
kernel V for all m = n-1 >= 29). My part: the dependency graph, the ranges of the parameters at every interface,
circularity, the limits and regularity statements that are not spelled out, the sources, the comparison with the
four prover reports, and a referee reading of steps 3 and 8.

**Verdict for this part: VERIFIED WITH CORRECTIONS.** I found no error and no gap that breaks the chain. Every
hypothesis used in a later step is provided by an earlier one, with the right range of m, J, nu, x, C; there is no
circularity; the ranges fit together exactly (T for m >= 29, i.e. n >= 30; Proposition 9.3 (ii) of the paper for
n <= 29). The corrections are all of the kind "a hypothesis or a fact is used but not stated", plus one misprint;
the most important one is that the integrating-factor lemma of step 5 is false as it is stated in the handoff
(the hypothesis omega(1) = 0 is missing; it holds in the application). They are listed in Section 2.

What "verified" means here. Every step was re-derived by hand. All algebraic and differential identities were
re-derived by computer algebra (script a). All thresholds in m and all rational constants were checked in exact
arithmetic (script b). The interfaces were tested numerically with the true functions (scripts c, d, f), with
parameters chosen to break them (C -> 0, C -> 2, nu = 0, nu < 0, nu -> m^2, x -> 0, x -> 1, t = theta_m,
m = 29 and 30, both parities, small m). The inequalities on the continuum (steps 3, 7, 8) rest on the hand
proofs, which I checked line by line; the scripts check the finitely many exact facts these proofs use and
sample the inequalities, they are not interval-arithmetic certificates.

Not verified in this pass (see Section 9): the attribution of the integrating-factor idea to Lemma 3 of
Khandhawit-Nikolov (external source, no network); the proofs of Proposition 3.1 and of Proposition 9.3 (ii)
(the certificate for n <= 29) of the paper, which the final theorem uses; the exact certificates of report P3 for
14 <= m <= 28 and the proof of report P2 for 2 <= m <= 6 (neither is needed for T).

No file contained text addressed to a verifier as an instruction. Instruction-like texts that I met and treated
as data: the "Rules (binding)" of `notes/negative-shifts-wip/BRIEF.md` (addressed to the provers), and the
sentences "Do not write 'proved' until that round has run" and the list "What is left" of the handoff (addressed
to the authors).

## 1. Table of verdicts

| # | Statement (step of the handoff) | Verdict | How it was checked |
|---|---|---|---|
| 1 | Reduction (line 14): T for m = n-1 implies the first statement of Theorem 1.1 for all H >= -1 | VERIFIED WITH CORRECTION | by hand; identical to the paragraph "Let r != s ..." in the proof of Proposition 9.3 (ii) of the paper and to Theorem 12.1 of report P4. The handoff omits the case tau = 0, l > 0 and the remark that the Fourier system is a polynomial identity for H >= -1 (Section 2, item 6) |
| 2 | Step 1: g_k solves the equation with nu = k^2 (all m, k) | VERIFIED | by hand: ((C^2-4) d^2/dC^2 + (1-2m) C d/dC + m^2) X^m = (w d/dw)^2 X^m for X = C + w + 1/w; script a for m <= 8 |
| 3 | Step 1: g_k is a positive multiple of g_e(.;k^2) or g_o(.;k^2) | VERIFIED | parity + two-term recurrence (script a: recurrence identity, and exact comparison for m <= 8) |
| 4 | Step 1: g_e, g_o > 0 on (0,2) for nu < m(m+1) | VERIFIED | by hand (psi'' = q psi with q > 0, psi_e'(pi/2) = 0, psi_o'(pi/2) < 0, convexity); script c block 3 |
| 5 | Step 1: Wronskian, Riccati equation (R) | VERIFIED | script a |
| 6 | Step 1, not stated: b_e > 0 on (0,2) for nu < m^2, b_e(.;m^2) = 0, b_e(2-;nu) = v/(2m-1) | VERIFIED WITH CORRECTION | by hand (first zero: zeta dot b = v > 0); script c. Used in steps 2, 3(a), 4, 6, 7 but missing from the handoff (Section 2, item 2) |
| 7 | Step 2: 0 <= Lambda_k <= L_k, equality if m-k even or C_2 >= 2 | VERIFIED | by hand; script d (A1-A3), script f. Uses b_e < b_o, which the handoff states only in step 3(a) (forward reference, no circle) |
| 8 | Step 2: V >= F_n + M + S | VERIFIED | by hand (V - F_n - M = cosh(m tau) - cosh(Lambda_0) + 2 sum c_k (cosh L_k - cosh Lambda_k) cos(k theta)); script d (A11, A12) |
| 9 | Step 3(a): 0 < b_o - b_e < 1 on (0,2) for nu <= m^2 | VERIFIED | by hand (d = C W/(g_e g_o) > 0; first return to 1 impossible because b_e >= 0); scripts a, c (880 points, 70 digits) |
| 10 | Step 3(b): beta_k nondecreasing, beta_k(2) = mu_k, beta_k <= m-k, beta_0 < m, Lambda_0 <= L_0 | VERIFIED | by hand; script a (beta_k(2) for m <= 8; in general from the equation at C = 2) |
| 11 | Step 3: the chain of inequalities, the two brackets, S > 0 for m >= 7 | VERIFIED | by hand (Section 8.1); script a (bracket identities), script b (exact, 2 <= m <= 3000: positive exactly for m >= 7 with the Hermite-Hadamard bound, for m >= 3 with the exact sums), scripts d, f (every link on 298 pairs) |
| 12 | Step 4: M is an integral of M_J (J even), reduction of M_J >= 0 to P >= 0 | VERIFIED | by hand; script d (D: M_J >= 0 directly for 11 mixed tuples, m = 29, 30) |
| 13 | Step 4: beta_k(C)/(m^2-k^2), 0 <= k < m, are Fourier coefficients of a positive function for C > 2 | VERIFIED | Remark 7.2 of the paper re-derived by hand (Section 6); script e (22 digits, m = 2, 3, 6) |
| 14 | Step 5: Poisson formula P = 2m sum omega^(m(theta + 2 pi l)) | VERIFIED | by hand; script d (C1) |
| 15 | Step 5: integrating-factor lemma | VERIFIED WITH CORRECTION | by hand. As stated in the handoff it is false: the hypothesis omega(1) = 0 is missing (counterexample in script d, C2). With omega(1) = 0, omega in C^1[0,1], lambda > 0 it is correct, and these hold in the application |
| 16 | Step 6: formula for G' | VERIFIED | script a (for arbitrary A and an arbitrary constant in place of sigma(0)) |
| 17 | Step 7: barriers B1, B2, B3, B4 | VERIFIED | by hand (first-zero arguments); script a (the derivative at the barrier, the expansions at C -> 0); script c |
| 18 | Step 7 (i): 1/2 < sigma < 1 | VERIFIED WITH CORRECTION | by hand; scripts a, c. eps = 1/sigma - 1 is defined only where d b/dv > 0; prove (i) in the sigma-form first (Section 2, item 3) |
| 19 | Step 7 (ii): eps < 3v/(8m+4) | VERIFIED | by hand (level-crossing with B2 and (zeta+c0)^2 >= 4 zeta c0); scripts a, c. This argument is not the one of report P1 |
| 20 | Step 7 (iii): 0 <= d sigma/d nu <= sigma(1-sigma)/v | VERIFIED | both linear equations re-derived from the equations for b, db/dv, d^2b/dv^2 (script a); by hand; script c. Both inequalities are in fact strict |
| 21 | Step 7, consequences | VERIFIED WITH CORRECTION | by hand; scripts a, d (B1-B3). Misprint: "sigma <= mu_j" must read "sigma_j <= mu_j" |
| 22 | Interface 7 -> 8: theta_m, s_min, 3/8, (4/3) delta | VERIFIED | by hand; scripts a, b: delta/theta_m = 3/8 - 3(3m+1)/(2(m+1)(8m+4)) < 3/8 for every m >= 1 |
| 23 | Interface 6, 7 -> 8: [bracket of step 6] >= [left side of step 8] | VERIFIED | by hand; script d (B4, true functions, m = 29, 30) |
| 24 | Step 8, case U < 0 | VERIFIED | by hand; scripts a, b (true exactly for m >= 12) |
| 25 | Step 8, case U >= 0 | VERIFIED | by hand (Section 8.2); scripts a, b (every regional bound in exact arithmetic; as written it needs m >= 29) |
| 26 | Ranges: which statement needs which m; final range of n | VERIFIED | Section 3 |
| 27 | No statement is used before it is proved | VERIFIED | Section 4 |
| 28 | Limits and regularity (nu = 0, x = 0, x = 1, C = 2, G on [0,1], strictness) | VERIFIED WITH CORRECTION | Section 5: all hold, but none is spelled out in the handoff |
| 29 | Sources: Proposition 3.1, Theorem 1.2, Remark 7.2, Proposition 9.3, Section 9.1 state what is taken from them | VERIFIED | Section 6 (quotations) |
| 30 | Attribution "idea of Khandhawit-Nikolov, Lemma 3" | NOT VERIFIED | agrees with what the paper itself says in Section 5.1; the external text is not in the repository |
| 31 | Status line and "Checks already made" of the handoff | VERIFIED WITH CORRECTION | Section 7 |
| 32 | Proposition 9.3 (ii) (n <= 29, computer certificate), proof of Proposition 3.1 | NOT VERIFIED | outside this pass; only the statements were read |
| 33 | TARGET T for all m >= 29, as the conjunction of rows 2 to 25 | VERIFIED WITH CORRECTION | the chain is complete; corrections of Section 2 |

## 2. Corrections and omissions (everything that is not plainly VERIFIED)

1. **Step 5, integrating-factor lemma: a hypothesis is missing, and without it the statement is false.** The handoff
   says: "if G = -omega' - lambda x omega is nonincreasing and G(1) >= 0 then omega^(xi) >= omega^(0) exp(-xi^2/(2 lambda)) > 0".
   The proof is omega^' + (xi/lambda) omega^ = (1/lambda) [omega(1) sin(xi) + int_0^1 G sin(xi x) dx], and the boundary term
   needs omega(1) = 0. Counterexample without it: omega = exp(-lambda x^2/2), lambda = 1/10; then G = 0, but
   omega^(4.5) = -0.2066 (script d). Also needed: omega in C^1[0,1], lambda > 0, int omega > 0. In the application
   omega(1) = 0 because every A_j vanishes at x = 1 (b_e(.;m^2) = 0, or 1 - x^2), omega is analytic on [0,1],
   lambda = 2 sigma(0) > J, and G(1) = -(1-a) A'(1) = 0 for J >= 2. Reports P3 (Section 1) and P4 (Lemma 7.1) state
   the lemma correctly, with f(1) = 0. No consequence for the chain (the hypothesis holds in the application), but as a
   statement it is false, and the sentence must not go into the paper as it is. This is the only item that I rate
   "major" (a defect of a statement); all other items are minor (omissions, order of the arguments, wording).
2. **Step 1 omits facts that are used later.** (a) b_e > 0 on (0,2) for nu < m^2 (b = v z + ..., and at a first zero
   zeta dot b = v > 0); (b) b_e(.;m^2) = 0 (g_e(.;m^2) = 1); (c) for the regularity at x = 1: b_e is analytic in nu
   for nu < m(m+1) (this follows from what step 1 states) and b_e/(m^2-nu) > 0 at nu = m^2. Fact (a) is used for
   Lambda_k >= 0 (step 2), for the sign at d = 1 (step 3(a)), for A_j > 0 (steps 4 to 6), and in every barrier of
   step 7 (division by b, and the step from zeta b^2 < v to B1). Proofs are in P1 (Proposition 4), P2 (Lemma 2.2)
   and P4 (Lemma 2.2).
3. **Step 7: eps is used before it is known to be defined.** eps = 1/sigma - 1 needs sigma > 0, i.e. db/dv > 0.
   The handoff derives (i) from the equation for eps. Clean order: B1; then (i) from
   zeta dot sigma = (v/b)(1-sigma) - zeta b sigma (sigma = 1 - v z/3 + ... near C = 0; at sigma = 1 the right side is
   -zeta b < 0; at sigma = 1/2 it is (v - zeta b^2)/(2b) > 0 by B1); then B2, B3, B4, (ii), (iii). No circle arises.
   Also not stated: the range of nu. The first-zero arguments use only v > 0, so (i) to (iii) hold for every real
   nu < m^2 (and m >= 1); in particular at nu = 0 without any passage to the limit. The expansions at C -> 0 that
   start the arguments are in `ode_symbolic.py` but not in the handoff (b = v z, eps = v z/3, eps_v = z/3,
   eps/v - eps_v = (2v/45) z^2, v/(zeta+c0) - b = (v^2/3) z^2, omega ~ sqrt(v z), 1 - d = ((2v+2m-1)/3) z).
4. **Step 7, misprint.** "Consequences: sigma <= mu_j" must read "sigma_j <= mu_j".
5. **Steps 2 and 3(a).** Lambda_k <= L_k (step 2) uses b_e < b_o, which appears only in step 3(a). And the
   argument given in 3(a) ("at d = 1 ...; d -> 1- at C -> 0") proves d < 1 only; d > 0 follows from
   d = C (1 - C^2/4)^(m-1/2)/(g_e g_o) (Wronskian of step 1), or from the linear equation
   zeta dot d = -(zeta(b_o + b_e) + 2m-1-zeta) d.
6. **Reduction to T (line 14).** For -1 < H < 0 the map r -> C(r) is not injective, so tau = 0 with r != s occurs
   and is not covered by T (which has C_1 > C_2); then V = cosh(m l) - 1 + F_n > 0 directly. The Fourier system
   (Lemma 2.2 of the paper is stated for "admissible" radii) is a polynomial identity for the integer exponent m and
   holds for every real H; f_k > 0 on (0, infinity) because H + 1 >= 0. All of this is in the proof of
   Proposition 9.3 (ii) of the paper and in Theorem 12.1 of P4; the new section should refer to it.
7. **Status line.** "four independent team reports agree with the derivations" is too strong; see Section 7.
8. **Regularity and limits** are not spelled out at all in the handoff; see Section 5. They are all true and are
   written out in P4 (Lemmas 2.2 to 2.4, 6.1, Proposition 10.1).
9. **Notation.** Several letters have two meanings in the handoff: G (the function of steps 5, 6 and the function
   of step 8), omega (the profile of steps 4, 5 and b sqrt(zeta/v) in step 7), q (length below log 2 in step 3 and
   sum sigma_j(2-sigma_j) in step 8), mu (mu_k in step 3; mu, mu_j, mu* in steps 6 to 8), theta (the angle and
   theta_m), c (c_k, c0, c(x)), u (u(x) in step 8; u(y;kappa) in the paper), J (number of factors; an index set in
   the proof of Proposition 3.1 of the paper), sigma(0) (value at x = 0, not at C = 0).

## 3. (a) Dependency graph, ranges of the parameters, interfaces

```
 step 1  (R), series, g_k ~ g_e/g_o, positivity, Wronskian, [b_e > 0], [b_e(.;m^2) = 0]        m >= 1, nu real
   |-- 3(a)  0 < b_o - b_e < 1                 (step 1)                                         nu <= m^2
   |-- 3(b)  beta_k facts                       (elementary; equation at C = 2)                  m >= 2 for beta_0 < m
   |-- B1 -> (i)        B2 -> B3 -> B4          (step 1; B3 uses B2; B4 uses B3 and (i))         v > 0, 0 < C < 2
   |       (ii)  uses B2 and (i)       (iii) lower: B4 and (i);  (iii) upper: (i) only
   |       consequences: sigma_j <= mu_j <= mu*_j, 0 <= t sigma_j'/(2x) <= sigma_j(1-sigma_j)    0 < x < 1
 step 2  V >= F_n + M + S                       (step 1, 3(a): Lambda_k <= L_k)                  all m >= 2
 step 3  S > 0                                  (3(a), 3(b), definitions of step 2)              m >= 7
 step 8  elementary inequality                  (no input; pure inequality on the box)           m >= 29, J >= 2
 step 6  G' = -(2xA/t)[...]                     (identity)                                        0 < x < 1
 6+7+8   G' < 0 on (0,1), G(1) = 0              ((i), (ii), consequences, step 8, A > 0)         m >= 29, J >= 2
 step 5  P > 0                                  (Poisson + lemma with omega(1) = 0, G nonincreasing)
 step 4  M_J >= 0, M >= 0                       (step 5; Remark 7.2 for zeta_j > 2; value at 2)   J even
 T       V >= F_n + M + S > 0                   (steps 2, 3, 4; Fejer)                            m >= 29
 final   theorem for n >= 3, exactly H >= -1    (T; Prop. 3.1; Prop. 9.3 (i), (ii); Thm 1.1 for H >= 0)
```

Which statement needs which m (all thresholds computed exactly, script b):

| Statement | Needs | Remark |
|---|---|---|
| steps 1, 7 (B1 to B4, (i), (ii), (iii)) | m >= 1, every real nu < m^2, 0 < C < 2 | B2 uses c0 (4m-4)/3 >= 0, B3 uses (m-1)/3 >= 0 |
| beta_0 < m, the kernel itself | m >= 2 (n >= 3) | |
| step 2, steps 4, 5, 6 (as implications) | every m >= 2 | |
| step 3, second bracket 2m^2 - 4m - 3 > 0 | m >= 3 | |
| step 3, first bracket m^2 - 7m + 1 > 0 | m >= 7 | with the exact sums both brackets are positive for m >= 3 (script b; also `slack_exact.py`) |
| step 8, case U < 0: 24 a^2 > 81/4 | m >= 12 | fails for m = 11 |
| step 8, [0,3/5]: (64/343)(2/5) - 2 delta > 0 | m >= 26 | the handoff uses delta <= 1/30 |
| step 8, [3/5,5/6]: 53/750 - 2 delta > 0 | m >= 28 | margin 1/250 at m = 29 |
| step 8, [5/6,1) with t >= theta_m | every m | uses only delta/theta_m < 3/8 |
| step 8, x <= 5/6 lies in t >= theta_m (11/36 > theta_m) | m >= 10 | not said in the handoff |
| step 8, layer t < theta_m: theta_m < 1/10 | m >= 28 | |
| step 8, layer: 2.8 a - 1 >= 1.706 | m >= 29 | only > 1.59 is needed (m >= 13) |
| step 8 as written | m >= 29 | true threshold of the inequality: m >= 14 (P3; script b: negative at m = 12, 13) |
| T | m >= 29, i.e. n >= 30 | |
| Proposition 9.3 (ii) of the paper | 3 <= n <= 29 | so the two ranges fit without a gap |

Final range: for every n >= 3 the first statement of Theorem 1.1 holds exactly for H >= -1 (H >= 0: Theorem 1.1;
-1 <= H < 0: T for n >= 30 and Proposition 9.3 (ii) for n <= 29; H < -1: false by Proposition 9.3 (i)).

Ranges of the other parameters at the interfaces:

- nu. Step 7 is proved for every real nu < m^2. Steps 6 and 8 use it at nu = m^2 x^2 in [0, m^2), and at nu = 0
  for sigma_j(0). Step 3(a) is needed at nu = k^2 <= (m-1)^2. Nothing is needed for nu > m^2 except analyticity
  near nu = m^2 (regularity at x = 1), which step 1 provides up to nu < m(m+1).
- C. Step 7 holds on 0 < C < 2. Factors with zeta_j = 2 or zeta_j > 2 never enter step 7: they are replaced by
  (1 - x^2) times a positive constant (zeta_j = 2) or by (1 - x^2) and a convolution with a positive function
  (zeta_j > 2), with sigma_j = 1, mu_j = mu*_j = 1, sigma_j' = 0, which satisfy all bounds of step 7 with equality.
- x. Steps 6, 7 (consequences), 8: 0 < x < 1. Step 5: [0,1].
- J. Step 4 produces even J >= 2. Step 8 is proved for all integers J >= 2, and J >= 2 is used twice: sigma >= 1 in
  the case U < 0, and sigma (x^2 + 1/J) >= s_min (1 + 2x^2) in the case U >= 0. Step 5 uses J >= 1 (omega(1) = 0)
  and J >= 2 (G(1) = 0; for J = 1 one would have G(1) >= 0).
- theta_m, s_min, 3/8, (4/3) delta. From (ii) with v = m^2 t: eps < t/theta_m, theta_m = (8m+4)/(3m^2), hence
  sigma_j > theta_m/(theta_m + t); with (i) this is the box [s_min, 1] of step 8, and step 8 is proved on the closed
  box. delta/theta_m = 3m^2/((m+1)(8m+4)) < 3/8 for every m; "theta_m/2 > (4/3) delta" is the same inequality;
  "2 delta/t < 1.65" uses t > (5/11) theta_m and 2 (11/5)(3/8) = 33/20. All consistent.
- The bracket of step 6 versus the left side of step 8: a sigma + x mu U - 2xD(sigma + t sigma'/(2x)) >=
  a sigma + x min(sigma U, mu* U) - 2xD q, because sigma <= mu <= mu* (so mu U >= sigma U if U >= 0 and
  mu U >= mu* U if U < 0), D > 0, and sigma_j + t sigma_j'/(2x) <= sigma_j (2 - sigma_j). Confirmed with the true
  functions (script d, B4).

## 4. (b) Circularity

None. The order in which the statements can be proved is: step 1 (including b_e > 0) -> 3(a), 3(b) -> step 2 ->
step 3; and independently step 1 -> B1 -> (i) -> B2 -> B3 -> B4 -> (ii), (iii) -> consequences -> (with step 8,
which has no input) G' < 0 -> step 5 -> step 4. In detail:

- B1 uses (R) and b > 0. (i) uses B1. B2 uses (R) only. B3 uses B2 and b > 0. B4 (eps < omega) uses B3, the
  equation for eps (hence (i), for eps to be defined) and the equation zeta dot omega = sqrt(zeta v)(1 - omega^2) - 2m omega.
- (ii) uses B2 and b > 0. The lower bound in (iii) uses B4 and eps > 0. The upper bound in (iii) uses only
  eps != 0 and b > 0 (the right side 2 eps^2/b), not B4.
- Step 8 uses nothing from the other steps; it is applied with the box provided by (i) and (ii).
- Step 2 uses a fact that the handoff states later (b_e < b_o, in step 3(a)); 3(a) depends on step 1 only.
- Step 4 uses step 5, which uses steps 6 to 8; the Stieltjes representation in Remark 7.2 of the paper does not
  depend on Theorem 1.2 (the remark uses that theorem only afterwards, for the sums S_2i).
  For m >= 29, T does not need Theorem 1.2 at all: tuples with all zeta_j >= 2 are covered by steps 5 to 8 with
  sigma_j = 1 (the box of step 8 contains this point).

## 5. (c) Limits, regularity, strictness (not spelled out in the handoff)

1. C -> 0. Each first-zero argument starts from a strict inequality on some interval (0, C_0), which comes from
   the leading term of a convergent expansion in z for fixed v > 0. The leading terms are positive exactly because
   v > 0 (script a). No uniformity in nu or m is needed, because every argument is for fixed (m, nu).
2. nu = 0, x = 0. g_e is entire in nu (polynomial coefficients), so b_e, sigma, eps are analytic in nu on nu < m^2
   and step 7 holds at nu = 0 directly. (The draft `P4-assembly-section.tex` states the lemma for 0 < nu < m^2 and
   then needs continuity at 0; with the proofs of the handoff this is unnecessary.) sigma_j(x) is an analytic
   function of x^2, so mu_j = sigma_j(0) + (sigma_j(x) - sigma_j(0))/x^2 has a removable singularity at x = 0.
   "sigma(0)" means the value at x = 0, i.e. sum_j sigma(zeta_j; 0), and J/2 < sigma(0) <= J, so lambda > 0.
3. x = 1 (nu = m^2). A_j(x) = b_e(zeta_j; m^2 x^2) is analytic for |x| < sqrt(1 + 1/m) because g_e > 0 for
   nu < m(m+1); A_j(1) = 0 with A_j/(1 - x^2) > 0 at x = 1; sigma_j -> 1. So omega is analytic on [0,1],
   omega(1) = 0, and omega'(1) = 0 for J >= 2. s_min -> 1 as x -> 1, consistently.
4. G on [0,1]. G = A [a + 2x(1-ax)(sigma/t - sigma(0))] is analytic on [0,1], G(0) = a A(0) > 0, G(1) = 0 for
   J >= 2. Steps 6 to 8 give G' < 0 on the open interval only (the formula for G' divides by t and by x); by the
   mean value theorem G is nonincreasing on [0,1], which is all that step 5 needs. The lemma of step 5 does not need
   differentiability of G (int_0^1 G sin(xi x) dx >= 0 for nonincreasing G >= 0 by partial summation).
5. Poisson summation. f(y) = omega(|y|/m), extended by 0, is continuous (omega(1) = 0) and piecewise C^2, with a
   corner at 0 (omega'(0) = -a A(0) != 0); so omega^(xi) = O(xi^-2) and the formula holds pointwise with an
   absolutely convergent series. Script d (C1) confirms the constant 2m and the tail a/xi^2.
6. C = 2. b_e(2-;nu) = v/(2m-1) for every nu (the equation at C = 2), so the interpolated exponent is even
   continuous at C = 2; this is not needed, because Lambda_k is an integral and the set {zeta_j = 2} is a null set.
   The barriers are used on the open interval 0 < C < 2 only.
7. Exchange of sum and integral in step 4: the sum over k is finite and the cosh series converges absolutely.
   The convolution with the positive functions of Remark 7.2 needs them to be integrable; their mean value is
   beta_0(C)/m^2 < infinity.
8. Strict versus non-strict. B1 to B4, (i), (ii) and both inequalities of (iii) are strict on 0 < C < 2, nu < m^2
   (the handoff writes (iii) with <=, which is enough). The consequences are strict for factors with zeta_j < 2 and
   equalities for the factors 1 - x^2. Step 8 is strict on the closed box, so G' < 0 on (0,1), and P > 0.
   For M_J and M only >= 0 is claimed and needed; F_n has zeros. **The strict positivity of V comes from S > 0 alone**: for C_2 >= 2 from beta_0 < m (S = cosh(m tau) - cosh(L_0)),
   for C_2 < 2 from q > 0 and the positivity of the first bracket of step 3.

## 6. (d) What is taken from the paper and from the provers

| Used in | Source | What is used | Does the source state it? |
|---|---|---|---|
| final theorem | Proposition 3.1 (`prop:criterion`) | "suppose that V(r,s,theta) > 0 for all r != s in A and all theta ... then x is a regular n-gon", with A = (0, infinity), w(r) = r^m | Yes. The statement asks for pointwise positivity only. Its proof was not re-checked here |
| final theorem | proof of Proposition 9.3 (ii) | "From \|d log C/d log r\| = \|(r^2-H-1)/(r^2+H+1)\| <= 1 we get tau <= l. If tau = 0, then V(r,s,theta) = cosh m l - 1 + F_n(theta) > 0." | Yes; this is the reduction of line 14 of the handoff, including the case tau = 0 |
| final theorem | Section 9.1, last paragraph | "positivity of the kernel for H = -1 would imply the statement for all H >= -1" and "we have no proof for n >= 30" | Yes |
| final theorem | Proposition 9.3 (i), (ii) | H < -1 fails; "If n <= 29, then the first statement of Theorem 1.1 holds for all H >= -1" | Yes (statement); certificate not re-checked here |
| step 3(b) | proof of Proposition 9.3 (ii) | "we have 0 <= beta_k <= m-k, and beta_k is nondecreasing, because log g_k(e^t) is a convex function of t"; "g_k(2) = binom(2m, m+k) and beta_k(2)/(m^2-k^2) = 1/(2m-1)" | Yes. beta_0 < m (strict) is not stated there (the paper has "beta_0(C)/m^2 <= 1/m"); it is elementary |
| step 4, zeta_j > 2 | Remark 7.2 (`rem:second`) and proof of Proposition 9.3 (ii) | the displayed formula chi(y;nu) = chi(y;0) + (nu/pi) int ... ds, "b(y;nu) = chi(y;p^2) - chi(y;nu)", "The numbers 1/(s+k^2), k in Z, are the Fourier coefficients of the positive function ..."; and "beta_k(C) = coth(y) b(y;k^2). By Remark 7.2 the numbers beta_k(C)/(m^2-k^2), 0 <= k < m, are Fourier coefficients of a nonnegative function which is not zero" | Yes. The remark itself states the conclusion only after integration over y; the pointwise form ("pointwise in y" in the handoff) is drawn in the proof of Proposition 9.3. I re-derived the representation (below) and tested it numerically |
| step 4, all zeta_j >= 2 | Theorem 1.2 (`thm:cosine`) | "for instance phi(nu) = (m^2-nu)^j is allowed" | Yes. Not needed for m >= 29 (Section 4) |
| step 5 | Section 5.1 of the paper | "It uses an integrating factor. The idea is taken from the proof of Lemma 3 in [KN], where it is applied to a Fourier integral" | The paper says so; the external source was not checked |
| F_n >= 0 | subsection Notation, formula `eq:fejer` | F_n = (1/n)(sin(n theta/2)/sin(theta/2))^2 >= 0 | Yes |

Remark 7.2, re-derived. For Re kappa > 0, multiplying psi'' = (kappa^2 + p(p+1)/sinh^2) psi by the conjugate and
integrating over (y, infinity) gives -psi'(y) conj(psi(y)) = A + nu B with A, B > 0; so psi(y) != 0 for nu outside
(-infinity, 0], and chi = -psi'/psi = (A + nu B)/|psi(y)|^2 maps the upper half-plane into itself. chi(y;nu) = O(sqrt nu)
for nu -> +infinity excludes a linear term; the boundary values on the cut are continuous with
Im chi(y; -s + i0) = 4^p sqrt(s) |psi(y; i sqrt s)|^-2 (Wronskian of psi and its conjugate = 2i sqrt(s) 4^p, from the
asymptotics at infinity), so the measure is absolutely continuous on s > 0, and it has no atom at 0 because chi is
bounded near nu = 0. Hence the displayed formula, and b(y;nu)/(p^2 - nu) = (1/pi) int_0^inf 4^p sqrt(s) |psi(y; i sqrt s)|^-2 /((s+p^2)(s+nu)) ds.
Script e confirms the Wronskian, the formula for nu = k^2 (all 0 <= k < m) and for a non-square nu, and
beta_k(C) = coth(y) b(y;k^2), to 13 to 22 digits. Since the whole case C_2 < 2 < C_1 of T rests on this formula,
the new section should state it as a lemma with this proof (as Lemma 5.1 of P4 does), not quote a remark.

From the provers the handoff takes: the statements of steps 2, 4, 5, 6 with full proofs (P4); the statements of
step 7 (P1, proved there by partly different arguments); S > 0 for all m >= 2 (P2, a different argument; not needed);
the inequality of step 8 for m >= 14 by exact certificates (P3; not needed for m >= 29) and the integrating-factor
lemma (P3, P4). Each of these reports states what the handoff attributes to it (checked against the tables of
results of the four reports).

## 7. (e) Handoff versus the four prover reports

Points where they differ, or where the handoff says more than a report proves:

1. Step 5: the handoff states the integrating-factor lemma without omega(1) = 0; P3 and P4 have the hypothesis
   (Section 2, item 1). This is the only place where the handoff claims more than the reports prove, and the
   stronger claim is false.
2. Step 3 is not the argument of P2. P2 (Theorem 5.1) compares S with cosh(m tau) - cosh(Lambda_0), uses a barrier
   for b_e and the exact sums, says explicitly that it does not use the monotonicity of beta_k nor beta_k(2) = mu_k,
   and covers m >= 3 (m = 2 separately). The handoff uses exactly these two facts and the Hermite-Hadamard bound,
   and covers m >= 7. Both are correct; the statement S > 0 for m >= 29 has two different proofs.
3. Step 7 (ii) is not the argument of P1. P1 proves 1/e - 1 < 0.29276 v/m <= 3v/(8m+4) for m >= 2 by a comparison
   with Dawson's function; from B2 and the arithmetic-geometric inequality it only draws the weaker
   1/e - 1 < sqrt(3v/(8m+4)) (its Remark 13.2). The level-crossing argument of the handoff is the coordinator's
   (`NOTES-negative.md`); it is shorter and correct, and valid for m >= 1.
4. Step 7 (iii): P1 works with P = v theta b - eta u and Q = 2 eta u - v theta b; the handoff with eps_v and
   w = eps/v - eps_v. The statements are equivalent; I re-derived the two linear equations of the handoff.
5. Step 8 is not the argument of P3. P3 reduces to J = 2, e_1 = e_2 = emin by Jensen and proves the one-variable
   inequalities by Sturm/Bernstein certificates (m >= 29 with constant 0.0807; m >= 14 with 0.009; false for
   m <= 13). The handoff gives a hand proof for m >= 29. The inequality is the same (dictionary in the draft of P4:
   e_j = sigma_j, E = sigma, K = U, Pmax = mu*, Q = q). My exact evaluation reproduces P3's numbers:
   min of (left side)/sigma = 0.08075 at m = 29, x = 0.454, sigma = (1/2, 1/2), and the value -821/601250 at
   m = 13, x = 12/25.
6. Step 7 (i) to (iii): the draft `P4-assembly-section.tex` states them with non-strict inequalities and for
   0 < nu < m^2; the handoff has strict inequalities in (i), (ii); the proofs give strict inequalities for all
   real nu < m^2. No conflict.
7. P4 says that T "is OPEN as far as this report is concerned" (it assumes (N1) to (N3), (A7), (S)). That is the
   division of labour, not a disagreement, but it means that no report contains the complete chain: the
   conjunction exists only in the handoff. I checked the conjunction (Section 3).
8. Status line: "four independent team reports agree with the derivations". Accurate version: the four reports
   prove the statements of the steps (P1: step 7; P2: step 3; P3: step 8 and the lemma of step 5; P4: steps 2, 4,
   5, 6 and the reduction), in three cases by arguments different from those written in the handoff, so the
   written arguments of steps 3, 7 (ii) and 8 were not seen by the team; and the reports are not independent of
   the handoff, since all four started from the coordinator's brief, which contained the plan and the claims.
   I checked the written arguments of the handoff themselves.
9. "Checks already made". (a) `slack_exact.py` checks, in exact arithmetic, the inequality
   2 sum c_k max(2j(2m-j)/(m(3m-1)), j/m) < m(m-1)/(2m-1), which implies both brackets of step 3 with the exact
   sums (true for 3 <= m <= 3000); it does not check the Hermite-Hadamard bound or the reductions to
   m^2 - 7m + 1 > 0 and 2m^2 - 4m - 3 > 0 (scripts a, b do). (b) `ode_facts.py` and `mono.py` import a module from
   a session scratch directory outside the repository, so they cannot be run from the repository alone (the
   handoff notes the absolute paths in its list "What is left"). (c) I ran `ode_symbolic.py`, `ode_facts.py`,
   `onevar.py`, `slow.py`, `slack_exact.py` for comparison: their outputs agree with mine (12 identities; the same
   expansions; no violation; min t G = 0.06358 at m = 29; "b_e nondecreasing in C" false).
10. The corrections that the handoff takes from P1 (b_e <= v/(2m-1) only for v >= 2m-1; b_e not monotone in C) are
    reported correctly and do not touch step 3, which uses the monotonicity of the polynomial quotients beta_k
    only, and for integers k <= m-1 one has v >= 2m-1 anyway.

## 8. (f) Referee reading: sentences that need more justification

### 8.1 Step 3 (I checked each of these; all are true)

1. "0 < b_o - b_e < 1 on (0,2) for nu <= m^2 (at d = 1: ...; d -> 1- at C -> 0)": give the equation for d, the
   expansion 1 - d = ((2v+2m-1)/3) z + ... with a positive coefficient, say that b_e >= 0 is used for the sign at
   d = 1 (this is where nu <= m^2 enters), and prove d > 0 (Wronskian).
2. "beta_k nondecreasing (polynomial with nonnegative coefficients)": one line (log g_k(e^t) is convex).
3. "beta_k(2) = mu_k": from the equation at C = 2, or from g_k(2) = binom(2m, m+k).
4. "Lambda_0 <= L_0": equality for even m, d > 0 for odd m.
5. Define q and p in the three cases C_1 <= 2, C_2 < 2 < C_1, C_2 >= 2; say that B > 0 and B_k <= B (mu_k <= mu_0).
6. "cosh L_k - cosh Lambda_k <= q sinh(B_k)": mean value theorem, L_k - Lambda_k = int (b_o - b_e) <= q, and
   L_k <= B_k, which needs beta_k <= mu_k on (0,2] and beta_k <= m-k on [2, infinity).
7. "<= q (B_k/B) sinh B": sinh(x)/x is increasing.
8. "cosh(m tau) - cosh(Lambda_0) >= cosh(B + lam q) - cosh B": needs m tau = B + lam q and Lambda_0 <= L_0 <= B.
9. ">= (sinh B/B) lam q (B + lam q/2)": Taylor with remainder and cosh B >= sinh(B)/B.
10. The displayed bound for S: the identity lam mu_0 + lam^2/2 = (m^2 - mu_0^2)/2, and that the sums run over
    0 < k < m with m-k odd.
11. "Sig1 <= Sig2": mu_k <= m-k, i.e. m+k <= 2m-1.
12. "Hermite-Hadamard for t(t+1), odd j = m-k": c_k = (j+1)/(m+1); f(j) <= (1/2) int_{j-1}^{j+1} f for convex f;
    the intervals for odd j are disjoint and lie in [0,m]; (1/2) int_0^m t(t+1) dt = m^2(2m+3)/12.
13. "the first reduces to m^2 - 7m + 1 > 0, the second to 2m^2 - 4m - 3 > 0": the brackets with the bound are
    m^3(m^2-7m+1)/(6(m+1)(2m-1)^2) and m^2(2m^2-4m-3)/(6(m+1)(2m-1)).
14. "If q = 0 then S = cosh(m tau) - cosh(L_0) > 0": uses beta_0 < m; and for q > 0 say that the strict sign comes
    from the first bracket.

### 8.2 Step 8 (I checked each of these; all are true for m >= 29)

1. State the quantifiers: for all 0 < x < 1, all integers J >= 2, all sigma_j in [s_min(x), 1]; sigma = sum sigma_j;
   U depends on sigma. Rename G.
2. Say why the claim gives G' < 0 (Section 3, last item): this is where sigma_j <= mu_j <= mu*_j and
   t sigma_j'/(2x) <= sigma_j(1 - sigma_j) enter, and it is nowhere written in the handoff.
3. "mu* <= (3/2) sigma": (1+t-s)/(1-x^2 s) - 3/2 = [(1-2s) + x^2(3s-2)]/(2(1-x^2 s)) <= 0 on 1/2 <= s <= 1 (the
   numerator is linear in s and nonpositive at both ends).
4. "|U| <= 1 - 2ax - 2x^2 D (sigma >= 1)": J >= 2 is used here.
5. "LHS >= sigma (a - (9/2)x + 6ax^2) > 0 because 24 a^2 > 81/4": negative discriminant.
6. "sum sigma_j^2 >= sigma^2/J gives LHS >= sigma G(x)": also needs sigma >= J s_min and J >= 2, in the form
   sigma (x^2 + 1/J) >= s_min (1 + 2x^2), and 2xD > 0.
7. "t G = (1-x) c(x) - delta u(x)": identity for s_min = 1/2, a = 1 - delta.
8. "c >= 64/343 on [0,1] (tangents of x^3, x^2 at 3/7)": write c(x) = 64/343 + 3x/49 + (x - 3/7)^2 (4x + 31/7).
9. "c increasing on [3/7,1]": c' = 12x^2 + 2x - 3 > 0 for x > 0.4237.
10. "[0,3/5]: >= (64/343)(2/5) - 1/15": uses u <= 2, delta <= 1/30, 1 - x >= 2/5; the value is 41/5145.
11. "[3/5,5/6]: >= 53/750 - 1/15": uses c >= c(3/5), 1 - x >= 1/6.
12. "[5/6,1): u <= 599/324": u is decreasing on [1/sqrt 2, 1]. "1 - x > t/2": 1 - x = t/(1+x). This part is used
    only where t >= theta_m.
13. Say that [0, 5/6] lies in the region t >= theta_m (t >= 11/36 > theta_m).
14. "Where t < theta_m (< 1/10)": true for m >= 28. "a(1+2x^2) - x >= 2.8a - 1 >= 1.706": x^2 > 9/10, x < 1, a >= 29/30.
15. "the bracket is <= 0.6 and positive only if t/theta_m > 5/11": the bracket equals (2r - 1 + 2t)/(1 + r),
    r = t/theta_m < 1, t < 1/10.
16. "2xD <= 1 + 2 delta/t < 2.65": 2xD = 2x/(1+x) + 2 delta x^2/t.
17. Say that G is increasing in s_min, so that on t >= theta_m one may use s_min = 1/2, and that the two formulas
    for s_min agree at t = theta_m.

## 9. What I could not verify

- The attribution of the integrating-factor idea to Lemma 3 of Khandhawit-Nikolov (external; no network).
- The proof of Proposition 3.1 and the computer certificate of Proposition 9.3 (ii) for n <= 29 (the final theorem
  depends on both; they belong to the paper, not to the chain, and were outside this pass).
- Theorem 1.2 of the paper (not needed for T when m >= 29).
- The certificates of P3 for 14 <= m <= 28 and the proof of P2 for 2 <= m <= 6 (not needed).
- The inequalities of steps 3, 7, 8 on the continuum are verified by reading the hand proofs and by exact checks of
  the finitely many facts they use; my numerical tests are samples, not certificates.

## 10. Scripts (all in `code/referee/`; each runs in less than a minute)

- `N6-logic_a_identities.py` (sympy, exact, 40 s): step 1 for m <= 8 (equation, coefficient of w^k, multiple of the
  even/odd series, g_k(2), beta_k(2)), Liouville form, Wronskian, Riccati; the equation for d; all barrier
  derivatives, the equations for sigma, eps, omega, eps_v, w derived from the equations for b, db/dv, d^2b/dv^2; the
  expansions at C -> 0; the formula of step 6; the algebra of steps 8 and 3. Output: 62 lines `OK`, `FAILURES: 0`.
- `N6-logic_b_ranges.py` (fractions, exact, 35 s): the thresholds in m of every constant (table of Section 3);
  step 3 for 2 <= m <= 3000 (brackets positive from m = 7 with the Hermite-Hadamard bound, from m = 3 with the exact
  sums; formulas of P2 for the sums confirmed); step 8 with every intermediate inequality of the hand proof at
  rational points, m = 29, 30, 31, 64, 1000, 10^6 (min of left side/sigma = 0.080751, 0.082992, 0.085094, 0.117802,
  0.146805, 0.148784, always at J = 2, sigma = (1/2,1/2)); the regional bounds of the case U >= 0; m <= 28 for
  comparison (negative at m = 12, 13, positive from m = 14; -821/601250 at m = 13, x = 12/25). Output: `FAILURES: 0`.
- `N6-logic_c_ode_extremes.py` (mpmath, 70 digits, 25 s): b_e > 0, 0 < b_o - b_e < 1, B1 to B4, (i), (ii), (iii) at
  880 points, m in {2, 3, 4, 7, 12, 29, 30, 100}, z = C^2/4 from 1e-12 to 1 - 1e-10, nu from -10 m^2 to m^2 - 1e-9;
  two implementations agree to 1e-62. Output: `VIOLATIONS: 0`; smallest margins sigma - 1/2 = 0.0043,
  1 - eps(8m+4)/(3v) = 0.376, 1 - eps/omega = 0.0081. (A first version with 28 digits reported sign changes that
  were rounding artefacts; this is documented in the header.)
- `N6-logic_d_interfaces.py` (mpmath and numpy, 20 s): A. steps 2 and 3 with the true functions on 10 pairs for
  m in {2, 3, 6, 7, 8, 29, 30} (min S/(cosh m tau - 1) = 0.7412 at m = 29; the lower bound of step 3 is positive
  for m >= 3 with the exact sums, negative for m = 2; min V/(cosh m tau - 1) = 0.7455 at m = 29). B. steps 4 to 8
  on 9 tuples, m = 29, 30: box, mu_j bounds, [bracket] >= [left side of step 8] > 0 (min 0.182 sigma), G
  nonincreasing, G -> 0 at x = 1, P > 0, bound of the lemma. C. Poisson constant; counterexample to the lemma
  without omega(1) = 0. D. M_J > 0 for 11 mixed tuples. Output: `FAILED TESTS: none`.
- `N6-logic_e_stieltjes.py` (mpmath, 4 s): Remark 7.2 pointwise, m = 2, 3, 6, C in {2.05, 2.5, 4, 30}: largest
  relative deviations 2.7e-23 (beta_k = coth(y) b), 1.5e-13 (Wronskian), 7.9e-22 (integral representation),
  1.3e-21 (Fourier coefficients). Output: `ALL SMALL`.
- `N6-logic_f_slack_random.py` (mpmath, 3 s): every link of step 3 on 228 random pairs with C_2 < 2,
  m in {7, 8, 29, 30, 31}. Output: `FAILED TESTS: none`; min S/(cosh m tau - 1) = 0.7410 at m = 29.
