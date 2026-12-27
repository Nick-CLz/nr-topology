# R07-elementary: Lemma `lem:elementary` and Remark `rem:threshold`

Object: `paper/main.tex`, lines 1260-1273 (statement), 1275-1312 (proof), 1356-1360 (remark).
Scripts: `code/referee/R07-elementary_1_proof_exact.py` ... `R07-elementary_6_exact_minima.py`
(run as `python3 code/referee/<name>`; about 1 s, 32 s, 1 s, 10 s, 6 s, 5 s; one thread each; all end with exit code 0).

Labels: PROVED = re-derived by hand; EXACT = computer algebra or exact rational arithmetic;
NUMERICAL = double precision unless digits are stated.

## Verdict

**Correct.** The statement of Lemma `lem:elementary` is true, and its proof is complete and correct line by
line. It is valid for every real m >= 29 (integrality of m is never used), every integer J >= 2 and every
x in (0,1), including x -> 0 and x -> 1. All identities and all rational constants are right; every bound is
used in the direction in which it was proved; the case distinction is exhaustive. Remark `rem:threshold` is
correct: the counterexample for m = 13 is confirmed in exact arithmetic, and for 14 <= m <= 28 there is no
counterexample. The last point I can prove, not only observe (Section 4). No fatal issue, no gap; one optional
sharpening of the remark (minor, Section 5). Nothing in these lines is claimed without proof, except the
statement about 14 <= m <= 28, which the paper labels as experimental; no claim of priority is involved.

## 1. What is claimed, what is proved

* Claimed: "Let m >= 29" (line 1261). In Section 9 m = n-1 is an integer, but the lemma does not say so.
* Proved: the proof uses m only through delta = 1/(m+1) <= 1/30 (line 1276, used twice in line 1300),
  a >= 29/30 (lines 1287, 1303), vartheta_m <= vartheta_29 < 1/10 (line 1303), and the two inequalities
  (4m+2)/(3m^2) > 4 delta/3 (line 1301) and delta/vartheta_m < 3/8 (line 1311), which hold for all m > 0.
  vartheta_m is decreasing in real m (derivative -(8m+8)/(3m^3)). So the proof covers all real m >= 29. PROVED.
* The lemma fits its use in line 1348: with nu = m^2 x^2, Lemma `lem:exponent`(iii) reads
  1/sigma_j - 1 < t/vartheta_m, i.e. sigma_j > vartheta_m/(vartheta_m+t); sigma_j + d_j <= sigma_j(2-sigma_j)
  gives sigma + sum d_j <= q; and mu in [sigma, mu*] gives mu U >= min(sigma U, mu* U). PROVED.

## 2. The proof, line by line

Notation of the paper; "lhs" is the left-hand side of the assertion.

| line | step | check |
|---|---|---|
| 1276 | D > 0, tD = 1-ax, sigma >= 2 s_* >= 1 (uses J >= 2) | PROVED |
| 1277 | for 1/2 <= s <= 1: s(2-s) <= 3s/2 (difference s(s-1/2)); 1+t-s-(1-x^2 s) = t(1-s) >= 0; 3/2(1-x^2 s)-(1+t-s) = -1/2[(1-2s)-x^2(2-3s)]; for s <= 2/3 both terms are <= 0, for s >= 2/3 the bracket is <= (1-2s)+(3s-2) = s-1 <= 0 (uses 0 <= x^2 <= 1). The whole range 1/2 <= s <= 1, 0 < x < 1 is covered | PROVED, EXACT |
| 1280 | q <= 3 sigma/2, sigma <= mu* <= 3 sigma/2 (termwise; 1-x^2 sigma_j > 0) | PROVED |
| 1283 | U < 0: min = mu* U since mu* >= sigma > 0 > U; mu* U >= (3/2) sigma U because the upper bound of mu* is multiplied by U < 0; -2xDq >= -3xD sigma because D > 0; U >= 2ax-1+2x^2 D because sigma >= 1, multiplied by (3/2) x sigma > 0 | PROVED |
| 1285 | a - (3/2)x(1-2ax-2x^2 D) - 3xD = a - (3/2)x + 3ax^2 - 3x tD = a - (9/2)x + 6ax^2 | EXACT |
| 1287 | discriminant 81/4 - 24a^2 < 0 iff a > sqrt(27/32) = 0.918559 (m > 11.28); at a = 29/30, 24a^2 = 1682/75. The quadratic is positive (value a at x = 0) | PROVED, EXACT |
| 1289-1291 | U >= 0: min = sigma U; lhs = sigma[a(1+2x^2)-x] - 2xD[2 sigma - sum sigma_j^2 - x^2 sigma^2] (symbolic in sigma and sum sigma_j^2); the bracket is multiplied by -2xD < 0 and is bounded from above with sum sigma_j^2 >= s_* sigma, sigma^2 >= 2 s_* sigma; result sigma E. Equality for J = 2, sigma_1 = sigma_2 = s_*, so nothing is lost in the worst case | PROVED, EXACT |
| 1295 | (a) t >= vartheta_m iff vartheta_m/(vartheta_m+t) <= 1/2, so s_* = 1/2; tE = a-4x+4ax^2+3x^3-4ax^4 = (1-x)P - delta R; R = 2-(2x^2-1)^2 | EXACT |
| 1299 | x^2-(6x/7-9/49) = (x-3/7)^2; x^3-(27x/49-54/343) = (x-3/7)^2 (x+6/7); P-(64/343+3x/49) = (x-3/7)^2 (4x+31/7) >= 0; P' = 12x^2+2x-3, P'' > 0, P'(3/7) = 3/49; P(3/5) = 53/125, P(5/6) = 163/108 | EXACT |
| 1300 | R <= 2; R' = 8x(1-2x^2) < 0 on [5/6,1]; R(5/6) = 599/324; x <= 3/5: tE >= (2/5)(64/343) - 2 delta >= 128/1715 - 1/15 = 41/5145 > 0; 3/5 <= x <= 5/6: tE >= (1/6)(53/125) - 2 delta >= 53/750 - 1/15 = 1/250 | PROVED, EXACT |
| 1301 | x >= 5/6: 1-x = t/(1+x) > t/2 >= vartheta_m/2 = (4m+2)/(3m^2) > 4 delta/3 (difference (6m+2)/(3m^2(m+1))); with P >= P(5/6) > 0 and R <= R(5/6): tE > delta(4/3 * 163/108 - 599/324) = 53 delta/324 | PROVED, EXACT |
| 1303 | (b) vartheta_29 = 236/2523 < 1/10; x^2 > 9/10; a(1+2x^2)-x > 14a/5 - 1 >= 128/75 | PROVED, EXACT |
| 1305 | s_* = 1/(1+w); 2-s_*(1+2x^2) = (2w+2t-1)/(1+w) < (11w/5-1)/(1+w) < 3/5 (2t = 2w vartheta_m < w/5; 3/5 - (11w/5-1)/(1+w) = 8(1-w)/(5(1+w))) | PROVED, EXACT |
| 1307-1311 | bracket <= 0: E >= a(1+2x^2)-x; otherwise w > 5/11, 2xD = 2x/(1+x) + 2 delta x^2/t < 1 + 2 delta/(w vartheta_m) < 1 + (22/5)(delta/vartheta_m) < 53/20, delta/vartheta_m = 3m^2/((m+1)(8m+4)) < 3/8 (difference 3(3m+1)/(2(m+1)(8m+4))); E > 128/75 - (53/20)(3/5) = 7/60. Direction: E = [first term] - 2xD*B with 0 < B < 3/5 and 0 < 2xD < 53/20 | PROVED, EXACT |

* Exhaustive: U < 0 / U >= 0; inside U >= 0 the claim E > 0 is proved for every x in (0,1) (whatever the sign
  of U): t >= vartheta_m with (0,3/5], [3/5,5/6], [5/6,1), and t < vartheta_m with bracket <= 0 / > 0.
* Ends of the interval. x -> 0: U -> -1, the bound sigma[a - 9x/2 + 6ax^2] tends to a sigma. x -> 1: case (b),
  w -> 0, the bracket tends to -1, E >= a(1+2x^2)-x > 128/75 (in fact lhs/sigma ~ 2 delta/t -> infinity).
* Script 1 (EXACT): 50 checks (the identities and constants above), all confirmed; among them an independent
  one for case (a): 30(1-x)P - R has no zero in [0,5/6] (Sturm), and its only zero in (0,1) is 0.987194,
  where 1-x = 0.0128 < 4 delta/3 = 0.0444.
* Script 2 (EXACT at sample points): the complete chain, each inequality in the direction used, at 85140
  admissible rational points: m in {29, 29+10^-6, 29.17, 29.5, 30, 31.7, 35, 50, 64, 100.1, 1000, 10^4+1/3,
  10^6}, J in {2,3,4,5,10,50}, x random, x = 10^-k and 1-10^-k (k up to 12), x on both sides of
  sqrt(1-vartheta_m), of 3/5 and of 5/6, sigma_j at s_*, at 1, random and mixed. No failure. Visits:
  U<0 15201, U>=0 69939, (a) x<=3/5 41544, (a) middle 8136, (a) x>=5/6 7956, (b) bracket<=0 16272,
  (b) bracket>0 12168.

## 3. Attack on the statement, independent of the proof

Let Phi = lhs/sigma. Because x > 0, lhs = min(F_A, F_B) with F_A = a sigma + x sigma U - 2xDq and
F_B = a sigma + x mu* U - 2xDq.

**Fact A (PROVED; uses m >= 5 only).** For fixed x and J the minimum of Phi over the box [s_*,1]^J is attained
at the corner sigma_1 = ... = sigma_J = s_*, and the corner value is nondecreasing in J.
Proof. (i) F_A/sigma = a(1+2x^2) - x - 2xD[2 - (sum sigma_j^2)/sigma - x^2 sigma] >= E_J :=
a(1+2x^2) - x - 2xD[2 - s_*(1+Jx^2)], with equality at the corner. (ii) If U < 0, then 2ax < 1, hence
t > 1 - 1/(4a^2) >= vartheta_m (true for m >= 4.68) and s_* = 1/2; (1+t-s)/(1-x^2 s) is decreasing in s
(derivative -t^2/(1-x^2 s)^2), so mu*/sigma <= (1+2t)/(1+t), q/sigma <= 3/2 and U >= 2ax-1+Jx^2 D, with
equality at the corner; as U < 0, F_B/sigma >= its value at the corner. (iii) If U >= 0, Phi = F_A/sigma >=
(F_A/sigma)(corner) >= Phi(corner); if U < 0, Phi = F_B/sigma >= (F_B/sigma)(corner) >= Phi(corner).
Both corner expressions increase with J.
So the infimum of Phi over the admissible set is inf over x of the corner function with J = 2, and for
a^2 > 27/32 the lemma holds for a given m **if and only if** E > 0 on (0,1).

**Minimisation (the search does not use Fact A).**
* Script 3 (NUMERICAL, then EXACT): all extreme configurations (k of the sigma_j at s_*, J-k at 1, k = 0..J)
  on about 60000 values of x (uniform; geometric towards 0 and towards 1 down to 10^-15; around
  t = vartheta_m), then a bounded scalar minimisation, then the value in exact rational arithmetic at a
  rational x next to the minimiser.
* Script 4 (NUMERICAL): all multisets of interior values on a grid (81 levels for J=2, 31 for J=3, 17 for
  J=4, 6 for J=10, 4 for J=50; 3003 to 23426 multisets), all two-level configurations for J = 10, 50,
  60000 random points per (m,J), and L-BFGS-B minimisation of F_A/sigma and of F_B/sigma over the whole box
  from 23 starting points. Result: no value below the corner value; for every single x of the grid the
  corner is the minimiser (relative deviation 6e-16); every optimiser ends at u = 0 (all sigma_j = s_*).
* Script 6 (EXACT root isolation, 25 digits): the minimum of the corner function as an algebraic number.

Minimum of lhs/sigma over the admissible set (always at sigma_1 = ... = sigma_J = s_* = 1/2, with U >= 0):

| m | J=2 | J=3 | J=4 | J=10 | J=50 |
|---|---|---|---|---|---|
| 29 | 0.080745867616 (x=0.455237) | 0.139080459770 = 121/870 (x=12/29) | 0.185127235024 | 0.347031611190 | 0.614017662816 |
| 30 | 0.082991755715 | 0.141075268817 = 328/2325 | 0.186963140829 | 0.348488219197 | 0.615185319555 |
| 35 | 0.092310600457 | 0.149365079365 = 941/6300 | 0.194598600560 | 0.354554217463 | 0.620050340138 |
| 50 | 0.109145706631 | 0.164392156863 = 1048/6375 | 0.208463861401 | 0.365602458897 | 0.628920950899 |
| 100 | 0.128892637926 | 0.182099009901 = 2299/12625 | 0.224841091806 | 0.378706805595 | 0.639458780490 |
| 1000 | 0.146769546938 | 0.198200999001 = 247999/1251250 | 0.239769990714 | 0.390703347258 | 0.649121398854 |

* Exact values at rational points next to the minimisers (J = 2, sigma_1 = sigma_2 = 1/2; script 3):
  m=29, x=5/11: lhs = 28139/348480 = 0.0807478; m=29, x=189043/415263:
  lhs = 57105237051425878077319/707221790262155500232400 = 0.08074586761567; m=30, x=5/11: 29885/360096;
  m=35, x=9/20: 4241/45936; m=50, x=4/9: 29314/268515; m=100, x=4/9: 68564/531765; m=1000, x=7/16: 21157/144144.
* For J = 3 and t >= vartheta_m the corner value is a - 4x + 5ax^2, with minimum a - 4/(5a) at x = 2/(5a) (EXACT).
* The other extreme configurations are far above: for m = 29, J = 2 the minima over x are 0.4527 (both at 1),
  0.3318 (one at s_*), 0.0807 (both at s_*). On {U < 0} the minimum is 0.094189 (m = 29, J = 2), on
  {t < vartheta_m} it is 0.8047 (the proof gives 7/60).
* Ends (m = 29, J = 2, exact): Phi = 0.966667 at x = 10^-30, Phi = 3.3e28 at x = 1-10^-30.
* The smallest value over all m >= 29 is the one at m = 29: 0.0807458676...; the minimum increases with m
  (NUMERICAL, m = 13.00, 13.01, ..., 30.00 and the values above) to 0.1487622917 for m -> infinity
  (minimum of P(x)/(1+x), at x = 0.435648). Further values (real m = 29.000001, 29.5, 64.25, 10^4, 10^6;
  J = 1000) are in script 3; all positive.

No counterexample to the statement for m >= 29.

## 4. Remark `rem:threshold`

1. **m = 13 (EXACT, script 5).** a = 13/14, vartheta_13 = 36/169, x = 12/25, t = 481/625,
   vartheta/(vartheta+t) = 22500/103789 < 1/2, so s_* = 1/2 and sigma_1 = sigma_2 = 1/2 is admissible;
   U = 18797/84175 > 0; **lhs = -821/601250 = -0.0013655 < 0.** Confirmed. For this configuration lhs < 0
   exactly for 0.461823 < x < 1/2, and lhs = 0 at x = 1/2.
2. **14 <= m <= 28: no counterexample for any of these fifteen values** (script 5).
   NUMERICAL search (extreme configurations for J = 2,3,4,10,50 on about 54000 values of x, 20000 random
   interior points for each of J = 2,3,4), smallest values recomputed exactly: min Phi = 0.0091858 (m=14),
   0.0183486, 0.0263791, 0.0334755, 0.0397922, 0.0454514, 0.0505507, 0.0551694, 0.0593727, 0.0632141,
   0.0667386, 0.0699838, 0.0729818, 0.0757597, 0.0783410 (m=28), always at J = 2, sigma_j = 1/2,
   x between 0.456 and 0.478.
   **Proof for these m (PROVED + EXACT).** The reduction lhs >= sigma E (case U >= 0) uses nothing about m;
   the case U < 0 needs a^2 > 27/32 only; and E > 0 on (0,1) is decided by root counting (Sturm):
   N_a = tE = a-4x+4ax^2+3x^3-4ax^4 has no zero in [0, x_+], and N_b = t(vartheta_m+t)E (degree 6) has none
   in [x_-, 1], where x_- <= sqrt(1-vartheta_m) < x_+ are rationals 10^-12 apart, N_a(0) = a > 0 and
   N_b(1) = 2 delta vartheta_m > 0. This holds for every integer m = 14, ..., 40, and was cross-checked with
   40-digit numerical roots (the only zero of N_a in (0,1) lies between 0.969 and 0.987, above
   sqrt(1-vartheta_m); the zeros of N_b lie below it).
3. **All real m >= 14, and the exact threshold (PROVED + EXACT; not claimed in the paper).**
   In the proof only two places need a change. (a), 0 < x <= 5/6: as R >= 1 and delta <= 1/15,
   tE >= (1/15)[15(1-x)P - R] > 0, because 15(1-x)P - R is positive at 0 and has no zero in [0,5/6] (Sturm).
   The estimate for 5/6 <= x < 1 (line 1301) holds for all m. (b), t < vartheta_m: a(1+2x^2)-x >
   a(3-2 vartheta_m)-1; B := 2-s_*(1+2x^2) = (2w(1+vartheta_m)-1)/(1+w); if B <= 0, E > a(3-2 vartheta_m)-1 > 0;
   if B > 0, 2xD < 1 + 2 delta/(w vartheta_m) < 1 + 3/(4w), and w -> (1+3/(4w))(cw-1)/(1+w) with
   c = 2(1+vartheta_m) is increasing (derivative ((4c+16)w^2+24w+12)/(16 w^2 (1+w)^2)), so
   E > a(3-2 vartheta_m) - 1 - (7/8)(1+2 vartheta_m) = 9/8 - (15/4) vartheta_m - 3 delta + 2 delta vartheta_m
   >= 9/8 - (15/4)(36/169) - 3/14 = 1059/9464 for m >= 13 (identities by computer algebra, chain at 3971
   rational points).
   Threshold: N_a > 0 iff a > alpha(x) := x(4-3x^2)/R(x); on [0,5/6] alpha has the single maximum
   a_0 = 0.92918655697391 at x_0 = 0.480430452 (a_0 is the root in (0.9,1) of
   65536a^6 - 116224a^4 + 59499a^2 - 6912, the discriminant of N_a up to sign); alpha(1/2) = 13/14.
   Hence the inequality holds for every real m > m_0 = a_0/(1-a_0) = 13.1216124689 and fails for
   4 <= m <= m_0 (J = 2, sigma_j = 1/2, x = x_0).
4. **m <= 13 (EXACT, script 5).** The inequality fails for every integer 1 <= m <= 13: for 4 <= m <= 13,
   J = 2, sigma_1 = sigma_2 = 1/2 (= s_*), x = 1/2 give U = (2a-1)/3 > 0 and
   lhs = 7a/3 - 13/6 = (m-13)/(6(m+1)) <= 0; for m = 1, 2, 3 the same x with
   sigma_1 = sigma_2 = s_* = 16/19, 20/29, 112/193 gives lhs = -296/361, -3740/7569, -41020/111747.
   So "the method does not reach small n" is justified for all n <= 14.
5. Other sentences of the remark, checked against the text of the paper only:
   "30 comes from Lemma `lem:elementary` alone": m >= 29 is n >= 30; in Sections 9.3-9.5 (lines 964-1354)
   no other step is stated with a restriction beyond n >= 8 (Lemma `lem:slack`, whose proof needs
   m^2-7m+1 > 0, i.e. m >= 7).
   "we have not tried to optimise the constants": consistent with items 2-3; even the estimates as written
   still close for m = 28 (128/1715 - 2/29 > 0, 53/750 - 2/29 = 37/21750, vartheta_28 = 19/196 < 1/10,
   247/145 - 159/100 = 329/2900; EXACT, script 5).
   "M_J > 0 if some zeta_j < 2": Step 2 gives Pi_zeta > 0, and the convolution of a positive continuous
   function with the positive integrable kernels of Lemma `lem:KC` is positive. PROVED from the stated lemmas.
   "Pi_zeta(theta) >= 2m omega^(0) sum_l exp(-m^2(theta+2 pi l)^2/(2 lambda)), J <= lambda <= 2J": follows from
   Lemma `lem:if`, Lemma `lem:poisson` and lambda = 2 sum_j sigma_j(0) with 1/2 < sigma_j(0) <= 1. PROVED.
   "strict inequality comes from S > 0 alone": agrees with lines 1194-1196.
6. Remark `rem:computer` (line 1452), "about 15000 rational points": after forming my opinion I read the part
   of `code/check_proof.py` on this lemma and re-ran its loop: 15104 points, all positive, smallest value/sigma
   0.080858 at m = 29, x = 9/20, J = 2 (= 77381/957000; the true minimum is 0.080746). Consistent.

## 5. Issues

**Minor (optional sharpening; nothing is wrong as written).** Line 1357: "The inequality of
Lemma~\ref{lem:elementary} is false for $m=13$ (take $J=2$, $\sigma_1=\sigma_2=\frac12$ and $x=\frac{12}{25}$),
and in our experiments it held for $14\le m\le28$; so the method does not reach small $n$".
Both statements are true, but (i) the conclusion about "small n" is drawn from the single value m = 13, while
the inequality fails for every m <= 13 by one explicit point, and (ii) "in our experiments" can be replaced by
a proved statement (Section 4, items 2-4). Possible text:

> The inequality of Lemma~\ref{lem:elementary} is false for every $m\le13$: for $4\le m\le13$, $J=2$,
> $\sigma_1=\sigma_2=\frac12$ and $x=\frac12$ its left-hand side equals $\frac{m-13}{6(m+1)}\le0$ (and for
> $m=13$, $x=\frac{12}{25}$ it equals $-\frac{821}{601250}$). It is true for all $m\ge14$: the case $U<0$
> needs only $\frac{81}4<24a^2$; for $0<x\le\frac56$ one uses that the polynomial $15(1-x)P(x)-R(x)$ has
> no zero in $[0,\frac56]$, and in case (b) the bound $2xD<1+\frac3{4w}$, which gives
> $E>\frac98-\frac{15}4\vartheta_m-3\delta>0$. So the method does not reach $n\le14$, and some other argument,
> such as that of Section~\ref{sec:toeplitz}, is needed there.

If the authors adopt this, Proposition `prop:products` and the second proof of Theorem `thm:kernelneg` would
hold for n >= 15 as far as this lemma is concerned (I did not referee the other steps), and the computation
of Section `sec:toeplitz` would be needed for n <= 14 only. This is a suggestion, not a correction.

No fatal issue, no gap, no typo found in lines 1260-1312 and 1356-1360.

## 6. Not verified

* The sentences of the remark about other parts of Section 9 (Lemma `lem:slack` for n >= 8, "the other steps
  for all n", positivity of the kernels of Lemma `lem:KC`, Lemmas `lem:if` and `lem:poisson`) were checked only
  for consistency with what the paper states; their proofs are outside this report.
* The interior search of script 4 is numerical and cannot be complete by itself; the rigorous statement is
  Fact A (proved by hand, and tested in exact arithmetic at 6000 random points in script 6).
* The root counts rely on sympy's real root counting over the rationals; they were cross-checked by a second
  method (40-digit numerical roots) for m = 14..28 only.
* The authors' own experiment for 14 <= m <= 28 (71820 points in `code/check_proof.py`) was not re-run; my
  results for this range are independent of it.

## 7. Scripts

| script | content | kind |
|---|---|---|
| `R07-elementary_1_proof_exact.py` | 50 checks: the identities and constants of the proof, and a Sturm check of case (a) for delta = 1/30 | EXACT |
| `R07-elementary_2_proof_chain.py` | every inequality of the proof, in the direction used, at 85140 rational points | EXACT at points |
| `R07-elementary_3_attack_extreme.py` | minimisation over x and the extreme configurations; exact values | NUMERICAL + EXACT |
| `R07-elementary_4_attack_interior.py` | interior grids, two-level configurations, random search, L-BFGS-B | NUMERICAL |
| `R07-elementary_5_threshold.py` | m = 13; m = 1..28; Sturm certificates m = 12..40; threshold m_0; ingredients for real m >= 14 | EXACT + NUMERICAL |
| `R07-elementary_6_exact_minima.py` | minima of the corner function as algebraic numbers (25 digits); exact test of Fact A | EXACT |
