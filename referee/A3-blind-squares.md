# A3-blind-squares: blind proof of the positivity statement (*)

**Result: (*) is TRUE.** Section 2 is a complete proof (PROVED). It writes `Q_{m,j}` explicitly as a sum of
squares of Gegenbauer polynomials with nonnegative coefficients. Nothing is missing. The only result quoted
without proof is the Pfaff-Saalschuetz summation formula.

Checks (the proof uses none of them):
- EXACT: Sturm sequences for all `0<=j<=m<=60` (1891 pairs) and for 26 selected larger pairs, up to `m=10^5`.
  This test does not use the formulas of Section 2.
- EXACT: the sum-of-squares certificate for all `0<=j<=m<=60`.
- NUMERICAL: a counterexample hunt up to `m=10^5`. It found nothing. For `j>=1`, `m>=j+2` the minimum stays far
  from 0 on the natural scale `binom(m,j)^2`.

Labels: PROVED = derived by hand here; EXACT = exact integer/rational arithmetic; NUMERICAL = floating point.

---

## 1. Statement

    Q_{m,j}(theta) = sum_{|k|<=m-j} (n-|k|) binom(m-|k|,j) binom(m+|k|,j) e^{ik theta},   n = m+1, 0<=j<=m.

Notation, fixed for the whole report:

    N = m-j >= 0,   n = m+1 = N+j+1,   phi = theta/2,   s = sin^2(phi),   mu = 1+j/2   (so 2mu = j+2),
    (x)_r = x(x+1)...(x+r-1),   (x)_0 = 1,
    W(k) = binom(N+j-k,j) binom(N+j+k,j)  for |k|<=N,   W(k)=0 for |k|>N,
    Y_i = [ C_i^{(mu)}(cos(theta/2)) ]^2 ,   where  sum_i C_i^{(mu)}(x) h^i = (1-2xh+h^2)^{-mu}.

**Theorem.** `Q_{m,j}(theta) = sum_{i=0}^{N} c_i Y_i` with

    c_N     = (j+1) binom(2N+j,j) ( N!/(mu)_N )^2  > 0,
    c_{N-1} = 0                                              (if N>=1),
    c_i     = n [ (N)_{j+1}/(i+1)_{j+1} - 1 ] * (j+1)_{N+i} i! / ( 4^i M! (1/2)_N (mu)_i (mu)_N ) * T_i
                                                             (0<=i<=N-2, M=N-i),
    T_i     = (1/2) sum_{q=0}^{M-2} [M!/(M-q)!] [(M-2)!/(M-2-q)!] (i+1)_q (i+mu+1/2)_q / ( (2i+j+3)_q q! )
                                    * (j/2)_{M-q} (1/2)_{M-q-1} .

Every factor is `>=0`, so `c_i>=0` and (*) holds. For `i<=N-2`: `c_i>0` if `j>=1`, and `c_i=0` if `j=0`.

**Zeros.**
- `j=0`: `Q = (sin((m+1)theta/2)/sin(theta/2))^2`.
- `m=j`: `Q = j+1`.
- `m=j+1`: `Q = 2(j+1)^2(j+2) cos^2(theta/2)`, which vanishes only at `theta=pi`.
- `j>=1` and `m>=j+2`: `Q >= c_0 > 0` for every `theta`, so the inequality is strict.

Example `(m,j)=(3,1)`: `Q = 16+48c+40c^2 = (128/45)[C_2^{(3/2)}]^2 + 8/5` with `c=cos theta`. The minimum is
exactly `8/5`, at `c=-3/5`.

---

## 2. Proof (PROVED)

Write `Q = nK - J` with `K = sum_k W(k)e^{ik theta}` and `J = sum_k |k| W(k) e^{ik theta}`.

Plan: write `K = sum u_i Y_i` and `J = sum v_i Y_i`; show `v_i = u_i * n (N)_{j+1}/(i+1)_{j+1}`; show `u_N>0`
and `u_i<=0` for `i<N`. The theorem then follows in one line.

### Step 1. K and J as polynomials in s

For a function `f` of `phi` (with `' = d/dphi`) let

    H f = sin^2(phi) f'' + 2(j+1) sin(phi)cos(phi) f' + 4Nn sin^2(phi) f.

(a) *On powers of s.* From `(s^l)' = 2l cot(phi) s^l` and `(s^l)'' = 2l(2l-1)s^{l-1} - 4l^2 s^l`:

    H s^l = 2l(2l+2j+1) s^l + 4(N-l)(n+l) s^{l+1}.                                              (1)

(b) *On Fourier series.* Let `f(k)=0` for `|k|>N` and `F = sum f(k)e^{2ik phi}`. Write `sin phi`, `cos phi` as
exponentials and use `(N-k)(n+k) = Nn-(j+1)k-k^2` and `(N+1+k)(N+j-k) = Nn+(j+1)(k+1)-(k+1)^2`:

    H F = (2/i) sin(phi) sum_k g(k) e^{i(2k+1)phi},
    g(k) = (N-k)(n+k) f(k) - (N+1+k)(N+j-k) f(k+1).                                             (2)

(c) *The weight* satisfies (quotients of binomials; both sides vanish at the two ends)

    (N-k)(n+k) W(k) = (N+1+k)(N+j-k) W(k+1),     -N-1 <= k <= N.                                (3)

So `f=W` gives `g=0`, that is `HK=0`.

(d) *For J* take `f(k)=|k|W(k)`. By (3), `g(k) = (|k|-|k+1|) B(k)` with `B(k) := (N-k)(n+k)W(k)`. Here
`|k|-|k+1|` is `-1` for `k>=0` and `+1` for `k<=-1`, and (3) with the evenness of `W` gives `B(-k-1)=B(k)`. Hence

    H J = -4 sin(phi) sum_{k>=0} B(k) sin((2k+1)phi) = -2B(0) + 2 sum_{k>=1} (B(k-1)-B(k)) cos(2k phi).

Since `B(k-1) = B(-k) = (N+k)(n-k)W(k)`, we get `B(k-1)-B(k) = 2(n-N)k W(k) = 2(j+1)k W(k)`. Therefore

    H J = -2B(0) + 2(j+1) J,        B(0) = N n binom(N+j,j)^2.                                  (4)

(e) `cos(2k phi)` is a polynomial of degree `k` in `s`, so `K` and `J` are polynomials of degree `<=N` in `s`.
Compare coefficients in `HK=0` and in (4) using (1). The factors to divide by are `2l(2l+2j+1)` for `l>=1`, and
`2l(2l+2j+1)-2(j+1) = 2(2l-1)(l+j+1)` for `l>=0`. None is zero. This gives

    K = kappa sum_{l=0}^N (-N)_l (n)_l / ( (j+3/2)_l l! ) s^l,
        kappa = sum_k W(k) = binom(2N+2j+1,2N) = (j+1)_N (j+3/2)_N / ( N! (1/2)_N ),            (5)
    J = J_0   sum_{l=0}^N (-N)_l (n)_l / ( (1/2)_l (j+2)_l ) s^l,    J_0 = N n binom(N+j,j)^2/(j+1).   (6)

### Step 2. Y_i as a polynomial in s (Clausen's formula)

Let `y=C_i^{(mu)}(cos phi)`, `Lambda=i(i+2mu)`, so `y''+2mu cot(phi) y'+Lambda y=0`. Put `Y=y^2`, `Z=2y'^2`. Then
`Z = Y''+2mu cot(phi)Y'+2Lambda Y` and `Z'+4mu cot(phi)Z+2Lambda Y'=0`. Insert `Y=sum y_l s^l`; the coefficient of
`cot(phi)s^l` is

    8(l+1)(l+mu+1/2)(l+2mu) y_{l+1} + 8(l+mu)(i-l)(i+l+2mu) y_l = 0.

With `y_0 = C_i^{(mu)}(1)^2` this gives

    Y_i = w_i p_i(s),   w_i = ((j+2)_i/i!)^2,   p_i(s) = sum_{l=0}^i (-i)_l (i+j+2)_l / l! * beta_l s^l,
    beta_l = (mu)_l / ( (j+2)_l (mu+1/2)_l ).                                                   (7)

### Step 3. Inversion

With `a=j+2`, for every `k>=0`:

    beta_k s^k = sum_{i=0}^k (-1)^i binom(k,i) (2i+a)(i+a-1)!/(i+a+k)! * p_i(s).                (8)

*Proof.* Put `i=l+r`, `R=k-l`, `alpha=a+2l`. The coefficient of `beta_l s^l` on the right is

    k!/(R! l!) * sum_{r=0}^R (-1)^r binom(R,r) (2r+alpha)(r+alpha-1)!/(r+alpha+R)! .

For `R=0` it equals 1. For `R>=1` the summand is `tau_r - tau_{r+1}` with
`tau_r = (-1)^r binom(R-1,r-1)(alpha+r-1)!/(alpha+R+r-1)!`, because
`r(alpha+R+r)+(R-r)(alpha+r) = R(2r+alpha)`. Since `tau_0=tau_{R+1}=0`, the sum is 0. QED

Apply (8) to (5) and (6), set `k=i+r`, `M=N-i`, and use `(x)_{i+r}=(x)_i (x+i)_r`. The factor `(j+2)_k` in
`1/beta_k` cancels the one in (6). The result is `K = sum u_i Y_i`, `J = sum v_i Y_i` with

    w_i u_i = Pi_i kappa (j+2)_i/(j+3/2)_i * S ,        w_i v_i = Pi_i J_0 i!/(1/2)_i * S' ,    (9)
    Pi_i = (i+j+1)!/( i!(2i+j+1)! ) * N!/(N-i)! * (n)_i (mu+1/2)_i/(mu)_i  > 0,

    S  = sum_{r=0}^M (-M)_r (n+i)_r (i+j+2)_r (i+mu+1/2)_r / ( r! (2i+j+3)_r (i+j+3/2)_r (i+mu)_r ),
    S' = sum_{r=0}^M (-M)_r (n+i)_r (i+1)_r   (i+mu+1/2)_r / ( r! (2i+j+3)_r (i+1/2)_r   (i+mu)_r ).

### Step 4. One transformation formula

**Lemma (Whipple's transformation).** Let `d,e,f>0` and `d+e+f = a+b+c+1-M`. Then

    (e)_M (f)_M sum_{r=0}^M (-M)_r (a)_r (b)_r (c)_r / ( (d)_r (e)_r (f)_r r! )
        = sum_{q=0}^M (-M)_q (a)_q (d-b)_q (d-c)_q / ( (d)_q q! ) * (e-a)_{M-q} (f-a)_{M-q}.     (W)

*Proof.* Pfaff-Saalschuetz (PS): if `gamma+delta = alpha+beta+1-p` then
`sum_t (-p)_t(alpha)_t(beta)_t/((gamma)_t(delta)_t t!) = (gamma-alpha)_p(gamma-beta)_p/((gamma)_p(gamma-alpha-beta)_p)`.

Take `p=r`, `alpha=d-b`, `beta=d-c`, `gamma=d` and clear denominators. This gives the polynomial identity

    (b)_r (c)_r = sum_q binom(r,q) (d-b)_q (d-c)_q (b+c-d)_{r-q} (d+q)_{r-q}.

Insert it on the left of (W) and put `r=q+t`. The inner sum over `t` is again of type (PS), with `p=M-q`,
`alpha=a+q`, `beta=b+c-d`, `gamma=e+q`, `delta=f+q`. Here `gamma-beta = 1-(f-a)-p` and
`gamma-alpha-beta = 1-(f+q)-p`. By `(1-x-p)_p=(-1)^p(x)_p` its value is
`(e-a)_{M-q}(f-a)_{M-q}/((e+q)_{M-q}(f+q)_{M-q})`. Multiply by `(e)_M(f)_M`. QED

`S` satisfies the hypotheses with `d=2i+j+3`, `e=i+j+3/2`, `f=i+mu` and upper parameters `n+i`, `i+j+2`,
`i+mu+1/2` in any order (recall `n+i = M+2i+j+1`). We use (W) twice, with two different choices of `a`.

### Step 5. The ratio v_i/u_i

Take `a=n+i`, `b=i+j+2`, `c=i+mu+1/2`. Then `d-b=i+1`, `d-c=i+mu+1/2`, `e-a=1/2-M-i`, `f-a=1-mu-M-i`, so
`(e-a)_{M-q}(f-a)_{M-q} = (i+1/2)_M (i+mu)_M / ((i+1/2)_q (i+mu)_q)`. Hence (W) reads

    (i+j+3/2)_M S = (i+1/2)_M S'.                                                               (10)

Combine (9), (10), `(x)_i(x+i)_M=(x)_N`, (5), (6) and `i!/(j+2)_i = (j+1)!/(i+1)_{j+1}`:

    v_i = u_i * (J_0/kappa) (j+3/2)_N/(1/2)_N * i!/(j+2)_i = u_i * n (N)_{j+1}/(i+1)_{j+1},   0<=i<=N.  (11)

### Step 6. The sign of u_i

For `i=N` we have `S=1`, so `u_N>0`. Let `i<N`, so `M>=1`. Take `a=i+mu+1/2`, `b=n+i`, `c=i+j+2`. Then `d-b=2-M`,
`d-c=i+1`, `e-a=j/2`, `f-a=-1/2`, and (W) reads `(i+j+3/2)_M (i+mu)_M S = -T_i` with

    T_i = - sum_{q=0}^M (-M)_q (2-M)_q (i+1)_q (i+mu+1/2)_q / ( (2i+j+3)_q q! ) * (j/2)_{M-q} (-1/2)_{M-q}.   (12)

- `M>=2`: `(2-M)_q=0` for `q>=M-1`. For `q<=M-2`: `(-M)_q(2-M)_q>0`, `(j/2)_{M-q}>=0`, and
  `(-1/2)_{M-q} = -(1/2)(1/2)_{M-q-1} < 0`. So every summand of `T_i` is `>=0`, and (12) is the formula in the
  Theorem. `T_i>0` if `j>=1`; `T_i=0` if `j=0`.
- `M=1`: `T_i = j/4+(i+1)/2 = (i+mu)/2 > 0`.

Hence **`u_i<=0` for all `i<N`**. Simplifying (9) with `(2mu)_{2i}=4^i(mu)_i(mu+1/2)_i` and (5):

    u_N = binom(2N+j,j)(N!/(mu)_N)^2,
    u_i = -(j+1)_{N+i} i! T_i / ( 4^i (N-i)! (1/2)_N (mu)_i (mu)_N )     (i<N).                 (13)

### Step 7. Conclusion

By (11), `c_i = n u_i - v_i = n u_i [ 1 - (N)_{j+1}/(i+1)_{j+1} ]`.

- `i=N`: the bracket is `1-N/(N+j+1) = (j+1)/n > 0` and `u_N>0`, so `c_N=(j+1)u_N>0`.
- `i=N-1`: the bracket is 0.
- `i<=N-2`: the bracket is `<0` and `u_i<=0`, so `c_i>=0`.

So `Q = sum c_i Y_i >= 0`, and (13) gives the stated formula. For `j>=1`, `N>=2` we have `c_0>0` and `Y_0=1`, which
gives strict positivity. **QED**

### Why it works

The two parts of the weight `n-|k|` have expansions whose coefficients differ only by the monotone factor
`(N)_{j+1}/(i+1)_{j+1}`. The expansion of the smooth part,
`C_{2N}^{(j+1)}(cos phi) = u_N Y_N - sum_{i<N}|u_i| Y_i`, generalises `U_{2N}=U_N^2-U_{N-1}^2` (the case `j=0`).

---

## 3. Exact tests (EXACT)

| what | range | result |
|---|---|---|
| Sturm sequences in `t=cos^2(theta/2)` on `[0,1]`, own integer code, no use of Section 2 | all `0<=j<=m<=60`, 1891 pairs | `Q>=0` always; zeros only for `j=0` (`m>=1`) and for `m=j+1` |
| same, selected large pairs | 26 pairs, e.g. `(100,1),(100,10),(150,12),(150,75),(180,13),(165,41),(1000,940),(2000,1955),(10^4,10^4-30),(10^5,10^5-3)` | no zero on `[0,1]`, `Q>0` |
| negative controls for the Sturm code | 133 spoiled polynomials | all 133 recognised as sign changing |
| zero counts against sympy | `1<=m<=16`, 152 pairs | agree |
| the derivative formula in the task, symbolically | `0<=j<=m<=6` | correct |
| the displayed lines (3)-(13) | `0<=N,j<=16`, 2601 triples `(N,j,i)`; (8) for `k<=10`; (W) and the polynomial form of (PS) on 400 random rational data sets | correct |
| lines (1), (2) and the two differential identities of Step 2 | `N<=6`, `j<=5`, random Fourier coefficients in (2) | correct |
| Theorem, compared through Fourier coefficients | all `0<=j<=m<=60`, 1891 pairs | identity exact, all `c_i>=0`, strict where claimed |
| Theorem modulo `2^61-1` at a random point | 24 pairs `(N,j)` up to `(800,28)`, `(300,300)`, `(299,1501)`, `(41,40000)`, `(10,100000)` | identity holds; 34 spoiled versions rejected |

The last line is a probabilistic identity test, not a proof. It guards against a formula that is right only for
small parameters.

## 4. Search for a counterexample at large m (NUMERICAL)

Normalise `R = Q_{m,j}(theta)/binom(m,j)^2`. Double precision FFT, at least 16 grid points per period of the highest
frequency. The estimated rounding error is at most `1e-10, 2e-8, 2e-6, 2e-4` for `m = 100, 1000, 10^4, 10^5`.

- `m = 100, 1000, 10^4, 10^5` with 19 values of `j` for `m=100` and 27 for the others (`j=1..5`, near `m^{1/3}`,
  `sqrt(m)`, `m/4`, `m/2`, `m-sqrt(m)`, and `m-30, ..., m-2`): `min R` is always at least `0.4900`, and it
  approaches `1/2` at `theta=pi` as both `m` and `m-j` grow.
- All `1<=j<=m-2`, `m<=170` (14196 pairs): the smallest value is at `(m,j)=(3,1)`, where the exact minimum is
  `8/45=0.1778`. Next are `(4,1)` with `1/4` at `theta=pi` and `(4,2)` with exact minimum `5/18=0.2778`.
- 300-digit evaluation at `(N,j)=(60,60),(90,9),(100,1),(100,10),(40,400),(12,3000)`: the direct sum and the sum of
  squares agree to a relative error below `2e-297`.

So for `j>=1`, `m>=j+2` the inequality is not close to failing. The tight cases are `j=0` and `m=j+1`.

## 5. Remarks

1. **More general weight (PROVED).** The same proof covers `x-|k|` in place of `n-|k|` for every real `x` with
   `m-j <= x <= m+1`: the coefficients are `u_i ( x - n(N)_{j+1}/(i+1)_{j+1} )`, which are `>=0` in this range.
2. **`n=m+1` is optimal (PROVED).** For `m=j+1` the value at `theta=pi` with weight `x-|k|` is `(j+1)(m+1-x)`, which is
   negative as soon as `x>m+1`.
3. **Real j (PROVED, checked exactly for several rational j).** With Gamma quotients instead of factorials the proof
   works verbatim for real `j>=0`. It fails for `-1<j<0`, and so does the statement: for `N=2` the minimum is
   `(j+1)^2(j+2)(j+3)/6 * j/(j+4) < 0`, attained at `cos theta = -(j+2)/(j+4)`.

## 6. What is quoted, and what I did not check

- Quoted without proof: only the Pfaff-Saalschuetz sum (PS), a textbook result. It is the comparison of the
  coefficients of `x^p` in Euler's transformation
  `F(gamma-alpha,gamma-beta;gamma;x) = (1-x)^{alpha+beta-gamma} F(alpha,beta;gamma;x)`.
  The names "Clausen" and "Whipple" are for orientation; both formulas are proved above.
- I did not check how (*) is used elsewhere in the project, because this task was blind.
- The statement "`min R` tends to 1/2" is NUMERICAL only and is not needed.
- Blindness: I did not open `notes`, `paper`, `code/discovery`, or any other file in `referee`. The session showed me the
  repository's latest commit titles, one of which contains the words "sum of squares". The task text suggests the
  same method. No formula came from there.

## 7. Files

All in `code/referee/`. The Sturm and certificate ranges were split, for example
into `0 25`, `26 45`, `46 54`, `55 60`. Each run takes under one minute on a lightly loaded machine; the slowest are
`large 1` to `large 4` of script 1 (about 40 s for `large 3` and `large 4`; up to 75 s with six jobs in parallel).

    A3-blind-squares_1_sturm.py        [mlo mhi] | large 0..4 | cross
    A3-blind-squares_2_links.py        [Nmax jmax]          the displayed lines of the proof
    A3-blind-squares_3_certificate.py  exact [mlo mhi] | modular
    A3-blind-squares_4_hunt.py         big | all | hp
    A3-blind-squares_5_remarks.py                           remarks of Section 5
