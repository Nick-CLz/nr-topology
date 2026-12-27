# U1 / s12: mutation test of shiftkappa, shiftproducts, shiftkernel (in memory only; code/check_proof.py is read, never written)
import io, contextlib, sys, time, warnings
warnings.filterwarnings('ignore')
SRC = open('code/check_proof.py').read()
def body(name):
    i = SRC.index(f'def {name}('); j = SRC.index('\ndef ', i + 5); return i, j
def run(fn, old, new, count=1):
    i, j = body(fn); b = SRC[i:j]
    if old is not None:
        assert b.count(old) >= 1, ('pattern not found', fn, old); b = b.replace(old, new, count)
    code = SRC[:i] + b + SRC[j:]; code = code[:code.index("if __name__ == '__main__'")]
    ns = {'__name__': 'mut', '__file__': 'code/check_proof.py'}; exec(compile(code, 'mut', 'exec'), ns); out = io.StringIO()
    try:
        with contextlib.redirect_stdout(out): ns[fn]()
        return 'SURVIVED', out.getvalue().count('  ok  ')
    except AssertionError as e:
        import traceback; tb = traceback.extract_tb(sys.exc_info()[2])[-1]; return 'caught', out.getvalue().count('  ok  ')
    except Exception as e: return 'caught (' + type(e).__name__ + ')', out.getvalue().count('  ok  ')
MUT = {
 'shiftkappa': [
  (None, None, 'unchanged'),
  ("low('(i): 2/(C+2)-|beta-kappa|', 2 / (grid + 2)", "low('(i): 2/(C+2)-|beta-kappa|', 1.99 / (grid + 2)", 'Lemma 9.3(i): constant 2 -> 1.99'),
  ("(2 * mm - 2) / (2 * mm - 3) - q", "(2 * mm) / (2 * mm - 1) - q", 'Lemma 9.3(ii): 1+1/(2m-3) -> 1+1/(2m-1)'),
  ('1 - abs(np.array(_beta(mm + 1, grid))[:-1] - be)', '0.99 - abs(np.array(_beta(mm + 1, grid))[:-1] - be)', 'Step 1: bound 1 -> 0.99'),
  ("(1 + rho * de) * b - (k2", "(1 - rho * de) * b - (k2", '(48): sign of delta'),
  ("rs = 2 * m + 1 - (2 + rho * de) * b", "rs = 2 * m + 1 - (2 - rho * de) * b", 'Step 1: sign of delta'),
  ("3: F(4, 3)" if "3: F(4, 3)" in SRC else "2: F(3, 2)}", "3: F(5, 4)" if "3: F(4, 3)" in SRC else "2: F(7, 5)}", 'mu_2 = 3/2 -> 7/5'),
  ("(6 - 2 * cp)", "(5 - 2 * cp)", 'derivative of chi'),
  ("for k in range(6, 2001))", "for k in range(5, 2001))", 'Corollary 9.4: m >= 6 -> m >= 5'),
  ("4 * (j + 1) * (j + 2) * q[j + 2]", "4 * (j + 1) * (j + 1) * q[j + 2]", 'equation for the coefficients'),
  ("- (2 * m - 1 - rho) * be", "- (2 * m - rho) * be", 'Riccati equation'),
  ("(5 * m - 3) / (m * (2 * m - 3))", "(5 * m - 2) / (m * (2 * m - 3))", 'constant 5m-3'),
 ],
 'shiftproducts': [
  (None, None, 'unchanged'),
  ("(x * s / t * H)" if "(x * s / t * H)" in SRC else "x * s / t * H", "2 * x * s / t * H", "formula for G'"),
  ("for i in range(J) for j in range(i)); assert sp.cancel", "for i in range(J) for j in range(J) if i != j); assert sp.cancel", '(50): factor 1/2 of the sum over ordered pairs omitted'),
  ("a * (2 - a) / t + l) for", "a * (3 - a) / t + l) for", '(50): Omega'),
  ("9 / 8 - qn", "1.12 - qn", 'Step 3: 9/8 -> 1.12'),
  ("np.where(lo, 8 / 3,", "np.where(lo, 2.6,", 'Step 3: 8/3 -> 2.6'),
  ("1 / tt + 1.5) - Bn", "1 / tt + 1.1) - Bn", 'Step 3: 1/t+3/2 -> 1/t+1.1'),
  ("1.5 * sn - (1 + rr)", "1.45 * sn - (1 + rr)", 'Step 3: 3/2 -> 1.45'),
  ("f(273, 64) ** 2 < f(59, 3)", "f(273, 64) ** 2 < f(54, 3)", 'Step 4: discriminant'),
  ("pmin >= 13 / 256", "pmin >= .4", 'Step 5: bound 13/256 -> 0.4'),
  ("co = 1 - k / (m + 1)", "co = 1 - k / (m + 4.)", 'Proposition 9.7: weights c_k'),
  ("om = om / om.max(); la = (1 + rs).sum()", "om = om / om.max(); la = .5 * (1 + rs).sum()", 'Lemma 9.6: lambda halved'),
  ("2 * (m * (th + 2 * mp.pi * l) - mp.sin(m * th))", "2 * (m * (th + 2 * mp.pi * l) + mp.sin(m * th))", 'Lemma 9.5: transform of (1-x)^2'),
 ],
 'shiftkernel': [
  (None, None, 'unchanged'),
  ("(H + 1 + r * r) / r, (H + 1 + s * s) / s", "(H + 1 + r * r) / r, (H + 1.01 + s * s) / s", 'C(r)'),
  ("m - F(2, m + 1)", "m - F(1, m + 1)", 'sum of the c_k'),
  ("F(774, 1000)", "F(773, 1000)", 'constant 0.774 -> 0.773'),
  ("br(8) < F(481, 1000)", "br(8) < F(480, 1000)", 'bracket 0.481 -> 0.480'),
  ("E - abs(L - K)", ".85 * E - abs(L - K)", 'Corollary 9.4: E -> 0.85 E'),
  ("rs = (e2(M) - e2(K[0])) / m", "rs = (e2(M) - e2(K[0])) / (1.3 * m)", 'convexity: 1/m -> 1/(1.3 m)'),
  ("1 - 2 * (ck * dif)[1:-1].sum() / (m * rs)", "1 - 9 * (ck * dif)[1:-1].sum() / (m * rs)", '(52): factor 2 -> 9'),
  ("V = e2(M) + cos[:, 1:]", "V = .2 * e2(M) + cos[:, 1:]", 'calV: constant term reduced to 1/5'),
  ("N = cos @ (ck * e2(K)) + cos @ ck", "N = cos @ (ck * e2(K)) - .05 * e2(K[0]) + cos @ ck", 'N: constant term reduced'),
  (".5 ** k[1:]", ".45 ** k[1:]", 'case C_1 >= 4: 2^-k -> 0.45^k'),
  ("(q[1:3] <= .774 ** m)", "(q[1:3] <= .6 ** m)", 'case C_1 >= 4: 0.774^m -> 0.6^m'),
 ],
}
t0 = time.time()
for fn in (sys.argv[1:] or list(MUT)):
    for old, new, lab in MUT[fn]:
        st, nk = run(fn, old, new); print(f'{fn:14s} {st:24s} after {nk} reports   {lab}', flush=True)
print(f'{time.time() - t0:.0f} s')
