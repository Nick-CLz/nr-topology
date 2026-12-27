# further mutants, in the direction in which the statement becomes false
src = open('code/referee/U1-section9_s12_mutation.py').read().split('MUT = {')[0]; exec(src)
for fn, old, new, lab in [
  ('shiftproducts', "la = (1 + rs).sum()", "la = 2 * (1 + rs).sum()", 'Lemma 9.6: lambda doubled'),
  ('shiftproducts', "la = (1 + rs).sum()", "la = 1.5 * (1 + rs).sum()", 'Lemma 9.6: lambda * 1.5'),
  ('shiftproducts', "np.linspace(0, 6, 25)", "np.linspace(0, 12, 49)", 'Lemma 9.6: larger range of xi (true statement)'),
  ('shiftkernel', "rs = (e2(M) - e2(K[0])) / m", "rs = (e2(M) - e2(K[0])) / (1.6 * m)", 'convexity: 1/m -> 1/(1.6 m)'),
  ('shiftkernel', "E = np.log(C1 / C2) - np.log((C1 + 2) / (C2 + 2))", "E = .9 * (np.log(C1 / C2) - np.log((C1 + 2) / (C2 + 2)))", 'K_0 + mE = m tau violated'),
  ('shiftkernel', "ck = 1 - k / (m + 1); th", "ck = 1 - .9 * k / (m + 1); th", 'weights c_k'),
  ('shiftkappa', "np.sqrt(4 * (mm * mm - k * k) + grid ** 2 * k * k)", "np.sqrt(4.1 * (mm * mm - k * k) + grid ** 2 * k * k)", 'kappa: 4 -> 4.1'),
]:
    st, nk = run(fn, old, new); print(f'{fn:14s} {st:24s} after {nk} reports   {lab}', flush=True)
