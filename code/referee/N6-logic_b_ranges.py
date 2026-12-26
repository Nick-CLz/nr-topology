# N6-logic, script b: EXACT (fractions) checks of the ranges of m and of the interfaces of steps 3, 7 -> 8 and 8
# of notes/NEGATIVE-SHIFTS-handoff.md.  Nothing here is a proof of the inequalities on the continuum; the
# purpose is (1) to find the exact thresholds in m of every numerical constant that the hand proofs use,
# (2) to test every intermediate inequality of the hand proof of step 8 separately at rational points
#     (including the ends x -> 0, x -> 1, the junction t = theta_m, large J and large m),
# (3) to test the two brackets of step 3 exactly for all m <= 3000.
# Run time: about 25 s.
from fractions import Fraction as F
import random, sys
random.seed(20261226)
bad = 0
def expect(cond, msg):
    global bad
    if not cond:
        bad += 1
        print('  FAIL:', msg)

# ---------------------------------------------------------------------------------- thresholds
print('== 1. thresholds in m of the constants used in step 8 and step 3')
def first_m(pred, lo=1, hi=400):
    """smallest m0 such that pred(m) holds for all m0 <= m <= hi (None if pred(hi) fails)"""
    m0 = None
    for m in range(hi, lo - 1, -1):
        if pred(m): m0 = m
        else: break
    return m0
a_ = lambda m: F(m, m + 1); d_ = lambda m: F(1, m + 1); th_ = lambda m: F(8 * m + 4, 3 * m * m)
print('  24 a^2 > 81/4 (case U<0)                    holds for all m >=', first_m(lambda m: 24 * a_(m) ** 2 > F(81, 4)))
print('  theta_m < 1/10                              holds for all m >=', first_m(lambda m: th_(m) < F(1, 10)))
print('  2.8 a - 1 >= 1.706                          holds for all m >=', first_m(lambda m: F(28, 10) * a_(m) - 1 >= F(1706, 1000)))
print('  2.8 a - 1 > 1.59  (what is needed)          holds for all m >=', first_m(lambda m: F(28, 10) * a_(m) - 1 > F(159, 100)))
print('  (64/343)(2/5) - 2 delta > 0   ([0,3/5])     holds for all m >=', first_m(lambda m: F(64, 343) * F(2, 5) - 2 * d_(m) > 0))
print('  53/750 - 2 delta > 0          ([3/5,5/6])   holds for all m >=', first_m(lambda m: F(53, 750) - 2 * d_(m) > 0))
print('  delta/theta_m < 3/8                         holds for all m >=', first_m(lambda m: d_(m) / th_(m) < F(3, 8)))
print('  theta_m/2 > (4/3) delta                     holds for all m >=', first_m(lambda m: th_(m) / 2 > F(4, 3) * d_(m)))
print('  11/36 > theta_m  (x <= 5/6 => t >= theta_m) holds for all m >=', first_m(lambda m: F(11, 36) > th_(m)))
print('  m^2 - 7m + 1 > 0   (step 3, first bracket)  holds for all m >=', first_m(lambda m: m * m - 7 * m + 1 > 0))
print('  2m^2 - 4m - 3 > 0  (step 3, second bracket) holds for all m >=', first_m(lambda m: 2 * m * m - 4 * m - 3 > 0))
print('  values at m = 29: a =', a_(29), ' delta =', d_(29), ' theta_m =', th_(29), '=', float(th_(29)), ' delta/theta_m =', float(d_(29) / th_(29)))
print('  (64/343)(2/5) - 1/15 =', F(64, 343) * F(2, 5) - F(1, 15), ';  53/750 - 1/15 =', F(53, 750) - F(1, 15), ';  (163/108)(4/3) - 599/324 =', F(163, 108) * F(4, 3) - F(599, 324))

# ---------------------------------------------------------------------------------- step 3
print('== 2. step 3: the two brackets, exact, 2 <= m <= 3000')
first_crude = first_exact = None
viol_order = 0
for m in range(2, 3001):
    mu0 = F(m * m, 2 * m - 1)
    S1 = S2 = F(0)
    for k in range(1, m):
        if (m - k) % 2 == 1:
            ck = 1 - F(k, m + 1)
            muk = F(m * m - k * k, 2 * m - 1)
            S1 += ck * muk; S2 += ck * (m - k)
            if not (muk <= m - k): viol_order += 1
    HH = F(m * m * (2 * m + 3), 12 * (m + 1))
    if not (S1 <= S2 <= HH): viol_order += 1
    br1 = (m * m - mu0 * mu0) / 2 - 2 * S1; br2 = m * (m - mu0) - 2 * S2
    cr1 = (m * m - mu0 * mu0) / 2 - 2 * HH; cr2 = m * (m - mu0) - 2 * HH
    # identities claimed in the handoff
    expect(cr1 == F(m ** 3 * (m * m - 7 * m + 1), 6 * (m + 1) * (2 * m - 1) ** 2), 'crude first bracket formula m=%d' % m)
    expect(cr2 == F(m * m * (2 * m * m - 4 * m - 3), 6 * (m + 1) * (2 * m - 1)), 'crude second bracket formula m=%d' % m)
    # closed formulas of report P2 (Lemma 5.2), for comparison
    if m % 2 == 0:
        expect(S1 == F(m * (m + 2) * (5 * m * m - 2 * m + 2), 24 * (m + 1) * (2 * m - 1)) and S2 == F(m * (m + 2) * (2 * m - 1), 12 * (m + 1)), 'P2 formulas, even m=%d' % m)
    else:
        expect(S1 == F((m - 1) * (5 * m * m - 4 * m - 3), 24 * (2 * m - 1)) and S2 == F((m - 1) * (2 * m - 3), 12), 'P2 formulas, odd m=%d' % m)
    ok_crude = cr1 > 0 and cr2 > 0; ok_exact = br1 > 0 and br2 > 0
    if ok_crude and first_crude is None: first_crude = m
    if not ok_crude: first_crude = None
    if ok_exact and first_exact is None: first_exact = m
    if not ok_exact: first_exact = None
    if m in (2, 3, 6, 7, 29, 30):
        print('  m=%d: exact brackets (%.4f, %.4f), with the Hermite-Hadamard bound (%.4f, %.4f)' % (m, br1, br2, cr1, cr2))
print('  order relations mu_k <= m-k, Sig1 <= Sig2 <= m^2(2m+3)/(12(m+1)) violated:', viol_order, 'times')
print('  both brackets > 0 with the bound of the handoff for all m from', first_crude, 'to 3000;  with the exact sums for all m from', first_exact, 'to 3000')
expect(first_crude == 7 and first_exact == 3 and viol_order == 0, 'step 3 thresholds')

# ---------------------------------------------------------------------------------- step 8
print('== 3. step 8 at rational points')
def parts(m, x, sig):
    a = F(m, m + 1); t = 1 - x * x; D = (1 - a * x) / t
    s = sum(sig); U = 2 * a * x - 1 + 2 * x * x * D * s
    q = sum(sj * (2 - sj) for sj in sig)
    mus = sum(sj * (1 + t - sj) / (1 - x * x * sj) for sj in sig)
    lhs = a * s + x * min(s * U, mus * U) - 2 * x * D * q
    return a, t, D, s, U, q, mus, lhs
def smin(m, x):
    t = 1 - x * x; th = th_(m)
    return max(F(1, 2), th / (th + t))
def Gfun(m, x):
    a = F(m, m + 1); t = 1 - x * x; D = (1 - a * x) / t
    return a * (1 + 2 * x * x) - x - 2 * x * D * (2 - smin(m, x) * (1 + 2 * x * x))

def xgrid(m, n=240):
    xs = [F(i, n) for i in range(1, n)]
    xs += [F(1, 10 ** k) for k in (3, 6, 12)] + [1 - F(1, 10 ** k) for k in (3, 4, 6, 9, 12, 20)]
    th = th_(m)
    # rational points on both sides of the junction t = theta_m, and inside the layer t < theta_m
    for fr in (F(1, 1000), F(1, 10), F(5, 11), F(1, 2), F(9, 10), F(999, 1000), F(1001, 1000), F(11, 10), F(2), F(3)):
        tt = th * fr
        if tt < 1:
            # x close to sqrt(1 - tt): rational approximation from float, then use the exact t of that x
            xs.append(F(float((1 - tt)) ** 0.5).limit_denominator(10 ** 9))
    return sorted(set(xs))

def run_box(m, Js=(2, 3, 4, 6, 20), nrand=3, n=240):
    worst = (None, None)
    cnt = [0, 0]
    for x in xgrid(m, n):
        sm = smin(m, x)
        for J in Js:
            cands = [[sm] * J, [F(1)] * J, [sm] + [F(1)] * (J - 1), [sm] * (J - 1) + [F(1)]]
            for _ in range(nrand):
                cands.append([sm + (1 - sm) * F(random.randint(0, 1000), 1000) for _ in range(J)])
            for sig in cands:
                a, t, D, s, U, q, mus, lhs = parts(m, x, sig)
                ratio = lhs / s
                if worst[0] is None or ratio < worst[0]: worst = (ratio, (x, J, [float(v) for v in sig][:3]))
                # the intermediate inequalities of the hand proof
                expect(mus >= s, 'mu* >= sigma')
                expect(2 * mus <= 3 * s and 2 * q <= 3 * s, 'mu*, q <= (3/2) sigma')
                expect(s >= 1, 'sigma >= 1')
                if U < 0:
                    cnt[0] += 1
                    expect(-U <= 1 - 2 * a * x - 2 * x * x * D, '|U| bound')
                    expect(lhs >= s * (a - F(9, 2) * x + 6 * a * x * x), 'case U<0 lower bound')
                else:
                    cnt[1] += 1
                    expect(lhs >= s * Gfun(m, x), 'case U>=0: LHS >= sigma G(x)')
    return worst, cnt

for m in (29, 30, 31, 64, 1000, 10 ** 6):
    worst, cnt = run_box(m, n=(240 if m <= 31 else 120))
    print('  m=%-8d min LHS/sigma over the sample = %.6f at x = %.6f, J = %d, sigma_j = %s;  points with U<0 / U>=0: %d / %d'
          % (m, worst[0], float(worst[1][0]), worst[1][1], worst[1][2], cnt[0], cnt[1]))
    expect(worst[0] > 0, 'step 8 positive, m=%d' % m)

print('== 4. the one-variable function G of the case U >= 0 and the regional bounds of the hand proof (m >= 29)')
for m in (29, 30, 37, 100, 10 ** 4):
    a = F(m, m + 1); dl = F(1, m + 1); th = th_(m)
    mins = {}
    N = 3000
    pts = [F(i, N) for i in range(0, N)] + [1 - F(1, 10 ** k) for k in (4, 5, 6, 8, 10, 14)]
    pts += [F(float(1 - th * F(j, 200)) ** 0.5).limit_denominator(10 ** 9) for j in range(1, 260)]
    for x in pts:
        t = 1 - x * x
        c = 1 - 3 * x + x * x + 4 * x ** 3; u = 2 - (2 * x * x - 1) ** 2
        G = Gfun(m, x)
        expect(c >= F(64, 343), 'c >= 64/343')
        expect(u <= 2, 'u <= 2')
        tGhalf = (1 - x) * c - dl * u            # t * G with s_min replaced by 1/2
        if t >= th:
            expect(t * G == tGhalf, 't G = (1-x)c - delta u where s_min = 1/2')
        expect(t * G >= tGhalf, 'G >= G(s_min = 1/2)')
        if x <= F(3, 5):
            reg = 'A [0,3/5]'; expect(tGhalf >= F(64, 343) * F(2, 5) - F(1, 15), 'bound on [0,3/5]')
            val = t * G
        elif x <= F(5, 6):
            reg = 'B [3/5,5/6]'; expect(c >= F(53, 125) and tGhalf >= F(1, 250), 'bound on [3/5,5/6]')
            val = t * G
        elif t >= th:
            reg = 'C [5/6,1), t>=theta'; expect(u <= F(599, 324) and c >= F(163, 108) and (1 - x) > F(4, 3) * dl and tGhalf > 0, 'bound on [5/6,1), t >= theta_m')
            val = t * G
        else:
            reg = 'D t<theta'
            r = t / th
            br = 2 - smin(m, x) * (1 + 2 * x * x)
            expect(br == (2 * r - 1 + 2 * t) / (1 + r), 'bracket formula in the layer')
            expect(br <= F(6, 10), 'bracket <= 0.6')
            if br > 0:
                expect(r > F(5, 11), 'bracket > 0 only if t/theta > 5/11')
                expect(2 * x * (1 - a * x) / t < F(265, 100), '2xD < 2.65 where the bracket is positive')
            expect(a * (1 + 2 * x * x) - x >= F(28, 10) * a - 1 >= F(1706, 1000), 'a(1+2x^2) - x >= 2.8a - 1 >= 1.706')
            expect(G > F(1706, 1000) - F(159, 100), 'G > 0.116 in the layer')
            val = G
        if reg not in mins or val < mins[reg][0]: mins[reg] = (val, x)
    print('  m=%d:' % m, ';  '.join('%s: min %s = %.5f at x=%.5f' % (k, ('G' if k.startswith('D') else 't*G'), float(vv[0]), float(vv[1])) for k, vv in sorted(mins.items())))

print('== 5. the same function for m <= 28 (the hand proof is not claimed there; comparison with report P3: true for m >= 14, false for m <= 13)')
for m in (12, 13, 14, 20, 28):
    worst, cnt = run_box(m, Js=(2,), nrand=0, n=400)
    print('  m=%-3d min LHS/sigma (J = 2 sample) = %+.6f at x = %.4f, sigma_j = %s' % (m, worst[0], float(worst[1][0]), worst[1][2]))
x = F(12, 25); m = 13
val = parts(m, x, [smin(m, x)] * 2)[-1]
print('  P3 states PSI_min(12/25; 1/2, 1/2) = -821/601250 for m = 13; computed here:', val)
expect(val == F(-821, 601250), 'P3 value at m=13')
print('FAILURES:', bad)
