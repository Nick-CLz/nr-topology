# negative controls for t12.py: the speeds v_k = m-k are not sufficient for n = 10 (W < 0 at theta = pi) nor for n = 11
src = open('code/referee/T5-whole_t12.py', encoding='utf-8').read().split('for n in (3, 4')[0]
exec(src)
for n in (10, 11):
    v2 = [None] + [F((n - 1 - k) ** 2) for k in range(1, n)]
    try: print(n, run(n, v2))
    except AssertionError: print('n =', n, 'with v_k = m-k: the test fails, as it must')
# direct value at theta = pi, tau^2 = 17/50, n = 10
n, m, x = 10, 9, F(17, 50); ck = [F(n - k, n) for k in range(n)]
W = 1 + 2 * sum(ck[k] * (-1) ** k for k in range(1, n)) + x / 2 * (m * m + 2 * sum(ck[k] * (m - k) ** 2 * (-1) ** k for k in range(1, n)))
W += sum(x ** i / factorial(2 * i) * (m ** (2 * i) - 2 * sum(ck[k] * (m - k) ** (2 * i) for k in range(1, n, 2))) for i in range(2, 40))
print('W(pi) =', float(W))
