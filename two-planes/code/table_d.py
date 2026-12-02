"""Degree-d block rule: h-vectors, codimensions (h_d), typical codimension h^{m+1,m-1}, and tau^2."""
from fractions import Fraction as Fr
from itertools import combinations_with_replacement as cwr
def mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): out[i + j] += x * y
    return out
def div_1mt4(num):
    # divide by (1-t)^4 as power series, truncate where it becomes zero (Artinian)
    h = list(num)
    for _ in range(4):
        out = []; s = 0
        for x in h: s += x; out.append(s)
        h = out
    while h and h[-1] == 0: h.pop()
    return h
def hP(a, d): return mul([1] * a, [1] * (d - a))
def hD(d):
    n = d; num = [0] * (2 * n + 5)
    num[0] = 1; num[n - 1] -= n * n; num[n] += 2 * (n * n - 1); num[n + 1] -= n * n; num[2 * n] += 1
    return div_1mt4(num)
def typical(d, m):
    J = [1]
    for _ in range(2 * m + 2): J = mul(J, [1] * (d - 1))
    k = m * d - 2 * m - 2
    return J[k] if 0 <= k < len(J) else 0
for d in (3, 4, 5, 6):
    print(f"d = {d}: h(D) = {hD(d)} (socle {len(hD(d))-1} = 2(d-2)), tau_D^2 = {Fr(-d*(d*d-1), 12)}")
print()
for d, m in ((4, 3), (4, 5), (5, 3)):
    print(f"degree {d}, dimension {2*m} (P^{2*m+1}): typical codimension {typical(d, m)}")
    types = []
    for nD in range((m + 1) // 2 + 1):
        b = m + 1 - 2 * nD
        for As in cwr(range(1, d // 2 + 1), b):
            h = [1]
            for a in As: h = mul(h, hP(a, d))
            for _ in range(nD): h = mul(h, hD(d))
            assert len(h) - 1 == (d - 2) * (m + 1)
            k = b + nD
            t2 = Fr((-d) ** (k - 1))
            for a in As: t2 *= Fr(a * (d - a), d)
            for _ in range(nD): t2 *= Fr(-d * (d * d - 1), 12)
            name = ''.join(f'P{a}' for a in As) + 'D' * nD
            print(f"   {name:12s} codim {h[d]:6d}   tau^2 = {t2}")
