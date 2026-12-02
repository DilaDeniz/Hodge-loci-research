"""Self-intersection of the determinantal scroll T = {rank [A;B] <= 2} in a cubic 2m-fold.
T~ = zero locus of a section of O(1,1)^6 on P^N x P^2 (N = 7: threefold in a sixfold; N = 8: fourfold in the hyperplane P^8 of P^9).
Truncated power series in H, l with exact rational coefficients."""
from fractions import Fraction
from math import comb
D = 5
def mul(a, b):
    out = {}
    for (i, j), c in a.items():
        for (k, m), e in b.items():
            if i + j + k + m <= D and j + m <= 2:
                out[(i + k, j + m)] = out.get((i + k, j + m), 0) + c * e
    return out
def pw(a, n):
    out = {(0, 0): Fraction(1)}
    for _ in range(n): out = mul(out, a)
    return out
def inv(a):
    # a = 1 + u
    u = {k: -v for k, v in a.items() if k != (0, 0)}
    out = {(0, 0): Fraction(1)}; term = {(0, 0): Fraction(1)}
    for _ in range(D):
        term = mul(term, u)
        for k, v in term.items(): out[k] = out.get(k, 0) + v
    return out
one = {(0, 0): Fraction(1)}
H = {(1, 0): Fraction(1)}; L = {(0, 1): Fraction(1)}
def lin(a, b): return {(0, 0): Fraction(1), (1, 0): Fraction(a), (0, 1): Fraction(b)}
def integral(expr, N):
    # multiply by (H + l)^6 and take the coefficient of H^N l^2 (no truncation issue: do it exactly)
    tot = Fraction(0)
    for (i, j), c in expr.items():
        # (H+l)^6 = sum C(6,b) H^(6-b) l^b ; need i + 6 - b = N, j + b = 2
        b = 2 - j
        if 0 <= b <= 6 and i + 6 - b == N: tot += c * comb(6, b)
    return tot
for (N, dimX, name) in [(7, 6, 'threefold T in a cubic sixfold (P7)'), (8, 8, 'fourfold T in a cubic eightfold (P8 in P9)')]:
    m = dimX // 2
    cTX = mul(pw(lin(1, 0), dimX + 2), inv(lin(3, 0)))
    cTT = mul(mul(pw(lin(1, 0), N + 1), pw(lin(0, 1), 3)), inv(pw(lin(1, 1), 6)))
    cN = mul(cTX, inv(cTT))
    top = {k: v for k, v in cN.items() if sum(k) == m}
    T2 = integral(top, N)
    deg = integral({(m, 0): Fraction(1)}, N)
    # Chern numbers of T for the record
    print(name, ': degree =', deg, ' T^2 =', T2, ' deg^2/3 =', Fraction(int(deg) ** 2, 3), ' T^2 - deg^2/3 =', T2 - Fraction(int(deg) ** 2, 3))
