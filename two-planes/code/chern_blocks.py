"""Block rule for cubic 2m-folds:  f = sum_{i=1..b} l_i q_i + sum_{j=1..a} det A_j,   2a + b = m + 1.
Gorenstein ideal I = (l_i, q_i, I_{A_j}),  Hilbert series (1+t)^b (1+4t+t^2)^a,  codim of the family = coefficient of t^3.
Basic cycle Z = {l = 0, rank(A_j k1, A_j k2) <= 1 for all j}  (degree 3^a, dimension m):
   Z~ in P^(2m+1-b) x (P^1)^a, zero locus of sum_j O(H + s_j)^3.
For a = 2 also the scroll T = {l = 0, rank [A_1; A_2] <= 2} (degree 15), in P^(m+4) x P^2, zero locus of O(H + l)^6.
Exact rational arithmetic with truncated power series."""
from fractions import Fraction
from itertools import product
from math import comb
import sys
def series_ops(nv, caps, D):
    def mul(x, y):
        out = {}
        for e1, c1 in x.items():
            for e2, c2 in y.items():
                e = tuple(i + j for i, j in zip(e1, e2))
                if sum(e) <= D and all(ei <= ci for ei, ci in zip(e, caps)):
                    out[e] = out.get(e, 0) + c1 * c2
        return out
    def pw(x, n):
        out = {(0,) * nv: Fraction(1)}
        for _ in range(n): out = mul(out, x)
        return out
    def inv(x):
        u = {k: -v for k, v in x.items() if any(k)}
        out = {(0,) * nv: Fraction(1)}; term = dict(out)
        for _ in range(D):
            term = mul(term, u)
            for k, v in term.items(): out[k] = out.get(k, 0) + v
        return out
    return mul, pw, inv
def lin(nv, coeffs):
    out = {(0,) * nv: Fraction(1)}
    for i, c in coeffs.items():
        e = [0] * nv; e[i] = 1; out[tuple(e)] = Fraction(c)
    return out
def hilb(a, b):
    h = [1]
    for _ in range(b): h = [x + y for x, y in zip(h + [0], [0] + h)]
    for _ in range(a):
        n = [0] * (len(h) + 2)
        for i, x in enumerate(h):
            n[i] += x; n[i + 1] += 4 * x; n[i + 2] += x
        h = n
    return h
def Z2(a, b):
    m = 2 * a + b - 1; NP = 2 * m + 1 - b; nv = 1 + a
    caps = (NP,) + (1,) * a
    mul, pw, inv = series_ops(nv, caps, m)
    num = pw(lin(nv, {0: 1}), b)
    for j in range(a): num = mul(num, pw(lin(nv, {0: 1, 1 + j: 1}), 3))
    den = lin(nv, {0: 3})
    for j in range(a): den = mul(den, pw(lin(nv, {1 + j: 1}), 2))
    cN = mul(num, inv(den))
    # class of Z~: prod_j (H + s_j)^3 = prod_j (H^3 + 3 H^2 s_j);  integrate: coefficient of H^NP prod s_j
    tot = Fraction(0)
    for e, c in cN.items():
        if sum(e) != m: continue
        # need H^(NP - e0) prod s_j^(1 - e_j) from prod_j (H^3 + 3H^2 s_j)
        k = sum(1 - ej for ej in e[1:])            # number of factors contributing 3 H^2 s_j
        if 3 * a - k == NP - e[0]: tot += c * 3 ** k
    return m, tot
def T2(m):
    NP = m + 4; nv = 2; caps = (NP, 2)
    mul, pw, inv = series_ops(nv, caps, m)
    cN = mul(mul(pw(lin(2, {0: 1}), m - 3), pw(lin(2, {0: 1, 1: 1}), 6)), inv(mul(lin(2, {0: 3}), pw(lin(2, {1: 1}), 3))))
    tot = Fraction(0)
    for e, c in cN.items():
        if sum(e) != m: continue
        bb = 2 - e[1]
        if 0 <= bb <= 6 and e[0] + 6 - bb == NP: tot += c * comb(6, bb)
    return tot
ZD = {'z': (1, 3), 'd': (2, 6)}
print("Types L^b D^a (b + 2a = m + 1).  c_m(N_g) is computed on the resolution Z~; it equals Z^2 when Z is smooth (a = 0 or m <= 3).")
print("For m = 4 the cycle Z has a*3^(a-1) cone points over P^1 x P^2, each contributing 2.  Rule: Z^2 = (z^2 + (-1)^m d)/3, z = 3^a, d = 2^b 6^a.")
print("type  | m  2m | Hilbert series of S/I | codim | deg Z | c_m(N_g) | cone points | Z^2 | rule")
for m in range(1, 5):
    for a in range(0, (m + 1) // 2 + 1):
        b = m + 1 - 2 * a
        if b < 0: continue
        mm, cm = Z2(a, b); h = hilb(a, b)
        z = 3 ** a; d = 2 ** b * 6 ** a
        rule = Fraction(z * z + (-1) ** m * d, 3)
        pts = 0 if (a == 0 or m <= 3) else a * 3 ** (a - 1)
        z2 = cm + 2 * pts
        print(f"L^{b}D^{a} | {m} {2*m:2d} | {h} | {h[3] if len(h) > 3 else 0} | {z} | {cm} | {pts} | {z2} | {rule}   {'OK' if z2 == rule else 'MISMATCH'}")
print()
print("Two determinants, type L^(m-3) D D: the scroll T of degree 15 is smooth for m <= 5;  T^2 = 75 - 3(-2)^(m-1)")
for m in range(3, 6):
    t2 = T2(m)
    print(f"m = {m}: T^2 = {t2},  T^2 - 75 = {t2 - 75},  -3(-2)^(m-1) = {-3 * (-2) ** (m - 1)}   {'OK' if t2 - 75 == -3 * (-2) ** (m - 1) else 'MISMATCH'}")
