"""Validation of the block rule by intersection numbers of linear spaces only (exact, no period computations).
On a sum in separate variables each block class is a combination of linear spaces of its hypersurface:
   L: a point minus the average of the three points          (2/3, -1/3, -1/3)   dimension 0
   D: twisted cubic = h + l^+ - l^-  (two skew lines)        (+1, -1)            dimension 1
   P: quintic del Pezzo = h^2 + P^1 + P^2 (two disjoint planes in the cubic fourfold)   (+1, +1)   dimension 2
The join of linear spaces is a linear space of dimension m, and two m-planes in a cubic 2m-fold that meet in a P^r have
intersection number (1 - (-2)^(r+1))/3   (r = -1: disjoint).
So tau^2 is a finite signed sum.  It is compared with the rule (-1)^m 2^b 6^a 14^c / 3, and the constant of the join formula
is recomputed for linear spaces."""
from fractions import Fraction as Fr
from itertools import product
BL = {'L': (0, [Fr(2, 3), Fr(-1, 3), Fr(-1, 3)]), 'D': (1, [Fr(1), Fr(-1)]), 'P': (2, [Fr(1), Fr(1)])}
def plane_number(r): return Fr(1 - (-2) ** (r + 1), 3)
def tau2(blocks):
    comps = [BL[b] for b in blocks]
    m = sum(d + 1 for d, _ in comps) - 1
    spaces = list(product(*[range(len(c)) for _, c in comps]))
    coef = {}
    for T in spaces:
        c = Fr(1)
        for i, u in enumerate(T): c *= comps[i][1][u]
        coef[T] = c
    tot = Fr(0)
    for T in spaces:
        for U in spaces:
            r = sum(comps[i][0] + 1 for i in range(len(T)) if T[i] == U[i]) - 1
            tot += coef[T] * coef[U] * plane_number(r)
    deg = sum(coef.values())            # degree of the combination (nonzero only for pure P types)
    return m, len(spaces), tot - deg * deg / 3
print("type | m | number of linear spaces | tau^2 from linear spaces | rule (-1)^m 2^b 6^a 14^c / 3")
ok = True
for m in range(0, 8):
    for c in range(0, (m + 1) // 3 + 1):
        for a in range(0, (m + 1 - 3 * c) // 2 + 1):
            b = m + 1 - 2 * a - 3 * c
            if b > 6: continue
            blocks = 'L' * b + 'D' * a + 'P' * c
            mm, ns, t2 = tau2(blocks)
            rule = Fr((-1) ** m * 2 ** b * 6 ** a * 14 ** c, 3)
            ok &= (t2 == rule and mm == m)
            print(f"{blocks or '-':8s} | {m} | {ns:4d} | {str(t2):>10s} | {str(rule):>10s}  {'OK' if t2 == rule else 'MISMATCH'}")
print("all types agree:", ok)
print()
print("join constant from linear spaces: join of an m1-plane and an m2-plane is an (m1+m2+1)-plane;")
print("primitive square of an m-plane = -(-2)^(m+1)/3;  kappa = square(join) / (square1 * square2)")
sq = lambda m: Fr(-(-2) ** (m + 1), 3)
print("kappa(m1,m2) for m1, m2 = 0..5:", sorted({sq(m1 + m2 + 1) / (sq(m1) * sq(m2)) for m1 in range(6) for m2 in range(6)}))
print()
print("closed form: tau^2 = -(1/3) prod Q_i,  Q = S^2 + ((-2)^(dim+1) - 1) sum c_u^2 :")
for b, (dim, cs) in BL.items():
    S = sum(cs); Q = S * S + ((-2) ** (dim + 1) - 1) * sum(x * x for x in cs)
    print(f"   block {b}: S = {S}, Q = {Q}")
