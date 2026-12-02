"""Hodge classes on eight-dimensional linear sections of the Cartan cubic, by torus localisation on the Cayley plane (exact).
Model: the 27 weights of the minuscule representation J of E6 = the 27 lines on a cubic surface, as vectors in Z^{1,6};
two weights differ by a root  <=>  the lines are skew.  OP^2 = orbit of the highest weight line in P(J).
 F_1 = O(-1) (the line),  F_2 = affine tangent space (rank 17),  E = (J/F_2)^* (rank 10):  P(E) -> P(J^*) is a resolution of the
 Cartan cubic, and the general section X = P^9 cap cubic is isomorphic to its preimage: X = P(E) cap 17 hyperplanes.
 The Gauss (adjoint) map g: X -> OP^2 is the restriction of the projection.  For classes a, b on OP^2 of codimension 4:
     deg(g^*a) = int s_12(E) a,     g^*a . g^*b = int s_8(E) a b,     s(E) = c(F_2^*).
Checks: deg OP^2 = 78;  deg of the cubic = int s_16(E) = 3;  g^*H = 2h.
Output: the Gram matrix of h^4, g^*sigma', g^*sigma'' on X (sigma', sigma'' the two Schubert classes of codimension 4)."""
from fractions import Fraction as Fr
from itertools import combinations
import random
# the 27 lines: coordinates (l; e1..e6), form diag(1,-1,...,-1)
lines = []
for i in range(6):
    v = [0] * 7; v[1 + i] = 1; lines.append(tuple(v))                       # e_i
for i, j in combinations(range(6), 2):
    v = [1] + [0] * 6; v[1 + i] = -1; v[1 + j] = -1; lines.append(tuple(v))  # l - e_i - e_j
for i in range(6):
    v = [2] + [-1] * 6; v[1 + i] = 0; lines.append(tuple(v))                # 2l - sum_{k != i} e_k
dot = lambda a, b: a[0] * b[0] - sum(x * y for x, y in zip(a[1:], b[1:]))
assert len(lines) == 27 and all(dot(a, a) == -1 for a in lines)
skew = {a: [b for b in lines if b != a and dot(a, b) == 0] for a in lines}
meet = {a: [b for b in lines if dot(a, b) == 1] for a in lines}
assert all(len(skew[a]) == 16 and len(meet[a]) == 10 for a in lines)
K = (-3, 1, 1, 1, 1, 1, 1)                                                  # canonical class; weights = projection to K-perp
random.seed(1)
t = [Fr(random.randint(1, 10**6)) for _ in range(7)]
def w(a):                                                                   # torus weight of the line a, as a number
    proj = [Fr(x) + Fr(k, 3) for x, k in zip(a, K)]
    return proj[0] * t[0] - sum(p * q for p, q in zip(proj[1:], t[1:]))
W = {a: w(a) for a in lines}
assert sum(W.values()) == 0
# truncated equivariant classes at a fixed point: lists of homogeneous components [deg 0, deg 1, ...]
D = 16
def cmul(x, y):
    out = [Fr(0)] * (D + 1)
    for i, a in enumerate(x):
        if a == 0: continue
        for j, b in enumerate(y):
            if i + j > D: break
            out[i + j] += a * b
    return out
def cprod(roots):
    out = [Fr(1)] + [Fr(0)] * D
    for r in roots: out = cmul(out, [Fr(1), r] + [Fr(0)] * (D - 1))
    return out
loc = {}
for a in lines:
    H = -W[a]
    tang = [W[b] - W[a] for b in skew[a]]
    sE = cprod([-W[a]] + [-W[b] for b in skew[a]])          # s(E) = c(F_2^*)
    cT = cprod(tang)                                        # c(T OP^2)
    eu = Fr(1)
    for x in tang: eu *= x
    loc[a] = dict(H=H, sE=sE, cT=cT, eu=eu)
def integral(fn):                                           # fn(point data) -> number (a class of degree 16 restricted)
    return sum(fn(loc[a]) / loc[a]['eu'] for a in lines)
print("deg OP^2 = int H^16 =", integral(lambda d: d['H'] ** 16))
print("deg of the Cartan cubic = int s_16(E) =", integral(lambda d: d['sE'][16]))
print("Euler characteristic = int c_16(T) =", integral(lambda d: d['cT'][16]))
# the two kinds of T-stable P^4: five lines of a sixer, and a maximal set of five skew lines
def is_skew_set(S): return all(dot(a, b) == 0 for a, b in combinations(S, 2))
fives = [S for S in combinations(lines, 5) if is_skew_set(S)]
ext = lambda S: [b for b in lines if b not in S and all(dot(a, b) == 0 for a in S)]
Pa = next(S for S in fives if len(ext(S)) == 1)             # inside a P^5
Pb = next(S for S in fives if len(ext(S)) == 0)             # a maximal P^4
print("number of T-stable P^4: in a P^5:", sum(1 for S in fives if len(ext(S)) == 1), " maximal:", sum(1 for S in fives if len(ext(S)) == 0))
def int_P4(S, fn):
    tot = Fr(0)
    for a in S:
        den = Fr(1)
        for b in S:
            if b != a: den *= (W[b] - W[a])
        tot += fn(loc[a]) / den
    return tot
ka = int_P4(Pa, lambda d: d['cT'][4]); kb = int_P4(Pb, lambda d: d['cT'][4])
print("int_{P^4} H^4 =", int_P4(Pa, lambda d: d['H'] ** 4), int_P4(Pb, lambda d: d['H'] ** 4), ";  int c_4(T) over the two P^4:", ka, kb)
# Schubert classes of codimension 4, dual to the two P^4:  sigma' = (c4 - kb H^4)/(ka - kb),  sigma'' = (ka H^4 - c4)/(ka - kb)
s1 = lambda d: (d['cT'][4] - kb * d['H'] ** 4) / (ka - kb)
s2 = lambda d: (ka * d['H'] ** 4 - d['cT'][4]) / (ka - kb)
print("degrees of the Schubert varieties of codimension 4: ", integral(lambda d: s1(d) * d['H'] ** 12), integral(lambda d: s2(d) * d['H'] ** 12), " (sum of the coefficients of H^4 times these = 78)")
# H^4 = alpha sigma' + beta sigma''
alpha = int_P4(Pa, lambda d: d['H'] ** 4); beta = int_P4(Pb, lambda d: d['H'] ** 4)
print("H^4 = %s sigma' + %s sigma''" % (alpha, beta))
cls = {"h^4": lambda d: d['H'] ** 4 / 16, "g*sigma'": s1, "g*sigma''": s2}
names = list(cls)
print("check g^*H = 2h:  int s_8(E) H^8 =", integral(lambda d: d['sE'][8] * d['H'] ** 8), "(= 256 * 3)")
G = [[integral(lambda d, x=x, y=y: d['sE'][8] * cls[x](d) * cls[y](d)) for y in names] for x in names]
print("Gram matrix on X of", names)
for r in G: print("   ", [str(x) for x in r])
deg1, deg2 = G[0][1], G[0][2]
print("degrees of the fourfolds g^{-1}(Schubert variety):", deg1, deg2, " (alpha*deg' + beta*deg'' =", alpha * deg1 + beta * deg2, "= 16 * 3)")
for nm, i in (("g*sigma'", 1), ("g*sigma''", 2)):
    print(f"primitive part of {nm}: square = {G[i][i] - G[0][i] ** 2 / 3}")
print("product of the two primitive parts:", G[1][2] - G[0][1] * G[0][2] / 3)
