"""Cubic eightfolds containing a Segre fourfold S = P^2 x P^2 (in a hyperplane P^8 of P^9).
Everything is computed on S, in the bihomogeneous ring C[a0,a1,a2; b0,b1,b2]  (x_{3i+j} = a_i b_j, x_9 = 0).
  f = x_9 Q + sum_k l_k m_k   (m_k the nine 2x2 minors, l_k linear, Q quadric; random integers mod p)
  phi_S : the functional on S_5 vanishing on I_S(5) + J_5   (nullity checked = 1)
  codim T L_S  = dim S_3 / (I_S + J)_3            (all deformations of S in P^9 are projective)
  codim T NL([S]) = rank of  S_3 x S_2 -> C, (A,P) -> phi_S(AP)
usage: python3 segre_locus.py SEED"""
import sys, random, itertools
from flint import nmod_mat
p = 2147483647
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
rnd = random.Random(seed)
def mons(d):    # monomials of degree d in 3 variables
    return [m for m in itertools.product(range(d + 1), repeat=3) if sum(m) == d]
def bimons(d): return [a + b for a in mons(d) for b in mons(d)]
B = {d: bimons(d) for d in range(1, 6)}
IDX = {d: {m: i for i, m in enumerate(B[d])} for d in B}
add = lambda u, v: tuple(x + y for x, y in zip(u, v))
def mul(F, G):
    out = {}
    for e1, c1 in F.items():
        for e2, c2 in G.items():
            e = add(e1, e2); out[e] = (out.get(e, 0) + c1 * c2) % p
    return {e: c for e, c in out.items() if c}
def padd(F, G, s=1):
    out = dict(F)
    for e, c in G.items(): out[e] = (out.get(e, 0) + s * c) % p
    return {e: c for e, c in out.items() if c}
def xS(c):      # restriction of x_c to S, c = 3i+j < 9
    i, j = divmod(c, 3); e = [0] * 6; e[i] = 1; e[3 + j] = 1; return {tuple(e): 1}
def lin():      # restriction to S of a random linear form in x_0..x_9
    out = {}
    for c in range(9): out = padd(out, xS(c), rnd.randint(-5, 5))
    return out
def quad():     # restriction to S of a random quadric
    out = {}
    for c in range(9):
        for d in range(c, 9): out = padd(out, mul(xS(c), xS(d)), rnd.randint(-5, 5))
    return out
# minors m = x_{3i+j} x_{3i'+j'} - x_{3i+j'} x_{3i'+j},  d m / d x_c restricted to S
minors = [(i, i2, j, j2) for i in range(3) for i2 in range(i + 1, 3) for j in range(3) for j2 in range(j + 1, 3)]
def dminor(mn, c):
    i, i2, j, j2 = mn; out = {}
    for (u, v, s) in ((3 * i + j, 3 * i2 + j2, 1), (3 * i + j2, 3 * i2 + j, -1)):
        if c == u: out = padd(out, xS(v), s)
        if c == v: out = padd(out, xS(u), s)
    return out
ls = [lin() for _ in minors]; Q = quad()
dF = []
for c in range(9):
    g = {}
    for mn, l in zip(minors, ls): g = padd(g, mul(l, dminor(mn, c)))
    dF.append(g)
dF.append(Q)                                    # df/dx_9 restricted to S
def vec(F, d):
    v = [0] * len(B[d])
    for e, c in F.items(): v[IDX[d][e]] = c
    return v
def span_rank(gens, d): return nmod_mat(len(gens), len(B[d]), [x for g in gens for x in vec(g, d)], p).rank()
# J restricted to S, degrees 3 and 5
J3 = [mul({m: 1}, g) for g in dF for m in B[1]]
r3 = span_rank(J3, 3)
print(f"[seed {seed}] dim (S_3/(I_S+J)_3) = {len(B[3]) - r3}   -> codim T L_S = {len(B[3]) - r3}")
J5 = [mul({m: 1}, g) for g in dF for m in B[3]]
M5 = nmod_mat(len(J5), len(B[5]), [x for g in J5 for x in vec(g, 5)], p)
K, nul = M5.nullspace()
print(f"   dim S_5/(I_S+J)_5 = {nul}")
assert nul == 1
phi = [int(K[i, 0]) for i in range(len(B[5]))]
rows = []
for g in B[3]:
    for h in B[2]:
        rows.append(phi[IDX[5][add(g, h)]])
P = nmod_mat(len(B[3]), len(B[2]), rows, p)
print(f"   rank of S_3 x S_2 -> C  =  codim T NL([S]) = {P.rank()}   (h^(5,3) = 45)")
# Hilbert function of the Artinian ring on S
for d in (1, 2, 3, 4, 5):
    gens = [mul({m: 1}, g) for g in dF for m in (B[d - 2] if d > 2 else [tuple([0] * 6)])] if d >= 2 else []
    rk = span_rank(gens, d) if gens else 0
    print(f"   dim (C[S]/J)_({d},{d}) = {len(B[d]) - rk}")
