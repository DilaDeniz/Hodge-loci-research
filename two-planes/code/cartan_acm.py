"""Cartan cycles for joins (Theorem joinb with Cartan blocks).  J = M3+M3+M3 (27 coordinates), N = detA+detB+detC-tr(ABC).
x -> x^# = grad N maps the Cartan cubic onto the dual Cayley plane OP^2* (coordinates y_i = dN/dx_i, torus weights w_i).
A Schubert variety Y of codimension 4 in OP^2* is OP^2* cut by y_i = 0 for the weights outside the filter of an element
at depth 12 (minuscule poset of E6/P1, built from the A2^3 subsystem: two weights differ by a root iff their
inner product is 1/3).  Lambda_Y = {x : x^# in Y} = V(N, y_i (i outside)) has codimension 5 and contains OP^2.
On a general P^9 the Cartan block's cycle is W = P^9 cap Lambda_Y, a fourfold of degree 27 or 21 (Lemma cartan).
We compute dim, degree, saturation and the projective dimension of C[W]: W is ACM iff pd = 5."""
import sys, random, itertools
from fractions import Fraction as Fr
from sage.all__sagemath_singular import GF, PolynomialRing, matrix
P = 32003
R27 = PolynomialRing(GF(P), ['a%d%d' % (i, j) for i in range(3) for j in range(3)] + ['b%d%d' % (i, j) for i in range(3) for j in range(3)] + ['c%d%d' % (i, j) for i in range(3) for j in range(3)], order='degrevlex')
x = R27.gens()
A = matrix(R27, 3, 3, x[0:9]); B = matrix(R27, 3, 3, x[9:18]); C = matrix(R27, 3, 3, x[18:27])
N = A.det() + B.det() + C.det() - (A * B * C).trace()
q = [N.derivative(v) for v in x]
# torus weights of the coordinate functions: A_ij ~ e1_i - e2_j, B_ij ~ e2_i - e3_j, C_ij ~ e3_i - e1_j (in (R^3)^3)
def e(k, i):
    v = [Fr(0)] * 9; v[3 * k + i] = Fr(1); return v
def add(u, v, s=1): return [a + s * b for a, b in zip(u, v)]
wx = []
for (k1, k2) in [(0, 1), (1, 2), (2, 0)]:
    for i in range(3):
        for j in range(3): wx.append(add(e(k1, i), e(k2, j), -1))
def proj(v):  # project each R^3 block to sum zero
    out = []
    for k in range(3):
        blk = v[3 * k:3 * k + 3]; s = sum(blk) / 3; out += [b - s for b in blk]
    return out
def ip(u, v): u, v = proj(u), proj(v); return sum(a * b for a, b in zip(u, v))
# weight of q_i: all monomials have the same weight; weight of coordinate function x_a is -wx[a] (dual), so take sums
def polyweight(f):
    ws = set()
    for mon in f.monomials():
        ex = mon.exponents()[0]; w = [Fr(0)] * 9
        for a, c in enumerate(ex):
            for _ in range(c): w = add(w, wx[a], -1)
        ws.add(tuple(proj(w)))
    assert len(ws) == 1, ws
    return list(ws.pop())
wq = [polyweight(f) for f in q]
assert len(set(tuple(w) for w in wq)) == 27
assert all(ip(w, w) == Fr(4, 3) for w in wq)
rng = random.Random(7)
phi = [rng.random() for _ in range(9)]
def val(w): return sum(a * b for a, b in zip(phi, w))
idx = sorted(range(27), key=lambda i: -val(wq[i]))
cover = {i: [] for i in range(27)}   # i covers j (i above j) if wq[i]-wq[j] is a root with positive value
for i in range(27):
    for j in range(27):
        if i != j and ip(wq[i], wq[j]) == Fr(1, 3) and val(wq[i]) > val(wq[j]): cover[i].append(j)
top = idx[0]
depth = {top: 0}
for i in idx:   # longest path from top (graded poset)
    for j in cover[i]:
        if i in depth: depth[j] = max(depth.get(j, 0), depth[i] + 1)
print("depth profile:", [sum(1 for i in depth if depth[i] == k) for k in range(17)])
def filt(i):   # all weights >= i
    up = {i}; changed = True
    while changed:
        changed = False
        for a in range(27):
            if a not in up and any(b in up for b in cover[a]): up.add(a); changed = True
    return up
cands = [i for i in range(27) if depth.get(i) == 12]
L = PolynomialRing(GF(P), 'z', 10, order='degrevlex')
emb = [sum(rng.randrange(P) * zz for zz in L.gens()) for _ in range(27)]
h = R27.hom(emb, L)
for c in cands:
    F = filt(c); outside = [i for i in range(27) if i not in F]
    I = L.ideal([h(N)] + [h(q[i]) for i in outside])
    Is = I.saturation(L.ideal(L.gens()))[0]
    print(f"Schubert element at depth 12: filter size {len(F)}, {len(outside)} quadrics y_i = 0; "
          f"dim W = {Is.dimension()-1}, Hilbert polynomial {Is.hilbert_polynomial()}, saturated: {Is == I}", flush=True)
    F_res = Is.graded_free_resolution()
    pdim = len([k for k in range(1, 12) if F_res.shifts(k)])
    print(f"   projective dimension of C[W] = {pdim} (codimension 5): {'ACM' if pdim == 5 else 'not ACM'}; resolution {F_res}", flush=True)
