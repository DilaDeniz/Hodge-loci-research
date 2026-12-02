"""Quartic fourfolds with two planes meeting in a point: f = sum x_i x_j L_ij + x5 Q = det [[0, x0, x1], [x2, -L13, L03], [x3, L12, -L02]] + x5 Q.
The matrix [[t, x0, x1], [x2, .., ..], [x3, .., ..]] with t a constant deforms f into x5 Q + t(q q' - q'' q''') + ..., a block sum of type
P_1 P_2 P_2 (codimension 11).  Check that phi_1 + lam phi_2 kills (x5, 2x2 minors)_6 exactly for lam = -1."""
import sys, itertools
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from twoplanes_d import *
X = TwoPlanesD(4, 2, 7)
nv = X.nvar; A, B, R = X.A, X.B, X.R
var = lambda i: {tuple(1 if t == i else 0 for t in range(nv)): 1}
L = lambda i, j: X.L[(i, j)]
neg = lambda p: {m: (-v) % PR for m, v in p.items()}
M = [[{}, var(A[0]), var(A[1])], [var(B[0]), neg(L(A[1], B[1])), L(A[0], B[1])], [var(B[1]), L(A[1], B[0]), neg(L(A[0], B[0]))]]
minors = []
for r in itertools.combinations(range(3), 2):
    for c in itertools.combinations(range(3), 2):
        a, b = M[r[0]][c[0]], M[r[0]][c[1]]; cc, d = M[r[1]][c[0]], M[r[1]][c[1]]
        m_ = padd(pmul(a, d) if a and d else {}, pmul(b, cc) if b and cc else {}, -1)
        if m_: minors.append(m_)
gens = [var(rr) for rr in R] + minors
vals = {}
for (a1, a2, name) in ((1, PR - 1, "pi1-pi2"), (1, 1, "pi1+pi2"), (1, 2, "pi1+2pi2"), (1, 5, "pi1+5pi2"), (1, 0, "pi1"), (0, 1, "pi2")):
    bad = 0
    for g in gens:
        dg = max(sum(m) for m in g)
        for mon in monos(X.sigma - dg, nv):
            G = pmul(g, {mon: 1})
            if (a1 * X.P1.phi(G) + a2 * X.P2.phi(G)) % PR: bad += 1
    vals[name] = bad
print("elements of (x5, minors)_6 not killed by the functional of a pi1 + b pi2:", vals)
