"""Cubics with k-planes meeting in a P^(k-2) (c=2):  f = sum_{i in A, j in B} x_i x_j L_ij + sum_r x_r Q_r  equals
det [[0, x0, x1], [x2, -L13, L03], [x3, L12, -L02]] + sum_r x_r Q_r, a block sum of type L^(k-1) D.
Check that the period functional of Pi1 + lam Pi2 vanishes on I_sigma, I = (x_r, 2x2 minors), exactly for lam = -1."""
import sys
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from twoplanes_d import *
for k in (3, 4):
    X = TwoPlanesD(3, k, 7, None, 2)
    nv = X.nvar; A, B, R = X.A, X.B, X.R
    var = lambda i: {tuple(1 if t == i else 0 for t in range(nv)): 1}
    L = lambda i, j: X.L[(i, j)]
    neg = lambda p: {m: (-v) % PR for m, v in p.items()}
    M = [[{}, var(A[0]), var(A[1])], [var(B[0]), neg(L(A[1], B[1])), L(A[0], B[1])], [var(B[1]), L(A[1], B[0]), neg(L(A[0], B[0]))]]
    det = {}
    import itertools
    for perm in itertools.permutations(range(3)):
        t = None
        for i in range(3):
            e = M[i][perm[i]]
            if not e: t = {}; break
            t = e if t is None else pmul(t, e)
        if t: det = padd(det, t, perm_sign(perm))
    bil = {}
    for i in A:
        for j in B: bil = padd(bil, pmul(pmul(var(i), var(j)), L(i, j)))
    print(f"k={k}: bilinear part equals det of the 3x3 matrix: {padd(det, bil, -1) == {}}")
    minors = []
    for r in itertools.combinations(range(3), 2):
        for c in itertools.combinations(range(3), 2):
            a, b = M[r[0]][c[0]], M[r[0]][c[1]]; cc, d = M[r[1]][c[0]], M[r[1]][c[1]]
            minors.append(padd(pmul(a, d) if a and d else {}, pmul(b, cc) if b and cc else {}, -1))
    gens = [var(rr) for rr in R] + [m for m in minors if m]
    sig = X.sigma
    vals = {}
    for (a1, a2, name) in ((1, PR - 1, "pi1-pi2"), (1, 1, "pi1+pi2"), (1, 2, "pi1+2pi2"), (1, 5, "pi1+5pi2"), (1, 0, "pi1"), (0, 1, "pi2")):
        bad = 0
        for g in gens:
            dg = max(sum(m) for m in g)
            for mon in monos(sig - dg, nv):
                G = pmul(g, {mon: 1})
                if (a1 * X.P1.phi(G) + a2 * X.P2.phi(G)) % PR: bad += 1
        vals[name] = bad
    print(f"   number of elements of I_sigma not killed by phi_1 + lam phi_2: {vals}")
