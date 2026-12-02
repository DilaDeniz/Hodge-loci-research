"""codim of I_d in S_d for the ideals of c2_block_check.py / quartic_block_check.py (= tangent of the block family)."""
import sys, itertools
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from twoplanes_d import *
from flint import nmod_mat
def ideal_codim(X, gens, deg):
    nv = X.nvar; mons_ = monos(deg, nv); idx = {m: i for i, m in enumerate(mons_)}
    rows = []
    for g in gens:
        dg = max(sum(m) for m in g)
        if dg > deg: continue
        for mon in monos(deg - dg, nv):
            G = pmul(g, {mon: 1}); v = [0] * len(mons_)
            for m, c in G.items(): v[idx[m]] = c
            rows.append(v)
    A = nmod_mat(len(rows), len(mons_), [x for r in rows for x in r], PR)
    return len(mons_) - A.rank()
def setup(d, k, c):
    X = TwoPlanesD(d, k, 7, None, c)
    nv = X.nvar; A, B, R = X.A, X.B, X.R
    var = lambda i: {tuple(1 if t == i else 0 for t in range(nv)): 1}
    L = lambda i, j: X.L[(i, j)]
    neg = lambda p: {m: (-v) % PR for m, v in p.items()}
    M = [[{}, var(A[0]), var(A[1])], [var(B[0]), neg(L(A[1], B[1])), L(A[0], B[1])], [var(B[1]), L(A[1], B[0]), neg(L(A[0], B[0]))]]
    minors = []
    for r in itertools.combinations(range(3), 2):
        for cc in itertools.combinations(range(3), 2):
            a, b = M[r[0]][cc[0]], M[r[0]][cc[1]]; e, f_ = M[r[1]][cc[0]], M[r[1]][cc[1]]
            m_ = padd(pmul(a, f_) if a and f_ else {}, pmul(b, e) if b and e else {}, -1)
            if m_: minors.append(m_)
    return X, [var(rr) for rr in R] + minors
for (d, k, c) in [(3, 3, 2), (3, 4, 2), (4, 2, 2)]:
    X, gens = setup(d, k, c)
    print(f"d={d} k={k} c={c}: codim I_d = {ideal_codim(X, gens, d)}  (Hilbert function of S/I: {[ideal_codim(X, gens, t) for t in range(X.sigma + 1)]})", flush=True)
