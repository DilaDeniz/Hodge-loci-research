"""The excess formula for complete intersections (Cayley analogue of Theorem E), exact mod p.

F = sum_i y_i f_i = sum_{a,b} x_a x_b LL_ab + sum_rho x_rho QQ_rho  with  LL_ab = sum_i y_i L^i_ab,  QQ_rho = sum_i y_i Q^i_rho
(bidegrees (1,-2) and (1,-1)): the shape of a hypersurface in the Cayley ring.  On L = Pi1 cap Pi2 put
   Lambda_L = C[x_C, y] / (QQ_rho|L),   M_L = (LL_ab|L),   P-bidegree (k-1, b).
Prediction:  excess = dim (C[x_C, y] / (QQ|L, det M_L))_(k-1,b)  for lambda != lambda_c = (-1)^(c+1),
             excess = dim (C[x_C, y] / (QQ|L))_(k-1,b)          at lambda = lambda_c.
For r = 1 this is Theorem E in its dual form.  The program compares with the excess computed from the period functionals.
usage: python3 ci_excess.py degs:k:c ...   (no arguments: the default list)"""
import sys, itertools
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from ci_planes import *


def to_L(p, X):
    """restrict to L: x_A = x_B = x_R = 0; variables (x_C, y)"""
    out = {}
    for m, v in p.items():
        if any(m[i] for i in X.A + X.B + X.R): continue
        mm = tuple(m[i] for i in X.C) + tuple(m[X.nx + i] for i in range(X.r))
        out[mm] = (out.get(mm, 0) + v) % PR
    return {a: b for a, b in out.items() if b}


def ymono(i, X):
    return {tuple(1 if t == X.nx + i else 0 for t in range(X.nv)): 1}


def predicted(X):
    k, c, r, b = X.k, X.c, X.r, X.b
    m = len(X.C)
    LL = {ab: {} for ab in itertools.product(X.A, X.B)}
    for i in range(r):
        for ab, Lab in X.Lc[i].items(): LL[ab] = padd(LL[ab], pmul(ymono(i, X), Lab))
    QQ = []
    for rho in X.R:
        q = {}
        for i in range(r): q = padd(q, pmul(ymono(i, X), X.Qc[i][rho]))
        QQ.append(to_L(q, X))
    ML = [[to_L(LL[(a, bb)], X) for bb in X.B] for a in X.A]
    det = {}
    for perm in itertools.permutations(range(c)):
        t = {tuple([0] * (m + r)): 1}
        for i in range(c): t = pmul(t, ML[i][perm[i]])
        det = padd(det, t, perm_sign(perm))
    def mons_L(a, bdeg):
        out = []
        for beta in monos(a, r) if a >= 0 else []:
            ex = bdeg + sum(bi * di for bi, di in zip(beta, X.degs))
            if ex < 0: continue
            for mx in monos(ex, m): out.append(mx + beta)
        return out
    tgt = mons_L(k - 1, b); tix = {mm: i for i, mm in enumerate(tgt)}
    gensQ = [pmul(q, {mm: 1}) for q in QQ for mm in mons_L(k - 2, b + 1)]
    gensD = [pmul(det, {mm: 1}) for mm in mons_L(k - 1 - c, b + 2 * c)] if det else []
    def rank_of(gens):
        if not gens or not tgt: return 0
        A = nmod_mat(len(tgt), len(gens), PR)
        for j, p in enumerate(gens):
            for mm, v in p.items(): A[tix[mm], j] = v
        return A.rank()
    return len(tgt) - rank_of(gensQ + gensD), len(tgt) - rank_of(gensQ)


def computed(X):
    Ps, As, M1, M2 = X.dphi()
    cz = vstack(M1, M2).rank()
    lc = (-1) ** (X.c + 1)
    return cz, cz - stack_rank([M1, M2], [1, 7]), cz - stack_rank([M1, M2], [1, lc % PR])


DEFAULT = ["3:3:1", "3:3:2", "3:3:3", "4:2:1", "4:2:2", "2,3:2:1", "2,3:2:2", "2,3:2:3", "2,2,2:2:1", "2,2,2:2:2", "2,2,2:2:3",
           "2,4:2:1", "2,4:2:2", "2,4:2:3", "3,3:2:1", "3,3:2:2", "3,3:2:3", "2,2,3:2:1", "2,2,3:2:2", "2,2,3:2:3",
           "2,3:3:1", "2,3:3:2", "2,3:3:3", "2,3:3:4", "2,5:2:1", "2,5:2:2", "3,4:2:1", "3,4:2:2", "2,2,2:3:2", "2,2,2:3:3", "2,2,2:3:4"]

if __name__ == "__main__":
    allok = True
    for s_ in sys.argv[1:] or DEFAULT:
        dg, k, c = s_.split(":")
        degs = [int(t) for t in dg.split(",")]; k, c = int(k), int(c)
        try:
            X = TwoPlanesCI(degs, k, c, 1)
        except AssertionError as err:
            print(f"degs={tuple(degs)} k={k} c={c}: skipped ({err})", flush=True); continue
        pg, pc = predicted(X)
        cz, eg, ec = computed(X)
        ok = (pg, pc) == (eg, ec); allok &= ok
        print(f"degs={tuple(degs)} k={k} c={c}: codim TV_Z={cz};  formula {pg} / {pc};  computed {eg} / {ec}"
              f"  (lambda=7 / lambda_c={(-1) ** (c + 1)})   agree: {ok}", flush=True)
    print("all agree:", allok)
