"""Arcs inside the block families through a point of V_Z (c = 2):  is Pi1 + lam Pi2 Hodge along them?
quartic fourfolds:  f_t = x5 Q + det [[t, x0, x1], [x2, .., ..], [x3, .., ..]] = f_0 + t G   (type P_1 P_2^2 for t != 0)
cubic sixfolds:      f_t = sum x_r Q_r + det(M + t M')                                     (type L^2 D)
Taylor coefficients of Phi_P(f_0 + g(t)):  c_r(P) = sum_{m=1..r} (-1)^m binom(k+m-1, m) theta_{m-1}(P [g^m]_r)  (delta = Pi1 + lam Pi2).
usage: python3 block_arc.py quartic|cubic R"""
import sys, random, itertools
from math import comb
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from twoplanes_d import *

def det3(M):
    tot = {}
    for perm in itertools.permutations(range(3)):
        t = None
        for i in range(3):
            e = M[i][perm[i]]
            if not e: t = {}; break
            t = e if t is None else pmul(t, e)
        if t: tot = padd(tot, t, perm_sign(perm))
    return tot

def tpoly_mul(a, b, R):
    """a, b: dict t-power -> poly; truncated at t^R"""
    out = {}
    for i, pa in a.items():
        for j, pb in b.items():
            if i + j > R: continue
            out[i + j] = padd(out.get(i + j, {}), pmul(pa, pb))
    return out

def main(kind, R, seed=7):
    rng = random.Random(seed)
    d, k = (4, 2) if kind == "quartic" else (3, 3)
    X = TwoPlanesD(d, k, seed, None, 2)
    nv = X.nvar; A, B = X.A, X.B
    var = lambda i: {tuple(1 if t == i else 0 for t in range(nv)): 1}
    L = lambda i, j: X.L[(i, j)]
    neg = lambda p: {m: (-v) % PR for m, v in p.items()}
    M = [[{}, var(A[0]), var(A[1])], [var(B[0]), neg(L(A[1], B[1])), L(A[0], B[1])], [var(B[1]), L(A[1], B[0]), neg(L(A[0], B[0]))]]
    if kind == "quartic":
        G = padd(pmul(M[1][1], M[2][2]), pmul(M[1][2], M[2][1]), -1)    # coefficient of t
        g = {1: G}
    else:
        Mp = [[random_poly(1, nv, rng) for _ in range(3)] for _ in range(3)]
        # det(M + t M') = sum_t t^j g_j
        tm = [[{0: M[i][j], 1: Mp[i][j]} if M[i][j] else {1: Mp[i][j]} for j in range(3)] for i in range(3)]
        g = {}
        for perm in itertools.permutations(range(3)):
            t = {0: {tuple([0] * nv): 1}}
            for i in range(3): t = tpoly_mul(t, tm[i][perm[i]], 3)
            for p_, pol in t.items():
                g[p_] = padd(g.get(p_, {}), pol, perm_sign(perm))
        g.pop(0, None)
    Ps = monos(X.sigma - d, nv)
    powers = {1: g}
    for m in range(2, R + 1): powers[m] = tpoly_mul(powers[m - 1], g, R)
    for lam in (PR - 1, 1, 2):
        res = []
        for r in range(1, R + 1):
            bad = 0
            for P in Ps:
                tot = 0
                for m in range(1, r + 1):
                    gm = powers[m].get(r)
                    if not gm: continue
                    G_ = pmul({P: 1}, gm)
                    val = (X.P1.theta(m - 1, G_) + lam * X.P2.theta(m - 1, G_)) % PR
                    tot = (tot + (-1) ** m * comb(k + m - 1, m) * val) % PR
                bad += tot != 0
            res.append(bad)
        print(f"{kind}: lam = {lam if lam < PR//2 else lam - PR}: number of P with nonzero t^r coefficient, r = 1..{R}: {res}", flush=True)

if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]))
