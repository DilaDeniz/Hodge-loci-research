"""Tangent of an arc of the block family through a point X of V_Z (c = 2), and the first-order condition for a pi1 + b pi2.
quartic fourfolds:  f_t = x5 Q + det [[t, x0, x1], [x2, .., ..], [x3, .., ..]],  tangent G = (2x2 minor of the lower right block)
cubic 2k-folds:     f_t = sum x_r Q_r + det(M + t M'),                          tangent G = d/dt det(M + t M') at t = 0
If the block family lies in NL(tau) with tau_prim = a pi1 + b pi2, then (a phi_1 + b phi_2)(P G) = 0 for every P in S_(sigma-d).
The program counts the P (monomials) with phi_1(PG) != 0, phi_2(PG) != 0 and (phi_1 - phi_2)(PG) != 0.
phi_1(PG) = phi_2(PG) for all P together with phi_1(PG) != 0 for some P forces a + b = 0.
usage: python3 block_tangent.py [seed ...]"""
import sys, random, itertools
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from twoplanes_d import *


def tangent(kind, k, seed):
    rng = random.Random(seed)
    d = 4 if kind == "quartic" else 3
    X = TwoPlanesD(d, k, seed, None, 2)
    nv = X.nvar; A, B = X.A, X.B
    var = lambda i: {tuple(1 if t == i else 0 for t in range(nv)): 1}
    L = lambda i, j: X.L[(i, j)]
    neg = lambda p: {m: (-v) % PR for m, v in p.items()}
    M = [[{}, var(A[0]), var(A[1])], [var(B[0]), neg(L(A[1], B[1])), L(A[0], B[1])], [var(B[1]), L(A[1], B[0]), neg(L(A[0], B[0]))]]
    if kind == "quartic":
        G = padd(pmul(M[1][1], M[2][2]), pmul(M[1][2], M[2][1]), -1)
    else:
        Mp = [[random_poly(1, nv, rng) for _ in range(3)] for _ in range(3)]
        G = {}
        for perm in itertools.permutations(range(3)):
            for s in range(3):            # the factor taken from M' (linear term in t)
                t = {tuple([0] * nv): 1}
                for i in range(3):
                    e = Mp[i][perm[i]] if i == s else M[i][perm[i]]
                    if not e: t = {}; break
                    t = pmul(t, e)
                if t: G = padd(G, t, perm_sign(perm))
    return X, d, G


def main(seeds):
    for kind, k in (("quartic", 2), ("cubic", 3), ("cubic", 4)):
        for seed in seeds:
            X, d, G = tangent(kind, k, seed)
            Ps = monos(X.sigma - d, X.nvar)
            n1 = n2 = n12 = 0
            for P in Ps:
                PG = pmul({P: 1}, G)
                a, b = X.P1.phi(PG) % PR, X.P2.phi(PG) % PR
                n1 += a != 0; n2 += b != 0; n12 += (a - b) % PR != 0
            print(f"{kind} d={d} k={k} seed={seed}: {len(Ps)} P;  phi_1(PG) != 0 for {n1},  phi_2(PG) != 0 for {n2},"
                  f"  (phi_1 - phi_2)(PG) != 0 for {n12}   -> tau_prim proportional to pi1 - pi2: {n1 > 0 and n12 == 0}")


if __name__ == "__main__":
    main([int(s) for s in sys.argv[1:]] or [7, 11])
