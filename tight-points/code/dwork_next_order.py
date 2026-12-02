#!/usr/bin/env python3
"""
Next step of the Dwork test.  At y = prod x_i the quadrics Q_P(y+g) = 2 B_P(y,g) + Q_P(g).
L_y = {P-combinations c with B_c(y, .) = 0 on T}, K_y = {g in T : B_P(y,g) = 0 for all P}.
If Q_c(k) = 0 for all c in L_y and k in K_y, the quadric cone V(Q) ∩ T has a component of dimension
dim K_y through y (smooth to this order): the pencil then sits inside a larger family, not a component.
If Q_c does not vanish on K_y, V(Q) is cut down further near y.
"""
import sys, random, itertools
from flint import nmod_mat
sys.path.insert(0, __file__.rsplit('/', 1)[0])
P = 32003
rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
inv18 = pow(18, P - 2, P)
def monos(n, t):
    out = []
    for c in itertools.combinations_with_replacement(range(n), t):
        e = [0] * n
        for i in c: e[i] += 1
        out.append(tuple(e))
    return out
S6 = monos(6, 6); n6 = len(S6)
def kernel_basis(A):
    X, nul = A.nullspace()
    return nmod_mat(A.ncols(), nul, [int(X[i, j]) for i in range(A.ncols()) for j in range(nul)], P), nul

def run(phi, label, ntest=3):
    phi1 = lambda g: phi.get(g, 0) if max(g) <= 4 else 0
    def psi2(b):
        big = [k for k in range(6) if b[k] >= 6]
        if len(big) != 1 or b[big[0]] > 10: return 0
        k = big[0]
        g = tuple(b[i] - (6 if i == k else 0) for i in range(6))
        return (b[k] - 5) * inv18 % P * phi1(g) % P
    C = nmod_mat(n6, n6, [phi1(tuple(a + b for a, b in zip(m1, m2))) for m1 in S6 for m2 in S6], P)
    Tb, nT = kernel_basis(C)
    Hy = nmod_mat(n6, n6, [psi2(tuple(a + b + 1 for a, b in zip(m1, m2))) for m1 in S6 for m2 in S6], P)
    M = Tb.transpose() * Hy * Tb                 # rows c (P-coords), cols g (T-coords)
    Kc, nK = kernel_basis(M)                     # K_y in T-coordinates
    Lc, nL = kernel_basis(M.transpose())         # L_y in P-coordinates
    print(f"[{label}] dim T = {nT}, dim K_y = {nK}, dim L_y = {nL}")
    # list of degree-12 monomials for k^2
    for trial in range(ntest):
        kc = Kc * nmod_mat(nK, 1, [rng.randrange(P) for _ in range(nK)], P)
        kv = Tb * kc                              # polynomial coefficients on S6
        kp = {S6[i]: int(kv[i, 0]) for i in range(n6) if int(kv[i, 0])}
        sq = {}
        items = list(kp.items())
        for a in range(len(items)):
            ma, ca = items[a]
            for b in range(a, len(items)):
                mb, cb = items[b]
                key = tuple(x + z for x, z in zip(ma, mb))
                sq[key] = (sq.get(key, 0) + (1 if a == b else 2) * ca * cb) % P
        sq = [(k, v) for k, v in sq.items() if v]
        q = []
        for mu in S6:
            acc = 0
            for kap, val in sq:
                w = psi2(tuple(x + z for x, z in zip(mu, kap)))
                if w: acc = (acc + val * w) % P
            q.append(acc)
        qv = nmod_mat(1, n6, q, P) * Tb          # (Q_P(k))_P in P-coordinates
        res = qv * Lc
        nz = sum(1 for x in res.entries() if int(x))
        print(f"   trial {trial}: Q_c(k) on L_y: {nz} nonzero of {nL}")
    return nT, nK, nL

u, v, u2, v2 = [rng.randrange(1, P) for _ in range(4)]
b1, b2 = (0, 0, 2, 3, 3, 4), (4, 4, 0, 1, 1, 2)
c1, c2 = (4, 4, 2, 1, 1, 0), (0, 0, 4, 3, 3, 2)
run({b1: u, b2: v, c1: u2, c2: v2}, "class + Galois conjugate")
