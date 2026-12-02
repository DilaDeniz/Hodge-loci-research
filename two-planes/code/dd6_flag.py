"""The flag locus L_W inside the closure of the two-determinant family (cubic sixfolds), exact mod p.
X_W = V(tr(L adj M)) = lim_{t->0} [det(M + tL) - det M]/t  contains the flag threefold W = {rank M <= 1}
and the determinantal scroll T_0 = {rank [M;L] <= 2}.  Checks:
 (1) X_W smooth;  (2) codim (I_W(4)+J_4) = 1 = codim (I_T0(4)+J_4) and the two period functionals are proportional;
 (3) ranks 8 and 18;  (4) the limit ideal: I_W + (mixed minors of (M,L)) has Hilbert function (1,8,18,8,1) and equals the
     Gorenstein ideal of [W].
usage: python3 dd6_flag.py SEED"""
import sys, itertools, time
import numpy as np
from cg import *
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
rng = np.random.default_rng(seed)
def randlin(): return {U(i): int(rng.integers(1, p)) for i in range(N)}
def det3(M):
    out = {}
    for perm, sgn in ((( 0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((0, 2, 1), -1), ((1, 0, 2), -1), ((2, 1, 0), -1)):
        out = padd(out, pmul(pmul(M[0][perm[0]], M[1][perm[1]]), M[2][perm[2]]), sgn)
    return out
def minors2(M):
    return [padd(pmul(M[i1][j1], M[i2][j2]), pmul(M[i1][j2], M[i2][j1]), -1)
            for i1, i2 in itertools.combinations(range(3), 2) for j1, j2 in itertools.combinations(range(3), 2)]
def mixed2(M, L):
    """d/dt of the 2x2 minors of M + tL"""
    out = []
    for i1, i2 in itertools.combinations(range(3), 2):
        for j1, j2 in itertools.combinations(range(3), 2):
            g = padd(pmul(M[i1][j1], L[i2][j2]), pmul(L[i1][j1], M[i2][j2]))
            g = padd(g, padd(pmul(M[i1][j2], L[i2][j1]), pmul(L[i1][j2], M[i2][j1])), -1)
            out.append(g)
    return out
def rk(rows, d): return mat(rows, len(B[d])).rank() if rows else 0
t0 = time.time()
M = [[randlin() for _ in range(3)] for _ in range(3)]
L = [[randlin() for _ in range(3)] for _ in range(3)]
f = {}
for i in range(3):
    f = padd(f, det3([L[i] if r == i else M[r] for r in range(3)]))
C = Cubic(f)
print(f"(1) X_W = V(tr(L adj M)) is smooth  ({time.time()-t0:.0f}s)")
IW = minors2(M)
print(f"    f in I_W(3): {rk(ideal_rows(IW, 3) + ideal_rows([f], 3), 3) == rk(ideal_rows(IW, 3), 3)};  codim (I_W + J)_3 = {len(B[3]) - rk(ideal_rows(IW, 3) + ideal_rows(C.df, 3), 3)}")
NN = M + L
IT = [det3([NN[i] for i in rows]) for rows in itertools.combinations(range(6), 3)]
nsW = nullvecs(ideal_rows(IW, 4) + C.J4, len(B[4])); nsT = nullvecs(ideal_rows(IT, 4) + C.J4, len(B[4]))
print(f"(2) codim (I_W(4)+J_4) = {len(nsW)};  codim (I_T0(4)+J_4) = {len(nsT)}")
phiW, phiT = nsW[0], nsT[0]
i0 = next(i for i, x in enumerate(phiW) if x); c = phiT[i0] * pow(phiW[i0], p - 2, p) % p
print(f"    phi_T0 proportional to phi_W: {all((c * a - b) % p == 0 for a, b in zip(phiW, phiT))}")
def pairing(ph, d1, d2): return [[ph[IDX[4][add(m1, m2)]] for m2 in B[d2]] for m1 in B[d1]]
print(f"(3) rank S_3 x S_1: {mat(pairing(phiW, 3, 1), len(B[1])).rank()};  rank S_2 x S_2: {mat(pairing(phiW, 2, 2), len(B[2])).rank()}")
Ilim = IW + mixed2(M, L)
hf = [len(B[d]) - rk(ideal_rows(Ilim, d), d) for d in range(1, 6)]
print(f"(4) limit ideal I_W + (mixed minors): Hilbert function {hf};  contains J_2: {rk(ideal_rows(Ilim, 2) + ideal_rows(C.df, 2), 2) == rk(ideal_rows(Ilim, 2), 2)}")
ns = nullvecs(ideal_rows(Ilim, 4), len(B[4]))
if len(ns) == 1:
    i0 = next(i for i, x in enumerate(phiW) if x); c = ns[0][i0] * pow(phiW[i0], p - 2, p) % p
    print(f"    its socle functional is phi_W: {all((c * a - b) % p == 0 for a, b in zip(phiW, ns[0]))}")
print(f"total {time.time()-t0:.0f}s")
