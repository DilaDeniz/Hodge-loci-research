"""Polar cubics of a 4x4 determinant:  f = tr(C adj M(x)),  M a 4x4 matrix of linear forms on P^7, C a constant matrix.
X contains T20 = {rank M <= 2} (degree 20).  Checks (exact mod p, cg.py):
 X smooth;  codim (I_T20(4) + J_4) = 1;  the Gorenstein algebra of [T20] has Hilbert function (1,7,12,7,1), the one of
 type LP (cubics l q + Pf, i.e. cubics containing a quintic del Pezzo threefold);  the linear form in the ideal is tr(C^{-1} M)
 up to scale (for C = 1: the trace).
usage: python3 polar_check.py SEED"""
import sys, itertools, time
import numpy as np
from cg import *
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
rng = np.random.default_rng(seed)
def randlin(): return {U(i): int(rng.integers(1, p)) for i in range(N)}
def detn(M):
    if len(M) == 1: return M[0][0]
    out = {}
    for j in range(len(M)):
        out = padd(out, pmul(M[0][j], detn([r[:j] + r[j + 1:] for r in M[1:]])), (-1) ** j)
    return out
t0 = time.time()
M = [[randlin() for _ in range(4)] for _ in range(4)]
f = {}
minors3 = []
for i in range(4):
    for j in range(4):
        mn = detn([[M[r][c] for c in range(4) if c != j] for r in range(4) if r != i])
        minors3.append(mn)
        if i == j: f = padd(f, mn)                 # C = identity: f = sum of the principal 3x3 minors = e_3(M)
C = Cubic(f)
print(f"X = V(tr adj M) is smooth  ({time.time()-t0:.0f}s)")
ns = nullvecs(ideal_rows(minors3, 4) + C.J4, len(B[4]))
print(f"codim (I_T20(4) + J_4) = {len(ns)}")
ph = ns[0]
def pairing(d1, d2): return [[ph[IDX[4][add(m1, m2)]] for m2 in B[d2]] for m1 in B[d1]]
r31 = mat(pairing(3, 1), len(B[1])).rank(); r22 = mat(pairing(2, 2), len(B[2])).rank()
print(f"Hilbert function of the Gorenstein algebra of [T20]: (1, {r31}, {r22}, {r31}, 1)   (type LP: (1, 7, 12, 7, 1))")
ker1 = nullvecs(pairing(3, 1), len(B[1]))          # linear forms l with phi(l S_3) = 0
tr = {}
for i in range(4): tr = padd(tr, M[i][i])
v = [tr.get(m, 0) for m in B[1]]              # coordinates in the monomial order of B[1]
print(f"linear forms in the ideal: {len(ker1)};  it is tr M up to scale: {len(ker1) == 1 and mat([ker1[0], v], N).rank() == 1}")
print(f"total {time.time()-t0:.0f}s")
