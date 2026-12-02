"""Cubic sixfolds that are sums of two determinants:  f = det A(x) + det B(x),  A, B 3x3 matrices of linear forms on P^7.
Exact mod p (cg.py).  Checks:
 (1) X smooth;  (2) dim of the family = rank of I_A(3) + I_B(3) = 112  (codimension 8);
 (3) S/(I_A + I_B) has Hilbert function (1,8,18,8,1) and contains J;
 (4) T = {rank [A;B] <= 2}: codim (I_T(4) + J_4) = 1 and its annihilator is the socle functional of S/(I_A+I_B);
 (5) T_X NL([T]) = (I_A + I_B)_3  (codimension 8);  rank of the pairing R_2 x R_2 is 18.
usage: python3 dd6.py SEED"""
import sys, itertools, time
import numpy as np
import cg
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
    g = []
    for i1, i2 in itertools.combinations(range(len(M)), 2):
        for j1, j2 in itertools.combinations(range(len(M[0])), 2):
            g.append(padd(pmul(M[i1][j1], M[i2][j2]), pmul(M[i1][j2], M[i2][j1]), -1))
    return g
def minors3(M):
    return [det3([M[i] for i in rows]) for rows in itertools.combinations(range(len(M)), 3)]
def rk(rows, d): return mat(rows, len(B[d])).rank() if rows else 0
t0 = time.time()
A = [[randlin() for _ in range(3)] for _ in range(3)]
Bm = [[randlin() for _ in range(3)] for _ in range(3)]
f = padd(det3(A), det3(Bm))
C = Cubic(f)
print(f"(1) X = V(det A + det B) is smooth: dim R_8 = 1, dim R_9 = {C.dimR9}   ({time.time()-t0:.0f}s)")
IA, IB = minors2(A), minors2(Bm)
r3 = rk(ideal_rows(IA + IB, 3), 3)
print(f"(2) dim I_A(3) = {rk(ideal_rows(IA, 3), 3)}, dim I_B(3) = {rk(ideal_rows(IB, 3), 3)}, dim (I_A(3) + I_B(3)) = {r3}  -> codimension of the family: {len(B[3]) - r3}")
hf = [len(B[d]) - rk(ideal_rows(IA + IB, d), d) for d in range(1, 6)]
print(f"(3) Hilbert function of S/(I_A+I_B) in degrees 1..5: {hf}")
J2 = ideal_rows(C.df, 2)
print(f"    J_2 in (I_A+I_B)_2: {rk(ideal_rows(IA + IB, 2) + J2, 2) == rk(ideal_rows(IA + IB, 2), 2)};  dim J_2 = {rk(J2, 2)}")
NN = [A[0], A[1], A[2], Bm[0], Bm[1], Bm[2]]
IT = minors3(NN)
print(f"    number of cubics through T: {rk(ideal_rows(IT, 3), 3)};  f in I_T(3): {rk(ideal_rows(IT, 3) + ideal_rows([f], 3), 3) == rk(ideal_rows(IT, 3), 3)}")
rowsT = ideal_rows(IT, 4) + C.J4
nsT = nullvecs(rowsT, len(B[4]))
nsAB = nullvecs(ideal_rows(IA + IB, 4), len(B[4]))
print(f"(4) codim (I_T(4) + J_4) = {len(nsT)};  codim (I_A+I_B)_4 = {len(nsAB)}")
phiT, phiAB = nsT[0], nsAB[0]
i0 = next(i for i, x in enumerate(phiAB) if x)
c = phiT[i0] * pow(phiAB[i0], p - 2, p) % p
print(f"    phi_T proportional to the socle functional of S/(I_A+I_B): {all((c * a - b) % p == 0 for a, b in zip(phiAB, phiT))}")
# (5) tangent space of the Hodge locus and the pairing on quadrics
def pairing(ph, d1, d2):
    return [[ph[IDX[4][add(m1, m2)]] for m2 in B[d2]] for m1 in B[d1]]
rk31 = mat(pairing(phiT, 3, 1), len(B[1])).rank()
rk22 = mat(pairing(phiT, 2, 2), len(B[2])).rank()
print(f"(5) rank of S_3 x S_1 -> C: {rk31}  (codim of T NL);  rank of S_2 x S_2 -> C: {rk22}")
kerT = nullvecs([list(r) for r in zip(*pairing(phiT, 3, 1))], len(B[3]))   # {G in S_3 : phi(G S_1) = 0}
print(f"    T_X NL([T]) = (I_A+I_B)_3: {rk(kerT, 3) == r3 and rk(kerT + ideal_rows(IA + IB, 3), 3) == r3}")
# the transposed scroll T' = {rank [A | B] <= 2}
NT = [A[i] + Bm[i] for i in range(3)]
ITt = [det3([[NT[i][j] for j in cols] for i in range(3)]) for cols in itertools.combinations(range(6), 3)]
nsTt = nullvecs(ideal_rows(ITt, 4) + C.J4, len(B[4]))
print(f"(6) transposed scroll T': codim (I_T'(4)+J_4) = {len(nsTt)};  f in I_T'(3): {rk(ideal_rows(ITt, 3) + ideal_rows([f], 3), 3) == rk(ideal_rows(ITt, 3), 3)}")
if len(nsTt) == 1:
    bTT, bTt, btt = C.Bform(phiT, phiT), C.Bform(phiT, nsTt[0]), C.Bform(nsTt[0], nsTt[0])
    print(f"    R(T,T') = {ratrec(bTt * bTt % p * pow(bTT * btt % p, p - 2, p))}  (1 means [T']_prim = +-[T]_prim)")
print(f"total {time.time()-t0:.0f}s")
