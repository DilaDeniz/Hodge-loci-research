"""Cubic eightfolds with a hyperplane section that is a sum of two determinants:
   f = x9 * Q(x0..x9) + det A(x0..x8) + det B(x0..x8),   A, B 3x3 matrices of linear forms on the hyperplane P^8 = {x9 = 0}.
Exact mod p.  Checks:
 (1) I = (x9, Q, I_A, I_B) has Hilbert function (1,9,26,26,9,1) and contains J(f);
 (2) the tangent space of the family is I_3, of codimension 26;
 (3) T = {x9 = 0, rank [A;B] <= 2}: codim (I_T(5) + J_5) = 1, with annihilator the socle functional of S/I;
 (4) rank of S_3 x S_2 -> C (= codim of the tangent space of the Hodge locus) = 26;
 (5) W_A and W_B (Segre fourfolds in P^8) meet in 36 points, the nodes of the hyperplane section.
MODE = segre:  f = x9 Q + tr(L adj M)  (contains the Segre fourfold S = {x9 = 0, rank M <= 1} and T_0 = {rank [M;L] <= 2});
       then phi_S and phi_T0 are compared.
usage: python3 dd8.py SEED [segre]"""
import sys, itertools, time
import numpy as np, flint
p = 1000003
N = 10
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
mode = sys.argv[2] if len(sys.argv) > 2 else "generic"
rng = np.random.default_rng(seed)
def mons(D, n=N):
    if n == 1: return [(D,)]
    return [(e,) + r for e in range(D, -1, -1) for r in mons(D - e, n - 1)]
B = {d: mons(d) for d in range(6)}
IDX = {d: {m: i for i, m in enumerate(B[d])} for d in B}
add = lambda a, b: tuple(x + y for x, y in zip(a, b))
U = lambda i: tuple(int(j == i) for j in range(N))
def pmul(a, b):
    out = {}
    for ea, ca in a.items():
        for eb, cb in b.items():
            e = add(ea, eb); out[e] = (out.get(e, 0) + ca * cb) % p
    return {e: c for e, c in out.items() if c}
def padd(a, b, s=1):
    out = dict(a)
    for e, c in b.items(): out[e] = (out.get(e, 0) + s * c) % p
    return {e: c for e, c in out.items() if c}
def deg(P): return sum(next(iter(P)))
def deriv(P, k): return {add(e, tuple(-int(j == k) for j in range(N))): c * e[k] % p for e, c in P.items() if e[k]}
def ideal_rows(gens, d):
    rows = []
    for g in gens:
        dg = deg(g)
        if dg > d: continue
        for m in B[d - dg]:
            v = np.zeros(len(B[d]), dtype=np.int64)
            for e, c in g.items(): v[IDX[d][add(e, m)]] += c
            rows.append(v % p)
    return rows
def mat(rows, ncols): return flint.nmod_mat(len(rows), ncols, [int(x) for r in rows for x in r], p)
def rk(rows, d): return mat(rows, len(B[d])).rank() if rows else 0
def nullvecs(rows, ncols):
    X, nul = mat(rows, ncols).nullspace()
    return [[int(X[i, j]) for i in range(ncols)] for j in range(nul)]
def randlin(nv=9): return {U(i): int(rng.integers(1, p)) for i in range(nv)}
def det3(M):
    out = {}
    for perm, sgn in (((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((0, 2, 1), -1), ((1, 0, 2), -1), ((2, 1, 0), -1)):
        out = padd(out, pmul(pmul(M[0][perm[0]], M[1][perm[1]]), M[2][perm[2]]), sgn)
    return out
def minors2(M):
    return [padd(pmul(M[i1][j1], M[i2][j2]), pmul(M[i1][j2], M[i2][j1]), -1)
            for i1, i2 in itertools.combinations(range(3), 2) for j1, j2 in itertools.combinations(range(3), 2)]
t0 = time.time()
x9 = {U(9): 1}
Q = {m: int(rng.integers(1, p)) for m in B[2]}
A = [[randlin() for _ in range(3)] for _ in range(3)]
Bm = [[randlin() for _ in range(3)] for _ in range(3)]
if mode == "generic":
    G = padd(det3(A), det3(Bm)); IA, IB = minors2(A), minors2(Bm)
else:
    G = {}
    for i in range(3): G = padd(G, det3([Bm[i] if r == i else A[r] for r in range(3)]))     # tr(L adj M), M = A, L = B
f = padd(pmul(x9, Q), G)
df = [deriv(f, k) for k in range(N)]
NN = A + Bm
IT = [x9] + [det3([NN[i] for i in rows]) for rows in itertools.combinations(range(6), 3)]
J5 = ideal_rows(df, 5)
nsT = nullvecs(ideal_rows(IT, 5) + J5, len(B[5]))
print(f"mode {mode}: codim (I_T(5) + J_5) = {len(nsT)}   ({time.time()-t0:.0f}s)")
phiT = nsT[0]
def pairing(ph, d1, d2): return [[ph[IDX[5][add(m1, m2)]] for m2 in B[d2]] for m1 in B[d1]]
r32 = mat(pairing(phiT, 3, 2), len(B[2])).rank(); r41 = mat(pairing(phiT, 4, 1), len(B[1])).rank()
print(f"   rank S_3 x S_2 -> C: {r32}  (codim of T NL([T]));   rank S_4 x S_1 -> C: {r41}")
if mode == "generic":
    I = [x9, Q] + IA + IB
    hf = [len(B[d]) - rk(ideal_rows(I, d), d) for d in range(1, 6)]
    print(f"(1) Hilbert function of S/(x9, Q, I_A, I_B) in degrees 1..5: {hf};  J_2 in I_2: {rk(ideal_rows(I, 2) + ideal_rows(df, 2), 2) == rk(ideal_rows(I, 2), 2)}")
    r3 = rk(ideal_rows(I, 3), 3)
    print(f"(2) dim I_3 = {r3}: codimension of the family = {len(B[3]) - r3}")
    nsI = nullvecs(ideal_rows(I, 5), len(B[5]))
    i0 = next(i for i, x in enumerate(nsI[0]) if x); c = phiT[i0] * pow(nsI[0][i0], p - 2, p) % p
    print(f"(3) codim I_5 = {len(nsI)};  phi_T is the socle functional of S/I: {all((c * a - b) % p == 0 for a, b in zip(nsI[0], phiT))}")
    kerT = nullvecs([list(r) for r in zip(*pairing(phiT, 3, 2))], len(B[3]))
    print(f"(4) T_X NL([T]) = I_3: {rk(kerT, 3) == r3 and rk(kerT + ideal_rows(I, 3), 3) == r3}")
    # (5) W_A cap W_B in P^8: Hilbert function of C[x0..x8]/(I_A + I_B) stabilises at the number of points
    hfp = [len(B[d]) - rk(ideal_rows([x9] + IA + IB, d), d) for d in range(1, 6)]
    print(f"(5) Hilbert function of C[x0..x8]/(I_A + I_B): {hfp}  (stabilises at 36 = number of nodes of the hyperplane section)")
else:
    IS = [x9] + minors2(A)
    nsS = nullvecs(ideal_rows(IS, 5) + J5, len(B[5]))
    print(f"(S) f in I_S: {rk(ideal_rows(IS, 3) + ideal_rows([f], 3), 3) == rk(ideal_rows(IS, 3), 3)};  codim (I_S(5) + J_5) = {len(nsS)}")
    i0 = next(i for i, x in enumerate(nsS[0]) if x); c = phiT[i0] * pow(nsS[0][i0], p - 2, p) % p
    print(f"    phi_T0 proportional to phi_S: {all((c * a - b) % p == 0 for a, b in zip(nsS[0], phiT))}")
    print(f"    codim (I_S + J)_3 = {len(B[3]) - rk(ideal_rows(IS, 3) + ideal_rows(df, 3), 3)}")
print(f"total {time.time()-t0:.0f}s")
