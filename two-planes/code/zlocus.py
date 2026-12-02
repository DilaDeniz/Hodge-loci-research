"""For a threefold Z ⊂ P^7 (ideal generated in degrees <= 3, syzygy module generated in total degree 3) and a random
cubic sixfold X ⊃ Z, compute exactly mod p:
  h_Z(2..4), H^0(N_Z) = Hom(I_Z, S/I_Z)_0, codim T_X L_Z  (L_Z = {X' ⊃ some deformation of Z}),
  codim(I_Z(4) + J_4)  (=1 -> the AG functional φ_Z of [Z] is determined), codim T_X NL([Z]), and T L_Z ⊂ T NL.
usage: python3 zlocus.py NAME SEED   with NAME in {scroll122, scroll113, flag, v5, p1p1p1}"""
import numpy as np, itertools, sys
p = 2147483647; inv = lambda a: pow(int(a) % p, p - 2, p)
name = sys.argv[1]; seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
rng = np.random.default_rng(seed); N = 8
def mons(D): return [m for m in itertools.product(range(D + 1), repeat=N) if sum(m) == D]
B = {d: mons(d) for d in range(5)}; IDX = {d: {m: i for i, m in enumerate(B[d])} for d in B}
add = lambda a, b: tuple(x + y for x, y in zip(a, b)); U = lambda i: tuple(int(j == i) for j in range(N))
deg = lambda P: sum(next(iter(P)))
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
def vec(P, d):
    v = np.zeros(len(B[d]), dtype=object)
    for e, c in P.items(): v[IDX[d][e]] = (v[IDX[d][e]] + c) % p
    return v
def rref(A):
    A = np.array(A, dtype=object) % p; r = 0; piv = []
    for c in range(A.shape[1]):
        nz = [i for i in range(r, A.shape[0]) if A[i, c]]
        if not nz: continue
        pr = nz[0]
        if pr != r: A[[r, pr]] = A[[pr, r]]
        A[r] = (A[r] * inv(A[r, c])) % p
        col = A[:, c].copy(); col[r] = 0
        for i in np.nonzero(col)[0]: A[i] = (A[i] - col[i] * A[r]) % p
        piv.append(c); r += 1
        if r == A.shape[0]: break
    return A[:r], piv
def rank(A): return len(rref(A)[1]) if len(A) else 0
def nullspace(A):
    R, piv = rref(A); n = A.shape[1]; free = [c for c in range(n) if c not in piv]; out = []
    for fc in free:
        v = np.zeros(n, dtype=object); v[fc] = 1
        for r, c in enumerate(piv): v[c] = (-R[r, fc]) % p
        out.append(v)
    return np.array(out, dtype=object)
X = lambda i: {U(i): 1}
def minors2(M):
    out = []
    for (j1, j2) in itertools.combinations(range(len(M[0])), 2):
        out.append(padd(pmul(M[0][j1], M[1][j2]), pmul(M[0][j2], M[1][j1]), -1))
    return out
neg = lambda P: {e: (-c) % p for e, c in P.items()}
if name.startswith("scroll"):
    a = [int(ch) for ch in name[6:]]; cols = [[], []]; k = 0
    for ai in a:
        for j in range(ai): cols[0].append(X(k + j)); cols[1].append(X(k + j + 1))
        k += ai + 1
    gens = minors2(cols)
elif name == "flag":
    M = [[X(0), X(2), X(3)], [X(4), X(1), X(5)], [X(6), X(7), padd(neg(X(0)), X(1), -1)]]
    gens = []
    for (i1, i2) in itertools.combinations(range(3), 2):
        gens += minors2([[M[i1][j] for j in range(3)], [M[i2][j] for j in range(3)]])
elif name == "p1p1p1":       # Segre P1xP1xP1 ⊂ P^7: x_{abc}, index 4a+2b+c ; 2x2 minors of all flattenings
    idx = lambda a, b, c: 4 * a + 2 * b + c
    gens = []
    for perm in [(0, 1, 2), (1, 0, 2), (2, 0, 1)]:
        rows = []
        for s in range(2):
            row = []
            for t in itertools.product(range(2), repeat=2):
                abc = [0, 0, 0]; abc[perm[0]] = s; abc[perm[1]] = t[0]; abc[perm[2]] = t[1]
                row.append(X(idx(*abc)))
            rows.append(row)
        gens += minors2(rows)
    # remove dependent ones later by rank
elif name == "v5":            # G(2,5) ∩ P^6 ⊂ {x7 = 0}: 4x4 Pfaffians of a generic 5x5 skew matrix of linear forms in x0..x6
    Lm = [[None] * 5 for _ in range(5)]
    for i in range(5):
        Lm[i][i] = {}
        for j in range(i + 1, 5):
            Lm[i][j] = {U(k): int(rng.integers(1, p)) for k in range(7)}; Lm[j][i] = neg(Lm[i][j])
    def pf4(r):
        a, b, c, d = r
        return padd(padd(pmul(Lm[a][b], Lm[c][d]), pmul(Lm[a][c], Lm[b][d]), -1), pmul(Lm[a][d], Lm[b][c]))
    gens = [X(7)] + [pf4([j for j in range(5) if j != i]) for i in range(5)]
else:
    raise SystemExit("unknown")
# ---- ideal in degrees 2,3,4
def ideal_deg(d):
    rows = [vec(pmul(g, {m: 1}), d) for g in gens if deg(g) <= d for m in B[d - deg(g)]]
    return np.array(rows, dtype=object)
I = {d: ideal_deg(d) for d in (2, 3, 4)}
R3, piv3 = rref(I[3]); dimI = {2: rank(I[2]), 3: len(piv3), 4: rank(I[4])}
print(f"[{name}, seed {seed}] Hilbert function h(2), h(3), h(4) =", [len(B[d]) - dimI[d] for d in (2, 3, 4)])
def nf3(v):
    v = v % p
    for r, c in enumerate(piv3):
        if v[c]: v = (v - v[c] * R3[r]) % p
    return v
# syzygies in total degree 3: Σ a_i g_i = 0 with a_i ∈ S_{3 - deg g_i}
blocks = [(i, B[3 - deg(g)]) for i, g in enumerate(gens)]
syz_map = np.array([vec(pmul(gens[i], {m: 1}), 3) for i, bl in blocks for m in bl], dtype=object).T
syz = nullspace(syz_map)
offs = np.cumsum([0] + [len(bl) for _, bl in blocks])
print("   syzygies in degree 3:", len(syz))
# unknowns h_i ∈ S_{deg g_i}; constraint: Σ a_i h_i ∈ I_3 for every syzygy
cols = []
for i, g in enumerate(gens):
    for m in B[deg(g)]:
        block = []
        for s in syz:
            ai = {blocks[i][1][k]: int(s[offs[i] + k]) for k in range(len(blocks[i][1])) if s[offs[i] + k]}
            block.append(nf3(vec(pmul(ai, {m: 1}), 3)) if ai else np.zeros(len(B[3]), dtype=object))
        cols.append(np.concatenate(block))
C = np.array(cols, dtype=object).T
sols = nullspace(C)
hoffs = np.cumsum([0] + [len(B[deg(g)]) for g in gens])
triv = sum(rank(ideal_deg(deg(g))) for g in gens)
# trivial homs: h_i ∈ I_{deg g_i}
print(f"   dim Hom(I,S/I)_0 = H^0(N_Z) = {len(sols) - triv}")
# random cubic containing Z
cs = [{m: int(rng.integers(1, p)) for m in B[3 - deg(g)]} for g in gens]
f = {}
for ci, g in zip(cs, gens): f = padd(f, pmul(ci, g))
T_L = [I[3][k] for k in range(len(I[3]))]
for s in sols:
    A = {}
    for i, g in enumerate(gens):
        hi = {B[deg(g)][k]: int(s[hoffs[i] + k]) for k in range(len(B[deg(g)])) if s[hoffs[i] + k]}
        if hi: A = padd(A, pmul(cs[i], hi))
    T_L.append(vec(A, 3))
TL = rank(np.array(T_L, dtype=object))
print(f"   codim T_X L_Z = {len(B[3]) - TL}")
df = [{add(e, tuple(-int(j == k) for j in range(N))): c * e[k] % p for e, c in f.items() if e[k]} for k in range(N)]
J4 = [vec(pmul(d, {m: 1}), 4) for d in df for m in B[2]]
AG4, pivAG = rref(np.vstack([I[4], np.array(J4, dtype=object)]))
codimAG = len(B[4]) - len(pivAG)
print(f"   codim(I_Z(4) + J_4) = {codimAG}")
if codimAG == 1:
    free = [c for c in range(len(B[4])) if c not in pivAG][0]
    phi = np.zeros(len(B[4]), dtype=object); phi[free] = 1
    for r, c in enumerate(pivAG): phi[c] = (-AG4[r, free]) % p
    T = np.array([[phi[IDX[4][add(U(m), a)]] for a in B[3]] for m in range(N)], dtype=object)
    print(f"   codim T_X NL([Z]) = {rank(T)}   (h^(4,2) = 8)")
    viol = ((np.array(T_L, dtype=object) @ T.T) % p).any()
    print("   T_X L_Z ⊂ T_X NL([Z]):", "yes" if not viol else "NO")
