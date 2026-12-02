"""Block rule, numerical check of dimensions (exact mod p):  f = sum_{i<=b} l_i q_i + sum_{j<=a} det A_j  in NV = 2a*2 + 2b variables.
Prints the Hilbert function of S/I, I = (l_i, q_i, I_{A_j}), in degrees 1..3 and checks J_2 in I_2.
Also: polar cubics of a 4x4 determinant, f = tr(C adj M(x)) in 8 variables: dimension of the family.
usage: python3 blocks_dims.py a b SEED   |   python3 blocks_dims.py polar SEED"""
import sys, itertools
import numpy as np, flint
p = 1000003
def setup(NV):
    global N, B, IDX
    N = NV
    def mons(D, n):
        if n == 1: return [(D,)]
        return [(e,) + r for e in range(D, -1, -1) for r in mons(D - e, n - 1)]
    B = {d: mons(d, N) for d in range(4)}; IDX = {d: {m: i for i, m in enumerate(B[d])} for d in B}
add = lambda a, b: tuple(x + y for x, y in zip(a, b))
def U(i): return tuple(int(j == i) for j in range(N))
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
            v = [0] * len(B[d])
            for e, c in g.items(): v[IDX[d][add(e, m)]] = (v[IDX[d][add(e, m)]] + c) % p
            rows.append(v)
    return rows
def rk(rows, d): return flint.nmod_mat(len(rows), len(B[d]), [x for r in rows for x in r], p).rank() if rows else 0
def detn(M):
    if len(M) == 1: return M[0][0]
    out = {}
    for j in range(len(M)):
        out = padd(out, pmul(M[0][j], detn([r[:j] + r[j + 1:] for r in M[1:]])), (-1) ** j)
    return out
def minors2(M):
    return [padd(pmul(M[i1][j1], M[i2][j2]), pmul(M[i1][j2], M[i2][j1]), -1)
            for i1, i2 in itertools.combinations(range(len(M)), 2) for j1, j2 in itertools.combinations(range(len(M[0])), 2)]
if sys.argv[1] == "polar":
    setup(8); rng = np.random.default_rng(int(sys.argv[2]))
    rl = lambda: {U(i): int(rng.integers(1, p)) for i in range(N)}
    M = [[rl() for _ in range(4)] for _ in range(4)]
    C = [[int(rng.integers(1, p)) for _ in range(4)] for _ in range(4)]
    def cof(i, j): return {e: c * (-1) ** (i + j) % p for e, c in detn([[M[r][c_] for c_ in range(4) if c_ != j] for r in range(4) if r != i]).items()}
    cofs = [[cof(i, j) for j in range(4)] for i in range(4)]
    f = {}
    for i in range(4):
        for j in range(4): f = padd(f, {e: c * C[i][j] % p for e, c in cofs[i][j].items()})
    # d f / d M_ij = sum_kl C_kl d cof_kl / d M_ij : compute by finite substitution M_ij -> M_ij + y (linear in each entry)
    def dM(i, j):
        out = {}
        for k in range(4):
            for l in range(4):
                if k == i or l == j: continue
                rows = [r for r in range(4) if r not in (k, i)]; cols = [c_ for c_ in range(4) if c_ not in (l, j)]
                m2 = padd(pmul(M[rows[0]][cols[0]], M[rows[1]][cols[1]]), pmul(M[rows[0]][cols[1]], M[rows[1]][cols[0]]), -1)
                # sign of M_ij in cof_kl: cofactor expansion of the 3x3 minor
                ri = [r for r in range(4) if r != k].index(i); cj = [c_ for c_ in range(4) if c_ != l].index(j)
                s = (-1) ** (k + l) * (-1) ** (ri + cj)
                out = padd(out, {e: c * C[k][l] * s % p for e, c in m2.items()})
        return out
    quads = [dM(i, j) for i in range(4) for j in range(4)]
    tang = ideal_rows([cofs[i][j] for i in range(4) for j in range(4)], 3) + ideal_rows(quads, 3)
    r = rk(tang, 3)
    # sanity: Euler-type identity  sum_ij M_ij dM(i,j) = 3 f
    chk = {}
    for i in range(4):
        for j in range(4): chk = padd(chk, pmul(M[i][j], quads[4 * i + j]))
    print("check sum M_ij df/dM_ij = 3f:", chk == {e: 3 * c % p for e, c in f.items()})
    df = [deriv(f, k) for k in range(N)]
    print(f"polar cubics tr(C adj M), M 4x4 on P^7: dim of tangent space of the family = {r}, codimension = {len(B[3]) - r};  number of cubics through T20 = {rk(ideal_rows([cofs[i][j] for i in range(4) for j in range(4)], 3), 3)}")
    print(f"   J_3 inside the tangent space: {rk(tang + ideal_rows(df, 3), 3) == r}")
else:
    a, b = int(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3]))
    setup(4 * a + 2 * b)
    rl = lambda: {U(i): int(rng.integers(1, p)) for i in range(N)}
    ls = [rl() for _ in range(b)]; qs = [{m: int(rng.integers(1, p)) for m in B[2]} for _ in range(b)]
    As = [[[rl() for _ in range(3)] for _ in range(3)] for _ in range(a)]
    f = {}
    for l, q in zip(ls, qs): f = padd(f, pmul(l, q))
    for A in As: f = padd(f, detn(A))
    I = ls + qs + [g for A in As for g in minors2(A)]
    hf = [len(B[d]) - rk(ideal_rows(I, d), d) for d in (1, 2, 3)]
    df = [deriv(f, k) for k in range(N)]
    print(f"a = {a}, b = {b}: {N} variables (cubic {N-2}-fold);  Hilbert function of S/I in degrees 1,2,3: {hf};  J_2 in I_2: {rk(ideal_rows(I, 2) + ideal_rows(df, 2), 2) == rk(ideal_rows(I, 2), 2)};  codim of the family = {hf[2]}")
