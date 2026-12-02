"""Graded Hom(I, S/I)_0 for an ideal in n variables (mod p, flint), via syzygies in total degrees <= EMAX."""
import itertools, flint
from cg import p, pmul, padd
def setup(n, D):
    B = {d: [m for m in itertools.product(range(d + 1), repeat=n) if sum(m) == d] for d in range(D + 1)}
    IDX = {d: {m: i for i, m in enumerate(B[d])} for d in B}
    return B, IDX
def tomat(rows, ncols): return flint.nmod_mat(len(rows), ncols, [int(x) % p for r in rows for x in r], p)
def nullv(rows, ncols):
    X, k = tomat(rows, ncols).nullspace(); return [[int(X[i, j]) for i in range(ncols)] for j in range(k)]
def basis(rows, ncols):
    if not rows: return []
    Rr, rk = tomat(rows, ncols).rref(); return [[int(Rr[i, j]) for j in range(ncols)] for i in range(rk)]
def mulmat(P, d, B, IDX):      # columns: monomials of degree d -> product in degree d+deg P ; returns list of columns
    e0 = sum(next(iter(P)))
    cols = []
    for m in B[d]:
        v = [0] * len(B[d + e0])
        for e, c in P.items():
            k = IDX[d + e0][tuple(a + b for a, b in zip(e, m))]; v[k] = (v[k] + c) % p
        cols.append(v)
    return cols
def ideal_space(gens, d, B, IDX):
    rows = []
    for g in gens:
        dg = sum(next(iter(g)))
        if dg <= d: rows += mulmat(g, d - dg, B, IDX)
    return basis(rows, len(B[d]))
def hom(gens, n, EMAX):
    B, IDX = setup(n, EMAX)
    degs = [sum(next(iter(g))) for g in gens]
    I = {d: ideal_space(gens, d, B, IDX) for d in range(1, EMAX + 1)}
    offs = [0]
    for d in degs: offs.append(offs[-1] + len(B[d]))
    nU = offs[-1]
    cons = []
    for e in range(min(degs) + 1, EMAX + 1):
        blocks = [(i, d) for i, d in enumerate(degs) if d <= e]
        cols = []
        for i, d in blocks: cols += mulmat(gens[i], e - d, B, IDX)
        syz = nullv([list(r) for r in zip(*cols)], len(cols))      # Σ a_i g_i = 0
        if not syz: continue
        annI = nullv(I[e], len(B[e])) if I[e] else [[int(k == j) for k in range(len(B[e]))] for j in range(len(B[e]))]
        bo = [0]
        for i, d in blocks: bo.append(bo[-1] + len(B[e - d]))
        for a in syz:
            # constraint: λ(Σ a_i h_i) = 0 for λ in annI
            for lam in annI:
                row = [0] * nU
                for k, (i, d) in enumerate(blocks):
                    ai = {B[e - d][j]: a[bo[k] + j] for j in range(len(B[e - d])) if a[bo[k] + j]}
                    if not ai: continue
                    # coefficient of h_i monomial m:  λ(a_i * m)
                    for jm, m in enumerate(B[d]):
                        val = 0
                        for ea, ca in ai.items():
                            val += ca * lam[IDX[e][tuple(x + y for x, y in zip(ea, m))]]
                        row[offs[i] + jm] = (row[offs[i] + jm] + val) % p
                cons.append(row)
    sols = nullv(cons, nU) if cons else [[int(k == j) for k in range(nU)] for j in range(nU)]
    triv = sum(len(I[d]) for d in degs)
    return sols, offs, degs, B, IDX, triv
