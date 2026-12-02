"""First-order test: can the union Z0 = W ∪_S T (W = flag threefold, S = cubic scroll surface = π1^{-1}(line) ⊂ W,
T = X ∩ <S> cubic threefold) fill the codim-8 Hodge locus N_W = NL([W])?
Computes (mod p, subspace arithmetic) Hom(I_Z, S/I_Z)_0 with syzygy constraints up to total degree EMAX, the tangent
space T_X L_Z = I_Z(3) + {h(f)}, and compares with T_X L_W (codim 9) and T_X NL([W]) (codim 8).
usage: python3 glue_locus.py MODE SEED EMAX     MODE in {W, glue, generic4, scroll}"""
import numpy as np, itertools, sys
p = 1000003
N = 8; EMAX = 5
def mons(D): return [m for m in itertools.product(range(D + 1), repeat=N) if sum(m) == D]
B = {d: mons(d) for d in range(EMAX + 1)}; IDX = {d: {m: i for i, m in enumerate(B[d])} for d in B}
add = lambda a, b: tuple(x + y for x, y in zip(a, b))
def inv(a): return pow(int(a) % p, p - 2, p)
def rref(A):
    A = np.array(A, dtype=np.int64) % p; r = 0; piv = []
    rows, cols = A.shape
    for c in range(cols):
        if r == rows: break
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0: continue
        pr = r + nz[0]
        if pr != r: A[[r, pr]] = A[[pr, r]]
        A[r] = (A[r] * inv(A[r, c])) % p
        col = A[:, c].copy(); col[r] = 0; nzr = np.nonzero(col)[0]
        if len(nzr): A[nzr] = (A[nzr] - (col[nzr, None] * A[r][None, :]) % p) % p
        piv.append(c); r += 1
    return A[:r], piv
def rank(A): return 0 if len(A) == 0 else len(rref(A)[1])
def nullspace(A):
    R, piv = rref(A); n = A.shape[1]; free = [c for c in range(n) if c not in piv]
    out = np.zeros((len(free), n), dtype=np.int64)
    for k, fc in enumerate(free):
        out[k, fc] = 1
        for r, c in enumerate(piv): out[k, c] = (-R[r, fc]) % p
    return out
def mulmat(P, d):   # matrix of multiplication by polynomial P (vector in S_e) : S_d -> S_{d+e}
    e = sum(next(iter(P)))
    M = np.zeros((len(B[d + e]), len(B[d])), dtype=np.int64)
    for j, m in enumerate(B[d]):
        for ex, c in P.items(): M[IDX[d + e][add(ex, m)], j] = (M[IDX[d + e][add(ex, m)], j] + c) % p
    return M
def todict(v, d): return {B[d][i]: int(v[i]) for i in np.nonzero(v)[0]}
def span_mult(V, d, e):  # V: rows = basis of a subspace of S_d ; returns spanning rows of S_e·V in S_{d+e}
    rows = []
    for v in V:
        P = todict(v, d)
        Mx = mulmat(P, e)
        rows.append(Mx.T)
    return np.vstack(rows) if rows else np.zeros((0, len(B[d + e])), dtype=np.int64)
def basis(V): return rref(V)[0] if len(V) else V
def intersect(V1, V2):
    if len(V1) == 0 or len(V2) == 0: return np.zeros((0, V1.shape[1] if len(V1) else V2.shape[1]), dtype=np.int64)
    K = nullspace(np.vstack([V1, (-V2) % p]).T)
    return basis((K[:, :len(V1)] @ V1) % p) if len(K) else np.zeros((0, V1.shape[1]), dtype=np.int64)
U = lambda i: tuple(int(j == i) for j in range(N))
X = lambda i: {U(i): 1}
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
    v = np.zeros(len(B[d]), dtype=np.int64)
    for e, c in P.items(): v[IDX[d][e]] = (v[IDX[d][e]] + c) % p
    return v
neg = lambda P: {e: (-c) % p for e, c in P.items()}
def minors2(rows):
    return [padd(pmul(rows[0][j1], rows[1][j2]), pmul(rows[0][j2], rows[1][j1]), -1) for j1, j2 in itertools.combinations(range(len(rows[0])), 2)]
