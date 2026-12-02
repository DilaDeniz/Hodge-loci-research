"""First-order test: can the union Z0 = W ∪_S T (W = flag threefold, S = cubic scroll surface = π1^{-1}(line) ⊂ W,
T = X ∩ <S> cubic threefold) fill the codim-8 Hodge locus N_W = NL([W])?
Computes (mod p, subspace arithmetic) Hom(I_Z, S/I_Z)_0 with syzygy constraints up to total degree EMAX, the tangent
space T_X L_Z = I_Z(3) + {h(f)}, and compares with T_X L_W (codim 9) and T_X NL([W]) (codim 8).
usage: python3 glue_locus.py MODE SEED EMAX     MODE in {W, glue, generic4, scroll}"""
import numpy as np, itertools, sys
p = 1000003
mode = sys.argv[1]; seed = int(sys.argv[2]); EMAX = int(sys.argv[3]) if len(sys.argv) > 3 else 5
rng = np.random.default_rng(seed); N = 8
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
# ---- W (flag) or scroll
if mode == "scroll":
    cols = [[X(0), X(2), X(3), X(5), X(6)], [X(1), X(3), X(4), X(6), X(7)]]
    qW = minors2(cols)
else:
    M = [[X(0), X(2), X(3)], [X(4), X(1), X(5)], [X(6), X(7), padd(neg(X(0)), X(1), -1)]]
    qW = []
    for i1, i2 in itertools.combinations(range(3), 2): qW += minors2([M[i1], M[i2]])
IW = {2: basis(np.array([vec(q, 2) for q in qW]))}
for d in range(3, EMAX + 1): IW[d] = basis(span_mult(IW[d - 1], d - 1, 1))
# random cubic containing W
f = {}
for q in qW: f = padd(f, pmul({U(k): int(rng.integers(1, p)) for k in range(N)}, q))
fv = vec(f, 3)
# ---- the union
if mode in ("W", "scroll"):
    IZ = IW
else:
    if mode == "glue":   L = [X(6), X(7), padd(X(0), X(1))]                 # <S> for S = π1^{-1}{x3=0}: third row of M vanishes
    else:                L = [{U(k): int(rng.integers(1, p)) for k in range(N)} for _ in range(3)]   # general P^4
    Ld = {1: basis(np.array([vec(l, 1) for l in L]))}
    for d in range(2, EMAX + 1): Ld[d] = basis(span_mult(Ld[d - 1], d - 1, 1))
    IZ = {}
    for d in range(2, EMAX + 1):
        V = intersect(IW[d], Ld[d])
        if d >= 3:
            V = np.vstack([V, span_mult(np.array([fv]), 3, d - 3)]) if len(V) else span_mult(np.array([fv]), 3, d - 3)
        IZ[d] = basis(V)
print(f"[{mode}, seed {seed}, EMAX {EMAX}] dim I_Z(d), d=2..{EMAX}:", [len(IZ[d]) for d in range(2, EMAX + 1)],
      " h_Z(d):", [len(B[d]) - len(IZ[d]) for d in range(2, EMAX + 1)])
# minimal generators by degree
gens = []   # list of (degree, vector)
for d in range(2, EMAX + 1):
    prev = span_mult(IZ[d - 1], d - 1, 1) if d > 2 and len(IZ[d - 1]) else np.zeros((0, len(B[d])), dtype=np.int64)
    rp = rank(prev) if len(prev) else 0
    cur = basis(prev) if len(prev) else prev
    for v in IZ[d]:
        test = np.vstack([cur, v[None, :]]) if len(cur) else v[None, :]
        if rank(test) > (len(cur) if len(cur) else 0):
            cur = basis(test); gens.append((d, v))
print("   minimal generator degrees:", [d for d, _ in gens])
# quotient projection S_e -> S_e / I_e : use complement coordinates via rref of I_e
def quot_proj(e):
    R, piv = rref(IZ[e]) if len(IZ[e]) else (np.zeros((0, len(B[e])), dtype=np.int64), [])
    free = [c for c in range(len(B[e])) if c not in piv]
    def proj(v):   # v (..., dim S_e) -> reduce mod I_e then take free coords
        v = v % p
        for r, c in enumerate(piv):
            coef = v[..., c].copy()
            v = (v - (coef[..., None] * R[r]) % p) % p
        return v[..., free]
    return proj
# unknowns: h_i ∈ S_{d_i}
offs = np.cumsum([0] + [len(B[d]) for d, _ in gens]); nU = offs[-1]
constraints = []
for e in range(3, EMAX + 1):
    blocks = [(i, d) for i, (d, _) in enumerate(gens) if d <= e]
    if not blocks: continue
    Mcols = [mulmat(todict(gens[i][1], d), e - d) for i, d in blocks]    # S_{e-d} -> S_e  (multiplication by g_i)
    Mmap = np.hstack(Mcols)
    syz = nullspace(Mmap)
    if len(syz) == 0: continue
    boffs = np.cumsum([0] + [len(B[e - d]) for i, d in blocks])
    proj = quot_proj(e)
    # random combinations of syzygies (enough to saturate)
    nrand = min(len(syz), 40)
    Rm = rng.integers(0, p, size=(nrand, len(syz)))
    combos = (Rm @ syz) % p if len(syz) > nrand else syz
    for a in combos:
        rows = np.zeros((len(B[e]), nU), dtype=np.int64)
        for k, (i, d) in enumerate(blocks):
            ai = a[boffs[k]:boffs[k + 1]]
            if not ai.any(): continue
            rows[:, offs[i]:offs[i + 1]] = mulmat(todict(ai, e - d), d)      # h_i -> a_i h_i
        constraints.append(proj(rows.T).T)
    print(f"   syzygies in degree {e}: {len(syz)}")
C = np.vstack(constraints)
sols = nullspace(C)
triv = sum(len(IZ[d]) for d, _ in gens)
print(f"   dim Hom(I_Z, S/I_Z)_0 = {len(sols) - triv}")
# tangent space of L_Z at X: f = Σ c_i g_i
genmat = np.vstack([mulmat(todict(v, d), 3 - d).T for d, v in gens if d <= 3])        # spanning rows of I_Z(3) built from gens
cs_sol = nullspace(np.vstack([genmat, fv[None, :]]).T)
cvec = cs_sol[np.nonzero(cs_sol[:, -1])[0][0]]; cvec = (cvec * inv((-cvec[-1]) % p)) % p     # Σ c_k row_k = f
# map row index -> (generator i, monomial m)
rowinfo = [(i, m) for i, (d, v) in enumerate(gens) if d <= 3 for m in B[3 - d]]
TL = [IZ[3][k] for k in range(len(IZ[3]))]
for s in sols:
    A = np.zeros(len(B[3]), dtype=np.int64)
    for k, (i, m) in enumerate(rowinfo):
        if cvec[k] == 0: continue
        d = gens[i][0]
        hi = s[offs[i]:offs[i + 1]]
        if not hi.any(): continue
        A = (A + cvec[k] * (mulmat({m: 1}, d) @ hi)) % p
    TL.append(A)
codimTL = len(B[3]) - rank(np.array(TL))
print(f"   codim T_X L_Z = {codimTL}")
# AG functional of [W] (from I_W, not I_Z) and T NL([W])
df = [{add(e, tuple(-int(j == k) for j in range(N))): c * e[k] % p for e, c in f.items() if e[k]} for k in range(N)]
J4 = np.array([vec(pmul(dd, {m: 1}), 4) for dd in df for m in B[2]])
AG4, pivAG = rref(np.vstack([IW[4], J4]))
free = [c for c in range(len(B[4])) if c not in pivAG]
assert len(free) == 1
phi = np.zeros(len(B[4]), dtype=np.int64); phi[free[0]] = 1
for r, c in enumerate(pivAG): phi[c] = (-AG4[r, free[0]]) % p
T = np.array([[phi[IDX[4][add(U(m), a)]] for a in B[3]] for m in range(N)], dtype=np.int64)
codimNL = rank(T)
viol = int(((np.array(TL, dtype=object) @ T.T.astype(object)) % p).any())
both = len(B[3]) - rank(np.vstack([np.array(TL), nullspace(T)]))   # codim of T L_Z + T NL
print(f"   codim T_X NL([W]) = {codimNL};  T L_Z ⊂ T NL: {'yes' if not viol else 'NO'};  codim(T L_Z + T NL) = {both}")
