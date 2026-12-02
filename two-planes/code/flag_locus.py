"""Cubic sixfolds containing the flag threefold W = F(1,2;3) = {rank-1 traceless 3x3 matrices} ⊂ P^7 = P(sl_3).
Computes (exactly mod p): Hilbert function of W, H^0(N_W) = Hom(I_W, S/I_W)_0, the tangent space of
L_W = {X ⊃ some W'}, the AG functional φ_W (if I_W(4) + J_4 has codim 1 in S_4), and T_X NL([W]).
usage: python3 flag_locus.py SEED"""
import numpy as np, itertools, sys
p = 2147483647; inv = lambda a: pow(int(a) % p, p - 2, p)
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 0
rng = np.random.default_rng(seed)
N = 8
def mons(D): return [m for m in itertools.product(range(D + 1), repeat=N) if sum(m) == D]
B = {d: mons(d) for d in range(6)}; IDX = {d: {m: i for i, m in enumerate(B[d])} for d in B}
add = lambda a, b: tuple(x + y for x, y in zip(a, b)); U = lambda i: tuple(int(j == i) for j in range(N))
def pmul(a, b):
    out = {}
    for ea, ca in a.items():
        for eb, cb in b.items():
            e = add(ea, eb); out[e] = (out.get(e, 0) + ca * cb) % p
    return out
def padd(a, b, s=1):
    out = dict(a)
    for e, c in b.items(): out[e] = (out.get(e, 0) + s * c) % p
    return out
def vec(P, d):
    v = np.zeros(len(B[d]), dtype=np.int64)
    for e, c in P.items(): v[IDX[d][e]] = (v[IDX[d][e]] + c) % p
    return v
def rref(A):
    A = A.copy() % p; r = 0; piv = []
    for c in range(A.shape[1]):
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0: continue
        pr = r + nz[0]
        if pr != r: A[[r, pr]] = A[[pr, r]]
        A[r] = A[r] * inv(A[r, c]) % p
        col = A[:, c].copy(); col[r] = 0; nzr = np.nonzero(col)[0]
        if len(nzr): A[nzr] = (A[nzr] - (col[nzr, None] * A[r][None, :]) % p) % p
        piv.append(c); r += 1
        if r == A.shape[0]: break
    return A[:r], piv
rank = lambda A: len(rref(np.array(A))[1]) if len(A) else 0
def nullspace(A):
    R, piv = rref(np.array(A)); n = A.shape[1]; free = [c for c in range(n) if c not in piv]
    out = []
    for fcol in free:
        v = np.zeros(n, dtype=np.int64); v[fcol] = 1
        for r, c in enumerate(piv): v[c] = (-R[r, fcol]) % p
        out.append(v)
    return np.array(out)

# traceless matrix: coordinates x0..x7 = m11, m22, m12, m13, m21, m23, m31, m32 ; m33 = -m11 - m22
X = lambda i: {U(i): 1}
neg = lambda P: {e: (-c) % p for e, c in P.items()}
M = [[X(0), X(2), X(3)], [X(4), X(1), X(5)], [X(6), X(7), padd(neg(X(0)), X(1), -1)]]
q = []
for (i1, i2) in itertools.combinations(range(3), 2):
    for (j1, j2) in itertools.combinations(range(3), 2):
        q.append(padd(pmul(M[i1][j1], M[i2][j2]), pmul(M[i1][j2], M[i2][j1]), -1))
I = {d: np.array([vec(pmul(qi, {m: 1}), d) for qi in q for m in B[d - 2]]) for d in (2, 3, 4)}
dimI = {d: rank(I[d]) for d in I}
print("Hilbert function of W: h(2), h(3), h(4) =", [len(B[d]) - dimI[d] for d in (2, 3, 4)], "(expect 27, 64, 125)")
# random cubic containing W: f = Σ l_i q_i
ls = [{U(k): int(rng.integers(1, p)) for k in range(N)} for _ in q]
f = {}
for li, qi in zip(ls, q): f = padd(f, pmul(li, qi))
# --- H^0(N_W) = Hom(I_W, S/I_W)_0 : h_i ∈ S_2 with Σ a_i h_i ∈ I for all linear syzygies a
syz_map = np.array([vec(pmul(qi, {m: 1}), 3) for qi in q for m in B[1]]).T            # S_1^9 -> S_3
syz = nullspace(syz_map)                                                                # rows: (9*8) coefficient vectors
print("linear syzygies:", len(syz))
I3basis = rref(I[3])[0]
def mod_I3(v):            # reduce a degree-3 vector modulo I_3 (rref basis): return normal form
    v = v.copy() % p
    R, piv = I3basis, rref(I[3])[1]
    for r, c in enumerate(piv):
        if v[c]: v = (v - v[c] * R[r]) % p
    return v
piv3 = rref(I[3])[1]
def nf3(v):
    v = v % p
    for r, c in enumerate(piv3):
        if v[c]: v = (v - v[c] * I3basis[r]) % p
    return v
# unknowns: h = (h_1..h_9) ∈ S_2^9 (9*36); constraint for each syzygy a: Σ_i a_i h_i ≡ 0 mod I_3
nS2, nS1 = len(B[2]), len(B[1])
cols = []
for i in range(len(q)):
    for m2 in B[2]:
        # contribution of h_i = x^{m2} to every syzygy constraint
        block = []
        for a in syz:
            ai = {B[1][k]: int(a[i * nS1 + k]) for k in range(nS1) if a[i * nS1 + k]}
            block.append(nf3(vec(pmul(ai, {m2: 1}), 3)))
        cols.append(np.concatenate(block))
C = np.array(cols).T
sols = nullspace(C)
homdim = len(sols) - len(q) * dimI[2]
print(f"dim Hom(I_W, S/I_W)_0 = H^0(N_W) = {homdim} (expect 55)")
# --- tangent space of L_W at X: I_3 + { Σ l_i h_i }
gens = [I[3][k] for k in range(len(I[3]))]
for s in sols:
    A = {}
    for i, li in enumerate(ls):
        hi = {B[2][k]: int(s[i * nS2 + k]) for k in range(nS2) if s[i * nS2 + k]}
        A = padd(A, pmul(li, hi))
    gens.append(vec(A, 3))
TL = rank(np.array(gens))
print(f"dim T_X L_W = {TL},  codim = {len(B[3]) - TL}")
# --- AG functional of W: I_W(4) + J_4
df = [{add(e, tuple(-int(j == k) for j in range(N))): c * e[k] % p for e, c in f.items() if e[k]} for k in range(N)]
J4 = [vec(pmul(d, {m: 1}), 4) for d in df for m in B[2]]
AG4, pivAG = rref(np.vstack([I[4], np.array(J4)]))
codimAG = len(B[4]) - len(pivAG)
print(f"codim of I_W(4) + J_4 in S_4: {codimAG}   (1 => φ_W is determined)")
if codimAG == 1:
    free = [c for c in range(len(B[4])) if c not in pivAG][0]
    phi = np.zeros(len(B[4]), dtype=np.int64); phi[free] = 1
    for r, c in enumerate(pivAG): phi[c] = (-AG4[r, free]) % p
    T = np.array([[phi[IDX[4][add(U(m), a)]] for a in B[3]] for m in range(N)])
    rk = rank(T)
    print(f"codim T_X NL([W]) = {rk}   (h^(4,2) = 8;  typical Hodge locus <=> 8)")
    Tg = np.array(gens)
    viol = int(((Tg.astype(object) @ T.T.astype(object)) % p).any())   # exact (no int64 overflow)
    print("T_X L_W ⊂ T_X NL([W]):", "yes" if not viol else "NO")
