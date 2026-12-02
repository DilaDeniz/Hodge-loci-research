"""Degree-4 block rule test: quartic sixfold f = det A + det B, A, B 4x4 matrices of linear forms in 8 variables.
I = I_3(A) + I_3(B) (3x3 minors = singular loci rank <= 2, codim 4 each).
Prediction: S/I Gorenstein with Hilbert series (1+4t+10t^2+4t^3+t^4)^2, socle degree 8 = (d-2)(m+1); J(f) in I;
codimension of the family = h_4."""
import itertools, numpy as np, flint
p = 1000003; N = 8; rng = np.random.default_rng(1)
def mons(D, n):
    if n == 1: return [(D,)]
    return [(e,) + r for e in range(D, -1, -1) for r in mons(D - e, n - 1)]
DM = 8
B = {d: mons(d, N) for d in range(DM + 1)}; IDX = {d: {m: i for i, m in enumerate(B[d])} for d in B}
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
def detn(M):
    if len(M) == 1: return M[0][0]
    out = {}
    for j in range(len(M)): out = padd(out, pmul(M[0][j], detn([r[:j] + r[j+1:] for r in M[1:]])), (-1) ** j)
    return out
def deriv(P, k): return {add(e, tuple(-int(j == k) for j in range(N))): c * e[k] % p for e, c in P.items() if e[k]}
def rows(gens, d):
    out = []
    for g in gens:
        dg = sum(next(iter(g)))
        if dg > d: continue
        for m in B[d - dg]:
            v = [0] * len(B[d])
            for e, c in g.items(): v[IDX[d][add(e, m)]] = (v[IDX[d][add(e, m)]] + c) % p
            out.append(v)
    return out
rk = lambda R, d: flint.nmod_mat(len(R), len(B[d]), [x for r in R for x in r], p).rank() if R else 0
rl = lambda: {U(i): int(rng.integers(1, p)) for i in range(N)}
A = [[rl() for _ in range(4)] for _ in range(4)]; Bm = [[rl() for _ in range(4)] for _ in range(4)]
f = padd(detn(A), detn(Bm))
def minors3(M): return [detn([[M[r][c] for c in cs] for r in rs]) for rs in itertools.combinations(range(4), 3) for cs in itertools.combinations(range(4), 3)]
I = minors3(A) + minors3(Bm)
h = [1, 4, 10, 4, 1]; pred = [sum(h[i] * h[k - i] for i in range(5) if 0 <= k - i < 5) for k in range(9)]
hf = [len(B[d]) - rk(rows(I, d), d) for d in range(5)] + [0]*4
df = [deriv(f, k) for k in range(N)]
print("predicted", pred); print("computed ", hf)
print("J_3 in I_3:", rk(rows(I, 3) + rows(df, 3), 3) == rk(rows(I, 3), 3), "  codim of family = h_4 =", hf[4])
# cycle Z = {rank of the first three columns of A <= 2} cap {same for B}: dimension 3, inside X
def minors_43(M): return [detn([[M[r][c] for c in range(3)] for r in rs]) for rs in itertools.combinations(range(4), 3)]
IZ = minors_43(A) + minors_43(Bm)
d = 8
def flint_rows(gens, d):
    pairs = [(g, m) for g in gens for m in B[d - sum(next(iter(g)))]]
    M = flint.nmod_mat(len(pairs), len(B[d]), p)
    for r, (g, m) in enumerate(pairs):
        for e, c in g.items(): M[r, IDX[d][add(e, m)]] = c
    return M
X, nul = flint_rows(IZ + df, d).nullspace()
print("codim (I_Z + J)_8 =", nul, flush=True)
phi = [int(X[i, 0]) for i in range(len(B[d]))]
ok = all(sum(c * phi[IDX[d][add(e, m)]] for e, c in g.items()) % p == 0 for g in I for m in B[d - 3])
print("the functional killing I_Z + J also kills I_8:", ok, "  (so the period functional of Z is the socle functional of S/I)", flush=True)
