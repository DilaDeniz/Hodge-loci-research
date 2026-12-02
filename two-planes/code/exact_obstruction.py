"""General-n EXACT (mod p, ω = ζ6 -> w) second-order obstruction of NL([Π1] + λ[Π2]) along X_eps = F + eps g.
Cubic n-fold (n = 2k), Fermat F, linear k-planes P(a); Π1 = P(0,..,0), Π2 = P(1,1,1,0,..,0)
(they share k-2 pair-equations: intersection of dimension k-3: point for n=6, line for n=8).
Equations of the Hodge locus: Φ_P = ∫_δ Res(P Ω / f^k), P ∈ squarefree monomials of degree k-2 (basis of R_{k-2}).
  dΦ_P(A) ∝ φ(P A)      φ = pole k+1 functional on S_{k+1}
  d²Φ_P(A,A) ∝ ψ(P A²)  ψ = pole k+2 functional on S_{k+4}
II_j(eps) = Σ_P w_j[P] ψ(P A²), w_j a basis of coker dΦ (analytic in eps), A analytic in ker dΦ.
usage: python3 exact_obstruction.py n PRIME SEED M MODE(generic|split) lam1,lam2,...   (λ as p/q allowed)"""
import numpy as np, sys, itertools
from math import comb, factorial
from fractions import Fraction
from functools import lru_cache

n, p, seed, M, mode = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
lams = [Fraction(s) for s in sys.argv[6].split(",")]
k = n // 2; N = n + 2; K0 = k + 1; SIG = k + 1
assert p % 6 == 1
for c0 in range(2, 500):
    w = pow(c0, (p - 1) // 6, p)
    if (w * w - w + 1) % p == 0: break
inv = lambda a: pow(int(a) % p, p - 2, p)
zt = np.array([pow(w, j, p) for j in range(6)], dtype=np.int64)
SHIFT = (np.int64(1) << (6 * np.arange(N, dtype=np.int64)))
code = lambda E: (np.asarray(E, dtype=np.int64) * SHIFT).sum(-1)
UNIT = lambda i: tuple(int(j == i) for j in range(N))


@lru_cache(maxsize=None)
def _monos(D, m):
    if m == 1: return np.array([[D]], dtype=np.int16)
    return np.vstack([np.hstack([np.full((len(s), 1), e, dtype=np.int16), s])
                      for e in range(D, -1, -1) for s in [_monos(D - e, m - 1)]])
@lru_cache(maxsize=None)
def basis(D):
    E = _monos(D, N); c = code(E); o = np.argsort(c); return E[o], c[o]
def idx(D, codes): return np.searchsorted(basis(D)[1], codes)

# ---------------- polynomials as dicts mod p
def pmul(a, b):
    out = {}
    for ea, ca in a.items():
        for eb, cb in b.items():
            e = tuple(x + y for x, y in zip(ea, eb)); out[e] = (out.get(e, 0) + ca * cb) % p
    return {e: c for e, c in out.items() if c}
def padd(a, b):
    out = dict(a)
    for e, c in b.items(): out[e] = (out.get(e, 0) + c) % p
    return {e: c for e, c in out.items() if c}
def lin(cf): return {UNIT(i): c % p for i, c in enumerate(cf) if c % p}
def todense(poly, D):
    v = np.zeros(len(basis(D)[1]), dtype=np.int64)
    if poly:
        v[idx(D, code(np.array(list(poly))))] = np.array(list(poly.values())) % p
    return v

import os
a1 = tuple([0] * (k + 1)); a2 = tuple([int(c) for c in os.environ.get('A2', '111')] + [0] * (k - 2))
def lforms(a):
    out = []
    for e in range(k + 1):
        cf = [0] * N; cf[2 * e] = 1; cf[2 * e + 1] = -int(zt[(1 + 2 * a[e]) % 6]); out.append(lin(cf))
    return out
L1, L2 = lforms(a1), lforms(a2)
common = L1[3:]                                  # shared linear forms (k-2 of them)
rng = np.random.default_rng(seed)
def eis(): return (int(rng.integers(-3, 4)) + int(rng.integers(-3, 4)) * w) % p
def rand_form(D, vars_=None):
    E = basis(D)[0]
    if vars_ is not None:
        E = E[(E[:, [i for i in range(N) if i not in vars_]] == 0).all(1)]
    return {tuple(int(x) for x in e): eis() for e in E}

g = {}
if mode == "generic":
    for l in common: g = padd(g, pmul(l, rand_form(2)))
    for e in range(3):
        for e2 in range(3): g = padd(g, pmul(pmul(L1[e], L2[e2]), rand_form(1)))
elif mode == "split":   # stays a join  F6(x0..x5) + G(x6..x_{N-1})
    for e in range(3):
        for e2 in range(3): g = padd(g, pmul(pmul(L1[e], L2[e2]), rand_form(1, vars_=range(6))))
gc = code(np.array(list(g))); gv = np.array(list(g.values()), dtype=np.int64)

# ---------------- Fermat periods at any pole order, mod p
H = np.zeros((3, 40), dtype=np.int64)
for r in range(2):
    for q in range(40):
        v = 1
        for l in range(1, q + 1): v = v * (3 * l + r - 2) % p
        H[r, q] = v
def Psi(K, E, a):
    E = E.astype(np.int64); r = E % 3; q = E // 3
    ok = ~(r == 2).any(1)
    for e in range(k + 1): ok &= (r[:, 2 * e] + r[:, 2 * e + 1] == 1)
    rr = np.where(r == 2, 0, r); coef = np.ones(len(E), dtype=np.int64)
    for i in range(N): coef = coef * H[rr[:, i], q[:, i]] % p
    den = 3 ** (K - K0) * factorial(K - 1) // factorial(K0 - 1)
    ph = np.zeros(len(E), dtype=np.int64)
    for e in range(k + 1): ph += (r[:, 2 * e] + 1) * (1 + 2 * a[e])
    return np.where(ok, coef * inv(den) % p * zt[ph % 6] % p, 0)
def transfer(T, D_lo):
    ch, cl = basis(D_lo + 3)[1], basis(D_lo)[1]
    out = np.zeros((T.shape[0], len(cl)), dtype=np.int64)
    for cb, gb in zip(gc, gv):
        out = (out + gb * T[:, np.searchsorted(ch, cl + cb)]) % p
    return out
def series(Kb, Db):
    out = []
    for m in range(M + 1):
        T = np.array([Psi(Kb + m, basis(Db + 3 * m)[0], a) for a in (a1, a2)])
        for j in range(m): T = transfer(T, Db + 3 * (m - j - 1))
        out.append(T * ((-1) ** m * comb(Kb - 1 + m, m) % p) % p)
    return np.array(out)
phis = series(K0, SIG)          # (M+1, 2, dim S_{k+1})
psis = series(K0 + 1, SIG + 3)  # (M+1, 2, dim S_{k+4})

# ---------------- modular linear algebra helpers
def mm(A, B):
    lo, hi = B & 0xFFFF, B >> 16
    return ((A @ lo) % p + ((A @ hi) % p) * 65536) % p
def rref_rank(A):
    A = A.copy() % p; r = 0; piv = []
    for col in range(A.shape[1]):
        pr = next((i for i in range(r, A.shape[0]) if A[i, col]), None)
        if pr is None: continue
        A[[r, pr]] = A[[pr, r]]; A[r] = A[r] * inv(A[r, col]) % p
        nz = np.nonzero(A[:, col])[0]
        for i in nz:
            if i != r: A[i] = (A[i] - A[i, col] * A[r]) % p
        piv.append(col); r += 1
        if r == A.shape[0]: break
    return r, piv
def inv_mat(A):
    m_ = A.shape[0]; X = np.concatenate([A % p, np.eye(m_, dtype=np.int64)], 1)
    for col in range(m_):
        pr = next((r for r in range(col, m_) if X[r, col]), None); assert pr is not None
        X[[col, pr]] = X[[pr, col]]; X[col] = X[col] * inv(X[col, col]) % p
        for r in range(m_):
            if r != col and X[r, col]: X[r] = (X[r] - X[r, col] * X[col]) % p
    return X[:, m_:]
def ps_mul(A, B):   # (M+1, a, b) x (M+1, b, c)
    out = np.zeros((M + 1, A.shape[1], B.shape[2]), dtype=np.int64)
    for i in range(M + 1):
        for j in range(M + 1 - i): out[i + j] = (out[i + j] + mm(A[i], B[j])) % p
    return out
def ps_inv(A):
    X0 = inv_mat(A[0]); X = [X0]
    for t in range(1, M + 1):
        acc = np.zeros_like(X0)
        for j in range(1, t + 1): acc = (acc + mm(A[j], X[t - j])) % p
        X.append((-mm(X0, acc)) % p)
    return np.array(X)

# equations: squarefree monomials of degree k-2 ; unknowns: S_3
eqE = [e for e in basis(k - 2)[0] if e.max() <= 1]
eqc = code(np.array(eqE)); B3E, B3c = basis(3)
IDX = np.array([np.searchsorted(basis(SIG)[1], c + B3c) for c in eqc])     # (neq, dim S3)
neq, n3 = len(eqc), len(B3c)

# T V_Z(0) = I(Π1∪Π2)_3 + J(F)_3
I3 = []
for l in common:
    for e2 in basis(2)[0]: I3.append(todense(pmul(l, {tuple(int(x) for x in e2): 1}), 3))
for e in range(3):
    for e2 in range(3):
        for e1 in basis(1)[0]: I3.append(todense(pmul(pmul(L1[e], L2[e2]), {tuple(int(x) for x in e1): 1}), 3))
J3 = [todense({tuple(int(j == a) + 2 * int(j == b) for j in range(N)): 3}, 3) for a in range(N) for b in range(N)]
rTV, _ = rref_rank(np.array(I3 + J3))

# products S_3 x S_3 -> S_6 ; P (eq monomial) * S_6 -> S_{k+4}
pair_idx = np.searchsorted(basis(6)[1], (B3c[:, None] + B3c[None, :]).ravel())
def prod33(x, y):
    acc = np.zeros(len(basis(6)[1]), dtype=np.int64)
    np.add.at(acc, pair_idx, (x[:, None] * y[None, :] % p).ravel()); return acc % p
EQ6 = np.array([np.searchsorted(basis(SIG + 3)[1], c + basis(6)[1]) for c in eqc])    # (neq, dim S6)

print(f"n={n}, Π2=P{a2}, p={p}, seed={seed}, M={M}, mode={mode}: |g|={len(g)}, #equations={neq}, dim S3={n3}, rank TVZ(0)={rTV}")
rs = np.random.default_rng(12345)
for lam in lams:
    L = lam.numerator * inv(lam.denominator) % p
    D = np.array([(phis[t, 0] + L * phis[t, 1]) % p for t in range(M + 1)])[:, IDX]     # (M+1, neq, n3)
    r, _ = rref_rank(D[0])
    rows = []
    for i in range(neq):
        if rref_rank(D[0][rows + [i]])[0] > len(rows): rows.append(i)
        if len(rows) == r: break
    _, cols = rref_rank(D[0][rows])
    Minv = ps_inv(D[:, rows][:, :, cols])
    Aref = rs.integers(0, p, n3).astype(np.int64)
    rhs = np.zeros((M + 1, r, 1), dtype=np.int64)
    rhs[0, :, 0] = (-mm(D[0][rows], Aref[:, None])[:, 0]) % p
    for t in range(1, M + 1): rhs[t, :, 0] = (-mm(D[t][rows], Aref[:, None])[:, 0]) % p
    y = ps_mul(Minv, rhs)[:, :, 0]
    A = np.zeros((M + 1, n3), dtype=np.int64); A[0] = Aref; A[:, cols] = (A[:, cols] + y) % p
    res = ps_mul(D, A[:, :, None])[:, :, 0]
    assert not res.any(), "A not in kernel: rank not constant"
    rA, _ = rref_rank(np.array(I3 + J3 + [A[0]]))
    # coker basis w_j = e_j - D[j,cols] Minv on rows
    others = [i for i in range(neq) if i not in rows]
    Cj = ps_mul(D[:, others][:, :, cols], Minv)            # (M+1, |others|, r)
    W = np.zeros((M + 1, len(others), neq), dtype=np.int64)
    for a_, j in enumerate(others): W[0, a_, j] = 1
    W[:, :, rows] = (W[:, :, rows] - Cj) % p
    chk = ps_mul(W, D)
    assert not chk.any(), "coker basis wrong"
    # II_j(eps) = Σ_P W_j[P] ψ_δ(P A²)
    psi = np.array([(psis[t, 0] + L * psis[t, 1]) % p for t in range(M + 1)])
    A2 = np.zeros((M + 1, len(basis(6)[1])), dtype=np.int64)
    for i in range(M + 1):
        for j in range(M + 1 - i): A2[i + j] = (A2[i + j] + prod33(A[i], A[j])) % p
    V = np.zeros((M + 1, neq), dtype=np.int64)          # V[t, P] = coefficient of eps^t in ψ(P A²)
    for i in range(M + 1):
        for j in range(M + 1 - i):
            V[i + j] = (V[i + j] + (psi[i][EQ6] * A2[j][None, :] % p).sum(1) % p) % p
    II = ps_mul(W, V[:, :, None])[:, :, 0]               # (M+1, ncoker)
    nz = [int((II[t] != 0).sum()) for t in range(M + 1)]
    # well-definedness: W·ψ(P·u·A) = 0 for u ∈ T V_Z(eps) (u from I(Π1∪Π2)_3 and from J(F+eps g)_3)
    def obstr_bilinear(U):                                # U: (M+1, n3) power series in S_3
        UA = np.zeros_like(A2)
        for i in range(M + 1):
            for j in range(M + 1 - i): UA[i + j] = (UA[i + j] + prod33(U[i], A[j])) % p
        Vu = np.zeros((M + 1, neq), dtype=np.int64)
        for i in range(M + 1):
            for j in range(M + 1 - i):
                Vu[i + j] = (Vu[i + j] + (psi[i][EQ6] * UA[j][None, :] % p).sum(1) % p) % p
        return ps_mul(W, Vu[:, :, None])[:, :, 0]
    bad = 0
    for t_ in range(6):
        U = np.zeros((M + 1, n3), dtype=np.int64)
        U[0] = sum((int(rs.integers(0, p)) * I3[int(rs.integers(len(I3)))]) % p for _ in range(3)) % p
        bad += int(obstr_bilinear(U).any())
    for (aa, bb) in [(0, 1), (6, 7), (2, 9 % N)]:
        U = np.zeros((M + 1, n3), dtype=np.int64)
        U[0] = todense({tuple(int(j == aa) + 2 * int(j == bb) for j in range(N)): 3}, 3)
        dg = {}
        for e_, c_ in g.items():
            if e_[bb]:
                e2_ = list(e_); e2_[bb] -= 1; e2_[aa] += 1
                dg[tuple(e2_)] = (dg.get(tuple(e2_), 0) + c_ * e_[bb]) % p
        if M >= 1: U[1] = todense(dg, 3)
        bad += int(obstr_bilinear(U).any())
    print(f"  λ={str(lam):>5}: rank dΦ={r}, coker={len(others)}, A∉TVZ: {rA == rTV + 1}, "
          f"nonzero obstruction components per order eps^0..{M}: {nz}   "
          f"[well-definedness on T V_Z: {'OK' if bad == 0 else 'FAIL'}]")
