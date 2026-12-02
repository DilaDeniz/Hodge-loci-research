"""EXACT (modular) computation of the second-order obstruction κ along X_eps = F + eps g, g ∈ I(Π1∪Π2)_3 with
coefficients in Z[ω], ω = ζ6.  All quantities live in Q(ζ6) (Fermat periods up to one global transcendental
constant), so we compute in F_p via an embedding ω -> w (w² - w + 1 = 0 mod p).  If the order-3 coefficient κ_3
is nonzero mod p, it is nonzero in Q(ζ6): a computer-assisted proof that κ ≢ 0 on V_Z.
Power-series linear algebra in F_p[eps]/(eps^{M+1}); every pivot is checked to be a unit.
usage: python3 exact_kappa.py PRIME SEED [M]"""
import numpy as np, sys, itertools
from math import comb, factorial
from fermat_series import Basis, code, N

p = int(sys.argv[1]); seed = int(sys.argv[2]); M = int(sys.argv[3]) if len(sys.argv) > 3 else 3
MODE = sys.argv[4] if len(sys.argv) > 4 else "generic"
#  generic : g = ℓ3 q + Σ ℓ_e ℓ'_e' m_ee'          (random q, m)
#  q_only  : g = ℓ3 q                               (hyperplane section {ℓ3=0} unchanged: still a cone)
#  m_split : m_ee' in x0..x5 only, q = 0            (stays split)
#  cone    : ℓ3 q + m_ee' in x0..x5                 (section still a cone with vertex p, but X not split)
#  m_mix   : m_ee' = a x6 + b x7 only, q = 0        (section stops being a cone)
assert p % 6 == 1
for c in range(2, 200):
    w = pow(c, (p - 1) // 6, p)
    if (w * w - w + 1) % p == 0:
        break
inv = lambda a: pow(int(a) % p, p - 2, p)
def zpow(k): return pow(w, int(k) % 6, p)
UNIT = lambda i: tuple(int(j == i) for j in range(N))

# ---------------- polynomials mod p as dicts {exponent: int}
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
def lin(coefs): return {UNIT(i): c % p for i, c in enumerate(coefs) if c % p}

a1, a2 = (0, 0, 0, 0), (1, 1, 1, 0)
def lforms(a):
    out = []
    for e in range(4):
        cf = [0] * N; cf[2 * e] = 1; cf[2 * e + 1] = -zpow(1 + 2 * a[e]); out.append(lin(cf))
    return out
L1, L2 = lforms(a1), lforms(a2)
ell3 = L1[3]
rng = np.random.default_rng(seed)
def eis(): return (int(rng.integers(-3, 4)) + int(rng.integers(-3, 4)) * w) % p      # random Eisenstein integer
q = {tuple(int(x) for x in e): eis() for e in Basis(2).E}
g = pmul(ell3, q) if MODE in ("generic", "q_only", "cone") else {}
Mtan = np.zeros((3, 3), dtype=object)     # tangent cone at p of the section {ℓ3=0}:  x7 * Σ M_ee' ℓ_e ℓ'_e'
mms = {}
for e in range(3):
    for e2 in range(3):
        if MODE in ("generic",):
            mm_ = {tuple(int(x) for x in m): eis() for m in Basis(1).E}
        elif MODE in ("m_split", "cone"):
            mm_ = {UNIT(i): eis() for i in range(6)}
        elif MODE in ("m_mix", "m_mix_rank2"):
            mm_ = {UNIT(6): eis(), UNIT(7): eis()}
            if MODE == "m_mix_rank2" and e == 2:
                mm_ = padd(mms[0, e2], mms[1, e2])
        else:
            continue
        mms[e, e2] = mm_
        Mtan[e, e2] = (mm_.get(UNIT(6), 0) * w + mm_.get(UNIT(7), 0)) % p
        g = padd(g, pmul(pmul(L1[e], L2[e2]), mm_))
def det3(A):
    return (A[0,0]*(A[1,1]*A[2,2]-A[1,2]*A[2,1]) - A[0,1]*(A[1,0]*A[2,2]-A[1,2]*A[2,0])
            + A[0,2]*(A[1,0]*A[2,1]-A[1,1]*A[2,0])) % p
detM = int(det3(Mtan))
g = {e: c for e, c in g.items() if c}
gcodes = code(np.array(list(g))); gco = np.array(list(g.values()), dtype=np.int64)

# ---------------- Fermat periods mod p
H = np.zeros((3, 20), dtype=np.int64)
for r in range(2):
    for qq in range(20):
        v = 1
        for l in range(1, qq + 1): v = v * (3 * l + r - 2) % p
        H[r, qq] = v
def Psi(K, E, a):
    r = E % 3; qd = E // 3
    ok = ~(r == 2).any(1)
    for e in range(4): ok &= (r[:, 2 * e] + r[:, 2 * e + 1] == 1)
    coef = np.ones(len(E), dtype=np.int64)
    rr = np.where(r == 2, 0, r)
    for i in range(N): coef = coef * H[rr[:, i], qd[:, i]] % p
    dinv = inv(3 ** (K - 4) * factorial(K - 1) // 6)
    ph = np.zeros(len(E), dtype=np.int64)
    for e in range(4): ph += (r[:, 2 * e] + 1) * (1 + 2 * a[e])
    zt = np.array([zpow(k) for k in range(6)], dtype=np.int64)
    return np.where(ok, coef * dinv % p * zt[ph % 6] % p, 0)

def transfer(T, D_lo):
    Bh, Bl = Basis(D_lo + 3), Basis(D_lo)
    out = np.zeros((T.shape[0], len(Bl)), dtype=np.int64)
    for cb, gb in zip(gcodes, gco):
        out = (out + gb * T[:, np.searchsorted(Bh.codes, Bl.codes + cb)]) % p
    return out

def series(K0, D0):
    out = []
    for m in range(M + 1):
        T = np.array([Psi(K0 + m, Basis(D0 + 3 * m).E.astype(np.int64), a) for a in (a1, a2)])
        for j in range(m): T = transfer(T, D0 + 3 * (m - j - 1))
        out.append(T * ((-1) ** m * comb(K0 - 1 + m, m) % p) % p)
    return np.array(out)        # (M+1, 2, dim)

phis, psis = series(4, 4), series(5, 7)
B3, B4, B6, B7 = Basis(3), Basis(4), Basis(6), Basis(7)
IDX = np.array([np.searchsorted(B4.codes, code(UNIT(i)) + B3.codes) for i in range(N)])

# ---------------- power series linear algebra mod p
def ps_mat_mul(A, B):        # A: (M+1, r, s), B: (M+1, s, t)
    out = np.zeros((M + 1, A.shape[1], B.shape[2]), dtype=np.int64)
    for i in range(M + 1):
        for j in range(M + 1 - i):
            out[i + j] = (out[i + j] + matmul_mod(A[i], B[j])) % p
    return out
def matmul_mod(A, B):
    # avoid int64 overflow: split B into 16-bit halves
    lo, hi = B & 0xFFFF, B >> 16
    return ((A @ lo) % p + ((A @ hi) % p) * 65536) % p if A.shape[1] < 2 ** 14 else None
def inv_mod_matrix(A):
    n = A.shape[0]; Mx = np.concatenate([A % p, np.eye(n, dtype=np.int64)], 1)
    for col in range(n):
        piv = next((r for r in range(col, n) if Mx[r, col] % p), None)
        assert piv is not None, "singular mod p"
        Mx[[col, piv]] = Mx[[piv, col]]
        Mx[col] = Mx[col] * inv(Mx[col, col]) % p
        for r in range(n):
            if r != col and Mx[r, col]:
                Mx[r] = (Mx[r] - Mx[r, col] * Mx[col]) % p
    return Mx[:, n:]
def ps_inv(A):               # A: (M+1, n, n)
    X0 = inv_mod_matrix(A[0]); X = [X0]
    for k in range(1, M + 1):
        acc = np.zeros_like(X0)
        for j in range(1, k + 1): acc = (acc + matmul_mod(A[j], X[k - j])) % p
        X.append((-matmul_mod(X0, acc)) % p)
    return np.array(X)
def rank_mod(A):
    A = A.copy() % p; r = 0
    for col in range(A.shape[1]):
        piv = next((i for i in range(r, A.shape[0]) if A[i, col]), None)
        if piv is None: continue
        A[[r, piv]] = A[[piv, r]]; A[r] = A[r] * inv(A[r, col]) % p
        for i in range(A.shape[0]):
            if i != r and A[i, col]: A[i] = (A[i] - A[i, col] * A[r]) % p
        r += 1
    return r

# S(eps) = [D1; D2]  (M+1, 16, 120)
S = np.array([np.vstack([phis[k, 0][IDX], phis[k, 1][IDX]]) for k in range(M + 1)])
print(f"[{MODE}] p={p}, seed={seed}, M={M}: rank S(0) = {rank_mod(S[0])} (expect 8), rank D1(0) = {rank_mod(S[0][:8])}, "
      f"rank Dδ(0) [λ=-1] = {rank_mod((S[0][:8] - S[0][8:]) % p)} (expect 7)")
# choose 8 rows and 8 columns with invertible minor at eps=0
rows = []
for r in range(16):
    if rank_mod(S[0][rows + [r]]) > len(rows): rows.append(r)
cols = []
for c in range(120):
    if rank_mod(S[0][rows][:, cols + [c]]) > len(cols): cols.append(c)
    if len(cols) == 8: break
Minv = ps_inv(S[:, rows][:, :, cols])
pv = np.zeros(N, dtype=np.int64); pv[6], pv[7] = w, 1                     # p = (0,..,0, ω, 1)
def solve(rhs):
    R = np.zeros((M + 1, 8, 1), dtype=np.int64); R[0, :, 0] = rhs[rows]
    y = ps_mat_mul(Minv, R)[:, :, 0]
    E = np.zeros((M + 1, 120), dtype=np.int64); E[:, cols] = y
    res = ps_mat_mul(S, E[:, :, None])[:, :, 0]; res[0] = (res[0] - rhs) % p
    assert not res.any(), "inconsistent system (rank structure wrong)"
    return E
E1 = solve(np.concatenate([pv, np.zeros(N, dtype=np.int64)]))
E2 = solve(np.concatenate([np.zeros(N, dtype=np.int64), pv]))
print("E1, E2 solve exactly to order", M, "(full 16-row residual = 0 mod p)")

# polynomial products: S_3 x S_3 -> S_6, times ℓ3 -> S_7
pairs = (B3.codes[:, None] + B3.codes[None, :]).ravel()
idx6 = np.searchsorted(B6.codes, pairs)
def sq(Ea, Eb):              # power series of degree-6 polys
    out = np.zeros((M + 1, len(B6)), dtype=np.int64)
    for i in range(M + 1):
        for j in range(M + 1 - i):
            prod = (Ea[i][:, None] * Eb[j][None, :] % p).ravel()
            acc = np.zeros(len(B6), dtype=np.int64); np.add.at(acc, idx6, prod)
            out[i + j] = (out[i + j] + acc) % p
    return out
l3 = list(ell3.items())
def times_l3(P6):
    out = np.zeros((M + 1, len(B7)), dtype=np.int64)
    for e, c in l3:
        idx = np.searchsorted(B7.codes, B6.codes + code(e))
        out[:, idx] = (out[:, idx] + c * P6) % p
    return out
def apply(psi_c, Q):         # psi_c: (M+1, dim S7) power series functional; Q: (M+1, dim S7)
    out = np.zeros(M + 1, dtype=np.int64)
    for i in range(M + 1):
        for j in range(M + 1 - i):
            out[i + j] = (out[i + j] + int((psi_c[i] * Q[j] % p).sum() % p)) % p
    return out
Q11, Q12, Q22 = times_l3(sq(E1, E1)), times_l3(sq(E1, E2)), times_l3(sq(E2, E2))
ps1, ps2 = psis[:, 0], psis[:, 1]
a, b1, b2, c = apply(ps1, Q11), apply(ps1, Q12), apply(ps2, Q12), apply(ps2, Q22)
a2, c1 = apply(ps2, Q11), apply(ps1, Q22)
kap = (a - 2 * b2) % p
print(" k | κ_k mod p   | (c-2b1)_k + κ_k | ψ2(ℓ3E1²)_k | ψ1(ℓ3E2²)_k")
for k in range(M + 1):
    print(f" {k} | {kap[k]:>11} | {(c[k] - 2 * b1[k] + kap[k]) % p:>15} | {a2[k]:>11} | {c1[k]:>11}")

print(f"det M = {detM}   κ_3 / det M = {kap[3] * pow(detM, p - 2, p) % p if detM else 'det M = 0'}")
