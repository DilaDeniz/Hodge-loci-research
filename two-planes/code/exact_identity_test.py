"""RANDOMIZED IDENTITY TEST of  κ = -det(M)/4  (Schwartz–Zippel).  Same pipeline as exact_independent.py, but the
coefficients of L_ij and Q7 are drawn UNIFORMLY from F_p, so a false identity of degree ≤ D survives one test with
probability ≤ D/p.  (Degree bound via Cramer's rule along the pipeline: D ≲ 1.3·10^4, so D/p < 10^-5 for p ~ 2^31.)
Original description:  EXACT (mod p) independent check at random integer cubic sixfolds X ⊃ Π1 ∪ Π2 — no Fermat, no series, no floats.
f = Σ x_i x_{3+j} L_ij(x0..x6) + x7 Q7 ;  Π1 = V(x0,x1,x2,x7), Π2 = V(x3,x4,x5,x7), p = e6.
 φ_j : null functional of the AG ideal in degree 4, normalised by φ_j(Jac) = 16  (Jac = ±4x4 minor).
 ψ_j : unique solution of  (Z) ψ_j = 0 on I(Π_j)^2_7  and  (G) ψ_j(x^a ∂_k f) = 1/4 φ_j(∂_k x^a)   (checked exactly)
 E1, E2 : φ1(x_m E1) = δ_{m6}, φ2(x_m E1) = 0 ; symmetric for E2.
 κ = ψ1(x7 E1²) - 2 ψ2(x7 E1 E2).  Test:  κ ≡ -det(M)/4  (mod p),  M_ij = L_ij(e6).
usage: python3 exact_independent.py PRIME SEED [degM]"""
import numpy as np, sys, itertools
from functools import lru_cache

p = int(sys.argv[1]); seed = int(sys.argv[2]); mode = sys.argv[3] if len(sys.argv) > 3 else "generic"
N = 8
inv = lambda a: pow(int(a) % p, p - 2, p)
rng = np.random.default_rng(seed)
Lint = rng.integers(0, p, size=(3, 3, 7)).astype(object)          # uniform in F_p (python ints)
if mode == "degM": Lint[2, :, 6] = (Lint[0, :, 6] + Lint[1, :, 6]) % p
mons = lambda D: [m for m in itertools.product(range(D + 1), repeat=N) if sum(m) == D]
Q7 = {m: int(rng.integers(0, p)) for m in mons(2)}
if Q7[(0, 0, 0, 0, 0, 0, 2, 0)] % p == 0:
    print(f"seed {seed}: X singular at p (Q7(p)=0) -> skipped"); sys.exit()
U = lambda i: tuple(int(j == i) for j in range(N))
add = lambda a, b: tuple(x + y for x, y in zip(a, b))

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
def pdiff(a, k):
    out = {}
    for e, c in a.items():
        if e[k]:
            ee = list(e); ee[k] -= 1; out[tuple(ee)] = (out.get(tuple(ee), 0) + c * e[k]) % p
    return out
lin = lambda cf: {U(i): c % p for i, c in enumerate(cf) if c % p}
X = lambda i: {U(i): 1}

L = [[lin([int(v) for v in Lint[i, j]] + [0]) for j in range(3)] for i in range(3)]
Q7 = {e: c % p for e, c in Q7.items() if c % p}
f = pmul(X(7), Q7)
h1 = [{} for _ in range(3)]; h2 = [{} for _ in range(3)]
for i in range(3):
    for j in range(3):
        f = padd(f, pmul(pmul(X(i), X(3 + j)), L[i][j]))
        h1[i] = padd(h1[i], pmul(X(3 + j), L[i][j])); h2[j] = padd(h2[j], pmul(X(i), L[i][j]))
forms = [(0, 1, 2, 7), (3, 4, 5, 7)]; hs = [h1 + [Q7], h2 + [Q7]]

@lru_cache(maxsize=None)
def basis(D):
    m = mons(D); return m, {e: i for i, e in enumerate(m)}

def rref(A):
    """returns (R, pivots) with R reduced row echelon mod p"""
    A = A.copy() % p; r = 0; piv = []
    for c in range(A.shape[1]):
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0: continue
        pr = r + nz[0]
        if pr != r: A[[r, pr]] = A[[pr, r]]
        A[r] = A[r] * inv(A[r, c]) % p
        col = A[:, c].copy(); col[r] = 0
        nzr = np.nonzero(col)[0]
        if len(nzr): A[nzr] = (A[nzr] - (col[nzr, None] * A[r][None, :]) % p) % p
        piv.append(c); r += 1
        if r == A.shape[0]: break
    return A, piv

def vec(poly, D):
    m, idx = basis(D); v = np.zeros(len(m), dtype=np.int64)
    for e, c in poly.items(): v[idx[e]] = c % p
    return v

def det_poly(Mx):
    n = len(Mx)
    if n == 1: return Mx[0][0]
    out = {}
    for j in range(n):
        minor = [row[:j] + row[j + 1:] for row in Mx[1:]]
        out = padd(out, pmul(Mx[0][j], det_poly(minor)), (-1) ** j)
    return out

def functional(j):
    m4, _ = basis(4)
    rows = []
    for g in [X(v) for v in forms[j]] + hs[j]:
        dg = sum(next(iter(g)))
        for mm in basis(4 - dg)[0]: rows.append(vec(pmul(g, {mm: 1}), 4))
    R, piv = rref(np.array(rows))
    free = [c for c in range(len(m4)) if c not in piv]
    assert len(free) == 1, f"socle dim {len(free)}"
    # null vector: phi(x^c) for pivot columns from the relation  x^piv + Σ R[r, free] x^free ∈ I  ->  phi(piv) = -R[r,free] phi(free)
    phi = np.zeros(len(m4), dtype=np.int64); phi[free[0]] = 1
    for r, c in enumerate(piv): phi[c] = (-R[r, free[0]]) % p
    comp = [c for c in range(N) if c not in forms[j]]
    Jm = det_poly([[pdiff(hh, c) for c in comp] for hh in hs[j]])
    sign = (-1) ** (sum(range(4)) + sum(forms[j]))
    val = int((phi * vec(Jm, 4) % p).sum() % p) * sign % p
    return phi * (16 * inv(val) % p) % p      # reduce the scalar first (int64 overflow otherwise)
phi = [functional(0), functional(1)]

m7, i7 = basis(7); m5, _ = basis(5); m4, i4 = basis(4); m3, i3 = basis(3); m1, i1 = basis(1)
df = [pdiff(f, k) for k in range(N)]
def solve_psi(j):
    supp = [g for g in m7 if sum(g[v] for v in forms[j]) <= 1]; col = {g: c for c, g in enumerate(supp)}
    rows = []
    for k in range(N):
        for a in m5:
            row = np.zeros(len(supp) + 1, dtype=np.int64)
            for e, c in df[k].items():
                g = add(e, a)
                if g in col: row[col[g]] = (row[col[g]] + c) % p
            if a[k]:
                aa = list(a); aa[k] -= 1; row[-1] = inv(4) * a[k] % p * phi[j][i4[tuple(aa)]] % p
            rows.append(row)
    R, piv = rref(np.array(rows))
    consistent = len(supp) not in piv
    unique = len(piv) == len(supp) + (0 if consistent else 1)
    psi = np.zeros(len(m7), dtype=np.int64)
    for r, c in enumerate(piv):
        if c < len(supp): psi[i7[supp[c]]] = R[r, -1]
    return psi, consistent, unique, len(supp)
psis = []
for j in range(2):
    psi, cons, uniq, ns = solve_psi(j); psis.append(psi)
    print(f"seed {seed} [{mode}] Π{j+1}: ψ system ({ns} unknowns, {8*len(m5)} eqs): consistent={cons}, unique={uniq}")

def tangent(ph):
    Mx = np.zeros((N, len(m3)), dtype=np.int64)
    for r, P in enumerate(m1):
        for c, A in enumerate(m3): Mx[r, c] = ph[i4[add(P, A)]]
    return Mx
S = np.vstack([tangent(phi[0]), tangent(phi[1])])
r6 = i1[U(6)]
def solve(rhs):
    R, piv = rref(np.concatenate([S, rhs[:, None]], 1))
    assert S.shape[1] not in piv, "inconsistent"
    E = np.zeros(len(m3), dtype=np.int64)
    for r, c in enumerate(piv): E[c] = R[r, -1]
    return E
z = np.zeros(N, dtype=np.int64); e6 = z.copy(); e6[r6] = 1
E1 = solve(np.concatenate([e6, z])); E2 = solve(np.concatenate([z, e6]))
T = np.array([[i7[add(add(a, b), U(7))] for b in m3] for a in m3])
def bil(psi, A, B):
    return int((A[:, None] * psi[T] % p * B[None, :] % p).sum() % p)
a, b1, b2, c = bil(psis[0], E1, E1), bil(psis[0], E1, E2), bil(psis[1], E1, E2), bil(psis[1], E2, E2)
kap = (a - 2 * b2) % p
Mm = [[int(Lint[i, j, 6]) for j in range(3)] for i in range(3)]
detM = (Mm[0][0] * (Mm[1][1] * Mm[2][2] - Mm[1][2] * Mm[2][1]) - Mm[0][1] * (Mm[1][0] * Mm[2][2] - Mm[1][2] * Mm[2][0])
        + Mm[0][2] * (Mm[1][0] * Mm[2][1] - Mm[1][1] * Mm[2][0])) % p
target = (-detM) * inv(4) % p
print(f"   κ mod p = {kap},  -det(M)/4 mod p = {target}  (det M mod p = {detM})  ->  {'EQUAL' if kap == target else 'DIFFERENT'}")
print(f"   λ=1 identity (c-2b1)+κ ≡ 0: {(c - 2 * b1 + kap) % p == 0};  ψ2(x7E1²) ≡ 0: {bil(psis[1], E1, E1) == 0};"
      f"  ψ1(x7E2²) ≡ 0: {bil(psis[0], E2, E2) == 0}")
