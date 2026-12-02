"""Cubic sixfolds containing two 3-planes Π1, Π2 in configuration m = -1 (disjoint), 0 (point), 1 (line).
T_X NL(Π1 + λΠ2) = {A ∈ S_3 : (φ1 + λφ2)(x_m A) = 0}, φ_i = AG functional of Π_i (I(Π_i)_4 + J_4 has codim 1).
Prints codim T NL for several λ (8 = smooth typical = V_Z itself; 7 = extra direction). usage: python3 disjoint_planes.py m SEED"""
import numpy as np, itertools, sys
p = 2147483647; inv = lambda a: pow(int(a) % p, p - 2, p)
mconf = int(sys.argv[1]); seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
rng = np.random.default_rng(seed); N = 8
def mons(D): return [m for m in itertools.product(range(D + 1), repeat=N) if sum(m) == D]
B = {d: mons(d) for d in range(5)}; IDX = {d: {m: i for i, m in enumerate(B[d])} for d in B}
add = lambda a, b: tuple(x + y for x, y in zip(a, b)); U = lambda i: tuple(int(j == i) for j in range(N))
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
rank = lambda A: len(rref(A)[1])
# planes as coordinate subspaces: Π = {x_i = 0, i ∈ K}
if mconf == -1: K1, K2 = [0, 1, 2, 3], [4, 5, 6, 7]
elif mconf == 0: K1, K2 = [0, 1, 2, 7], [3, 4, 5, 7]          # meet at e6
elif mconf == 1: K1, K2 = [0, 1, 6, 7], [2, 3, 6, 7]          # meet along the line <e4, e5>
# cubic containing both: random combination of monomials vanishing on both planes
cub = [m for m in B[3] if any(m[i] for i in K1) and any(m[i] for i in K2)]
f = {m: int(rng.integers(1, p)) for m in cub}
# random linear change of coordinates to make X general in V_Z is not needed: f is general in I(Π1∪Π2)_3
df = [{add(e, tuple(-int(j == k) for j in range(N))): c * e[k] % p for e, c in f.items() if e[k]} for k in range(N)]
def vec(P, d):
    v = np.zeros(len(B[d]), dtype=object)
    for e, c in P.items(): v[IDX[d][e]] = (v[IDX[d][e]] + c) % p
    return v
J4 = [vec({add(e, m): c for e, c in d.items()}, 4) for d in df for m in B[2]]
def ag(K):
    I4 = [vec({m: 1}, 4) for m in B[4] if any(m[i] for i in K)]
    R, piv = rref(np.array(I4 + J4, dtype=object))
    assert len(B[4]) - len(piv) == 1
    free = [c for c in range(len(B[4])) if c not in piv][0]
    phi = np.zeros(len(B[4]), dtype=object); phi[free] = 1
    for r, c in enumerate(piv): phi[c] = (-R[r, free]) % p
    return phi
phi1, phi2 = ag(K1), ag(K2)
T = lambda phi: np.array([[phi[IDX[4][add(U(m), a)]] for a in B[3]] for m in range(N)], dtype=object)
T1, T2 = T(phi1), T(phi2)
print(f"m = {mconf}, seed {seed}: codim T NL(Π1) = {rank(T1)}, codim T V_Z = rank[T1;T2] = {rank(np.vstack([T1, T2]))}")
for lam in [1, -1, 2, 3, p - 2, 5]:
    print(f"   λ = {lam if lam < p // 2 else lam - p}: codim T NL(Π1 + λΠ2) = {rank((T1 + lam * T2) % p)}")
