"""EXACT randomized identity test (mod p, coefficients uniform in F_p) of the n = 8 obstruction formula.
f = Σ_{i,j<3} x_i x_{3+j} L_ij(x0..x7) + x8 Q8 + x9 Q9,  Π1 = V(x0,x1,x2,x8,x9), Π2 = V(x3,x4,x5,x8,x9), ℓ = span(e6,e7).
φ_j: AG null functional on S_5 normalised by Res[Jac] = 2^5;  ψ_j: (Z) ψ_j = 0 on I(Π_j)^2 + Griffiths (pole 6, factor 1/5),
from a random full-rank subsystem, then checked on extra equations;  E1,E2: φ1(P E1) = <J,P|ℓ>, φ2(P E1) = 0 (and sym.);
κ_P = ψ_δ(P A_λ^2)/(λ(λ-1)) for P ∈ I(Π1∪Π2)_2 compared with the closed formula (Conjecture E).
usage: python3 exact_n8_identity.py PRIME SEED"""
import numpy as np, itertools, sys, sympy as sp
from math import comb
p, seed = int(sys.argv[1]), int(sys.argv[2])
inv = lambda a: pow(int(a) % p, p - 2, p)
rng = np.random.default_rng(seed); R = lambda: int(rng.integers(0, p))
N = 10
def mons(D, n=N):
    if n == 1: return [(D,)]
    return [(e,) + r for e in range(D, -1, -1) for r in mons(D - e, n - 1)]
B = {d: mons(d) for d in range(9)}; IDX = {d: {m: i for i, m in enumerate(B[d])} for d in B}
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
def pdiff(a, k):
    return {add(e, tuple(-int(j == k) for j in range(N))): c * e[k] % p for e, c in a.items() if e[k]}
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
def mdot(A, v):        # exact (A @ v) mod p for int64 arrays
    return (A.astype(object) @ v.astype(object)) % p

Lc = [[[R() for k in range(8)] for j in range(3)] for i in range(3)]
Q8 = {m: R() for m in B[2]}; Q9 = {m: R() for m in B[2]}
L = [[{U(k): Lc[i][j][k] for k in range(8)} for j in range(3)] for i in range(3)]
f = padd(pmul({U(8): 1}, Q8), pmul({U(9): 1}, Q9))
h1 = [{} for _ in range(3)]; h2 = [{} for _ in range(3)]
for i in range(3):
    for j in range(3):
        f = padd(f, pmul(pmul({U(i): 1}, {U(3 + j): 1}), L[i][j]))
        h1[i] = padd(h1[i], pmul({U(3 + j): 1}, L[i][j])); h2[j] = padd(h2[j], pmul({U(i): 1}, L[i][j]))
forms = [(0, 1, 2, 8, 9), (3, 4, 5, 8, 9)]; hs = [h1 + [Q8, Q9], h2 + [Q8, Q9]]

def det_poly(Mx):
    if len(Mx) == 1: return Mx[0][0]
    out = {}
    for j in range(len(Mx)):
        out = padd(out, pmul(Mx[0][j], det_poly([row[:j] + row[j + 1:] for row in Mx[1:]])), (-1) ** j)
    return out
def functional(j):
    comp = [v for v in range(N) if v not in forms[j]]
    Bc = mons(5, 5); ic = {m: i for i, m in enumerate(Bc)}
    def red(P):          # restrict to complementary variables (forms set to 0)
        out = {}
        for e, c in P.items():
            if all(e[v] == 0 for v in forms[j]): out[tuple(e[v] for v in comp)] = c
        return out
    rows = []
    for hh in hs[j]:
        hr = red(hh)
        for m in mons(3, 5):
            v = np.zeros(len(Bc), dtype=np.int64)
            for e, c in hr.items(): v[ic[tuple(a + b for a, b in zip(e, m))]] = c
            rows.append(v)
    Rr, piv = rref(np.array(rows)); free = [c for c in range(len(Bc)) if c not in piv]
    assert len(free) == 1, f"socle dim {len(free)}"
    phic = np.zeros(len(Bc), dtype=np.int64); phic[free[0]] = 1
    for r, c in enumerate(piv): phic[c] = (-Rr[r, free[0]]) % p
    phi = np.zeros(len(B[5]), dtype=np.int64)
    for mc, val in zip(Bc, phic):
        e = [0] * N
        for v, a in zip(comp, mc): e[v] = a
        phi[IDX[5][tuple(e)]] = val
    Jm = det_poly([[pdiff(hh, c) for c in comp] for hh in hs[j]])
    sign = (-1) ** (sum(range(5)) + sum(forms[j]))
    val = sum(int(phi[IDX[5][e]]) * int(c) for e, c in Jm.items()) % p * sign % p
    return phi * (32 * inv(val) % p) % p
phi = [functional(0), functional(1)]

df = [pdiff(f, k) for k in range(N)]
def solve_psi(j):
    supp = [g for g in B[8] if sum(g[v] for v in forms[j]) <= 1]; col = {g: c for c, g in enumerate(supp)}
    pairs = [(k, a) for k in range(N) for a in B[6] if sum(a[v] for v in forms[j]) <= 1]   # only these touch supp
    pick = range(len(pairs))                      # all nontrivial Griffiths equations
    rows = []
    for t in pick:
        k, a = pairs[t]
        row = np.zeros(len(supp) + 1, dtype=np.int64)
        for e, c in df[k].items():
            g = add(e, a)
            if g in col: row[col[g]] = (row[col[g]] + c) % p
        if a[k]:
            aa = list(a); aa[k] -= 1; row[-1] = inv(5) * a[k] % p * phi[j][IDX[5][tuple(aa)]] % p
        rows.append(row)
    rows = np.array(rows)
    Rr, piv = rref(rows)
    consistent = len(supp) not in piv
    assert len([c for c in piv if c < len(supp)]) == len(supp), f"rank {len(piv)} / {len(supp)}"
    sol = np.zeros(len(supp), dtype=np.int64)
    for r, c in enumerate(piv):
        if c < len(supp): sol[c] = Rr[r, -1]
    psi = {g: int(sol[c]) for g, c in col.items() if sol[c]}
    return psi, (0 if consistent else 1), len(rows)
psis = []
for j in range(2):
    ps, bad, nr = solve_psi(j); psis.append(ps)
    print(f"[p={p} seed={seed}] Π{j+1}: ψ unique from {nr} Griffiths equations; system {'consistent' if not bad else 'INCONSISTENT'}", flush=True)

# binary data on ℓ (s = x6, u = x7)
s, u = sp.symbols("s u")
Mt = sp.Matrix(3, 3, lambda i, j: Lc[i][j][6] * s + Lc[i][j][7] * u)
bq = lambda Q: Q[tuple(2 * int(k == 6) for k in range(N))] * s**2 + Q[tuple(int(k in (6, 7)) for k in range(N))] * s * u + Q[tuple(2 * int(k == 7) for k in range(N))] * u**2
q8, q9 = sp.expand(bq(Q8)), sp.expand(bq(Q9))
Jb = sp.expand(sp.diff(q8, s) * sp.diff(q9, u) - sp.diff(q8, u) * sp.diff(q9, s))
cf = lambda F, d: [sp.Poly(F, s, u).coeff_monomial(s**(d - k) * u**k) for k in range(d + 1)]
def pair(F, G, d):
    a, b = cf(F, d), cf(G, d)
    return sum(sp.Rational((-1) ** k, comb(d, k)) * a[k] * b[d - k] for k in range(d + 1))
A_, B_, C_ = cf(Jb, 2)
modp = lambda x: int(sp.Rational(x).p % p) * inv(sp.Rational(x).q) % p
# E1, E2 with  φ1(P E1) = <J, P|ℓ>,  φ2(P E1) = 0   (and symmetric)
D = [np.array([[phi[jj][IDX[5][add(P, Am)]] for Am in B[3]] for P in B[2]], dtype=np.int64) for jj in range(2)]
Fv = np.zeros(len(B[2]), dtype=np.int64)
Fv[IDX[2][tuple(2 * int(k == 6) for k in range(N))]] = modp(C_)
Fv[IDX[2][tuple(int(k in (6, 7)) for k in range(N))]] = modp(-B_ / 2)
Fv[IDX[2][tuple(2 * int(k == 7) for k in range(N))]] = modp(A_)
Z = np.zeros(len(B[2]), dtype=np.int64)
def solveE(top, rhs):
    Rr, piv = rref(np.concatenate([np.vstack(top), rhs[:, None]], 1))
    ok = len(B[3]) not in piv
    E = np.zeros(len(B[3]), dtype=np.int64)
    for r, c in enumerate(piv):
        if c < len(B[3]): E[c] = Rr[r, -1]
    return E, ok
E1, ok1 = solveE([D[0], D[1]], np.concatenate([Fv, Z]))
E2, ok2 = solveE([D[0], D[1]], np.concatenate([Z, Fv]))
print(f"   E-systems consistent (i.e. φ1(P E1) = φ2(P E2) = <J,P|ℓ> holds): {ok1 and ok2}", flush=True)
def A2(Ea, Eb):
    out = {}
    for ia, ca in enumerate(Ea):
        if not ca: continue
        for ib, cb in enumerate(Eb):
            if cb:
                e = add(B[3][ia], B[3][ib]); out[e] = (out.get(e, 0) + int(ca) * int(cb)) % p
    return out
def apply(ps, P, poly):
    return sum(ps.get(add(P, e), 0) * c for e, c in poly.items()) % p
coker = sorted({tuple(int(k == v) + int(k == w) for k in range(N)) for v in (8, 9) for w in range(N)} |
               {tuple(int(k == i) + int(k == 3 + j) for k in range(N)) for i in range(3) for j in range(3)})
kap = {}
for lam in (-1, 2):
    A = (lam * E1 - E2) % p; AA = A2(A, A); div = inv(lam * (lam - 1))
    kap[lam] = {P: (apply(psis[0], P, AA) + lam * apply(psis[1], P, AA)) % p * div % p for P in coker}
lam_ok = all(kap[-1][P] == kap[2][P] for P in coker)
# closed formula
C3 = sp.expand(Mt.det()); adj = Mt.adjugate()
tv = lambda F, G, k: sp.expand(sum((-1) ** i * comb(k, i) * sp.diff(F, s, k - i, u, i) * sp.diff(G, s, i, u, k - i) for i in range(k + 1)))
disc = B_**2 - 4 * A_ * C_
pred = {}
for i in range(3):
    for j in range(3):
        pred[tuple(int(k == i) + int(k == 3 + j) for k in range(N))] = -sp.Rational(1, 40) * disc * pair(Jb, adj[j, i], 2)
W = lambda q: sp.expand(sp.Rational(1, 96) * tv(Jb, Jb, 2) * tv(C3, q, 2) + sp.Rational(1, 240) * tv(tv(C3, Jb, 1), tv(Jb, q, 1), 2))
def linpair(V, m):
    P = sp.Poly(V, s, u); return -P.coeff_monomial(u) if m == 6 else P.coeff_monomial(s)
for m in (6, 7):
    pred[tuple(int(k == 8) + int(k == m) for k in range(N))] = -linpair(W(q9), m)
    pred[tuple(int(k == 9) + int(k == m) for k in range(N))] = linpair(W(q8), m)
mism = [P for P in coker if kap[-1][P] != modp(pred.get(P, 0))]
nz = sum(1 for P in coker if kap[-1][P])
print(f"   λ-structure II = λ(λ-1)κ (λ=-1 vs 2): {lam_ok};  nonzero components {nz}/28;  "
      f"mismatches with the closed formula: {len(mism)}  ->  {'EQUAL' if not mism else 'DIFFERENT'}", flush=True)
