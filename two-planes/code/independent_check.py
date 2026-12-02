"""INDEPENDENT confirmation at random integer cubic sixfolds (no Fermat point, no Taylor series, no M–V formula).
X: f = Σ_{i<3, j<3} x_i x_{3+j} L_ij(x0..x6) + x7 Q7,  Π1 = V(x0,x1,x2,x7), Π2 = V(x3,x4,x5,x7), p = e6.
pole-4 functionals φ_j : Artin–Gorenstein residue (ag_locus).
pole-5 functionals ψ_j : determined by two facts
   (Z) ψ_j vanishes on I(Π_j)^2_7   [Φ_j(f + s a + t a') ≡ 0 for a, a' ∈ I(Π_j)_3, mixed 2nd derivative]
   (G) Griffiths:  ψ_j(Σ C_k ∂_k f) = 1/4 φ_j(Σ ∂_k C_k)
   solved as an overdetermined linear system (consistency + uniqueness are checked).
Then  II(λ) = ψ_δ(x7 A_λ²),  A_λ = λE1 - E2,  κ = ψ1(x7E1²) - 2ψ2(x7E1E2);  det M = det(L_ij(e6)).
usage: python3 independent_check.py SEED MODE   (MODE: generic | degM)"""
import numpy as np, sys
from ag_locus import AG, Poly, lin, monos

seed, mode = int(sys.argv[1]), sys.argv[2]
rng = np.random.default_rng(seed)
N, sigma = 8, 4
ag = AG(N, sigma)
X = lambda i: lin(N, [1 if j == i else 0 for j in range(N)])
Lint = rng.integers(-4, 5, size=(3, 3, 7))
if mode == "degM":                       # tangent cone at p degenerate: rank M = 2
    Lint[2, :, 6] = Lint[0, :, 6] + Lint[1, :, 6]
Q7 = {m: complex(int(rng.integers(-4, 5))) for m in monos(N, 2)}
M = Lint[:, :, 6].astype(float)
L = [[lin(N, list(Lint[i, j]) + [0]) for j in range(3)] for i in range(3)]
f = {}
for i in range(3):
    for j in range(3):
        f = Poly.add(f, Poly.mul(Poly.mul(X(i), X(3 + j)), L[i][j]))
f = Poly.add(f, Poly.mul(X(7), Q7))
h1 = [{} for _ in range(3)]; h2 = [{} for _ in range(3)]
for i in range(3):
    for j in range(3):
        h1[i] = Poly.add(h1[i], Poly.mul(X(3 + j), L[i][j])); h2[j] = Poly.add(h2[j], Poly.mul(X(i), L[i][j]))
phi = [ag.functional([X(0), X(1), X(2), X(7)], h1 + [Q7]), ag.functional([X(3), X(4), X(5), X(7)], h2 + [Q7])]
forms = [(0, 1, 2, 7), (3, 4, 5, 7)]

m7, i7 = ag.B(7); m4, i4 = ag.B(4); m5, _ = ag.B(5); m3, i3 = ag.B(3)
df = [Poly.diff(f, k) for k in range(N)]


def solve_psi(j):
    supp = [g for g in m7 if sum(g[v] for v in forms[j]) <= 1]          # (Z): zero elsewhere
    col = {g: c for c, g in enumerate(supp)}
    rows, rhs = [], []
    for k in range(N):
        for a in m5:
            row = np.zeros(len(supp), complex)
            for e, c in df[k].items():
                g = tuple(x + y for x, y in zip(e, a))
                if g in col: row[col[g]] += c
            if a[k]:
                aa = list(a); aa[k] -= 1
                val = 0.25 * a[k] * phi[j][i4[tuple(aa)]]
            else:
                val = 0.0
            rows.append(row); rhs.append(val)
    A = np.array(rows); b = np.array(rhs)
    sol, *_ = np.linalg.lstsq(A, b, rcond=None)
    sv = np.linalg.svd(A, compute_uv=False)
    rk = int((sv > 1e-10 * sv[0]).sum())
    resid = np.linalg.norm(A @ sol - b) / np.linalg.norm(b)
    psi = np.zeros(len(m7), complex)
    for g, c in col.items(): psi[i7[g]] = sol[c]
    return psi, rk, len(supp), resid


psis = []
for j in range(2):
    psi, rk, ns, res = solve_psi(j)
    psis.append(psi)
    print(f"seed {seed} [{mode}] Π{j+1}: ψ unknowns {ns}, rank {rk} ({'unique' if rk == ns else 'NOT unique'}), "
          f"consistency residual {res:.1e}")

# bilinear ψ(x7 · A · B) on S_3 × S_3
T = np.zeros((len(m3), len(m3)), dtype=int)
for a, ea in enumerate(m3):
    for b, eb in enumerate(m3):
        g = tuple(x + y for x, y in zip(ea, eb)); g = g[:7] + (g[7] + 1,)
        T[a, b] = i7[g]
bil = lambda psi, A, B: A @ psi[T] @ B

C = [ag.tangent_conditions(phi[j], 3) for j in range(2)]                # rows: φ_j(A x_m)
S = np.vstack(C)
e6 = np.zeros(N); e6[ag.B(1)[0].index(tuple(int(j == 6) for j in range(N)))] = 1   # row of x6
E1 = np.linalg.lstsq(S, np.concatenate([e6, np.zeros(N)]), rcond=None)[0]
E2 = np.linalg.lstsq(S, np.concatenate([np.zeros(N), e6]), rcond=None)[0]
u, s, vh = np.linalg.svd(S); TVZ = vh[int((s > 1e-9 * s[0]).sum()):].conj()     # T V_Z = ker S
print(f"   dim T V_Z = {TVZ.shape[0]} (expect 112),  residuals |S E1 - rhs| = {np.abs(S @ E1 - np.concatenate([e6, 0*e6])).max():.1e}")

def kappa(E1, E2):
    a = bil(psis[0], E1, E1); b1 = bil(psis[0], E1, E2); b2 = bil(psis[1], E1, E2); c = bil(psis[1], E2, E2)
    return a, b1, b2, c
a, b1, b2, c = kappa(E1, E2)
kap, kap2 = a - 2 * b2, c - 2 * b1
scale = max(abs(a), abs(b1), abs(b2), abs(c))
print(f"   κ = {kap.real:+.6e}   |κ|/scale = {abs(kap)/scale:.2e}   λ=1 identity |κ + (c-2b1)|/scale = {abs(kap + kap2)/scale:.1e}")
print(f"   single-cycle identities: |ψ2(x7E1²)|/scale = {abs(bil(psis[1], E1, E1))/scale:.1e}, "
      f"|ψ1(x7E2²)|/scale = {abs(bil(psis[0], E2, E2))/scale:.1e}")
U1 = TVZ.T @ rng.normal(size=TVZ.shape[0]); U2 = TVZ.T @ rng.normal(size=TVZ.shape[0])
U1 *= np.linalg.norm(E1) / np.linalg.norm(U1); U2 *= np.linalg.norm(E2) / np.linalg.norm(U2)
k_shift = kappa(E1 + U1, E2 + U2); k_shift = k_shift[0] - 2 * k_shift[2]
print(f"   well-defined mod T V_Z: |κ(E+u) - κ(E)|/scale = {abs(k_shift - kap)/scale:.1e}")
for lam in [1, -1, 2, 0.5, -3]:
    A = lam * E1 - E2
    II = bil(psis[0] + lam * psis[1], A, A)
    pred = lam * (lam - 1) * kap
    print(f"   λ={lam:>4}: II = {II.real:+.6e}   II / (λ(λ-1)κ) = {(II / pred).real if abs(pred) > 1e-12 * scale else float('nan'):.6f}")
print(f"   det M = {np.linalg.det(M):+.3f}    κ / det M = {(kap / np.linalg.det(M)).real if abs(np.linalg.det(M)) > 1e-9 else float('nan'):+.6e}")
