"""INDEPENDENT confirmation for n = 8 at random integer cubic eightfolds (no Fermat, no series).
f = Σ_{i,j<3} x_i x_{3+j} L_ij(x0..x7) + x8 Q8 + x9 Q9 ;  Π1 = V(x0,x1,x2,x8,x9), Π2 = V(x3,x4,x5,x8,x9),
Π1 ∩ Π2 = line span(e6, e7).   Equations of the Hodge locus: Φ_P = ∫ Res(P Ω/f^4), P ∈ S_2.
φ_j (pole 5 on S_5): Artin–Gorenstein null functional, normalised by Res[Jac] = 2^5.
ψ_j (pole 6 on S_8): (Z) ψ_j = 0 on I(Π_j)^2_8 ; (G) ψ_j(Σ C_k ∂_k f) = 1/5 φ_j(Σ ∂_k C_k).
Obstruction vector: II(λ)_P = ψ_δ(P A_λ²), P ∈ I(Π1 ∪ Π2)_2 (spans coker), A_λ = λE1 - E2.
usage: python3 independent_check_n8.py SEED"""
import numpy as np, sys, itertools
from ag_locus import AG, Poly, lin, monos, det_poly

seed = int(sys.argv[1]); rng = np.random.default_rng(seed)
N, sigma = 10, 5
ag = AG(N, sigma)
def _fast_monos(D, n=N):
    if n == 1: return [(D,)]
    return [(e,) + rest for e in range(D, -1, -1) for rest in _fast_monos(D - e, n - 1)]
def _B(deg, _cache={}):
    if deg not in _cache:
        mm = sorted(_fast_monos(deg)); _cache[deg] = (mm, {m: i for i, m in enumerate(mm)})
    return _cache[deg]
ag.B = _B                                   # efficient monomial bases (itertools.product is 9^10 at degree 8)
monos = lambda n_, d_: _fast_monos(d_, n_)
X = lambda i: lin(N, [1 if j == i else 0 for j in range(N)])
Lint = rng.integers(-4, 5, size=(3, 3, 8))
import os
MODE = os.environ.get("MODE", "generic")
if MODE == "degpencil":     # det(s M6 + u M7) ≡ 0 : third rows = first + second for both x6- and x7-coefficients
    Lint[2, :, 6] = Lint[0, :, 6] + Lint[1, :, 6]; Lint[2, :, 7] = Lint[0, :, 7] + Lint[1, :, 7]
if MODE == "degpoint":      # det(s M6 + u M7) has a root at (s,u) = (1,0): M6 singular only
    Lint[2, :, 6] = Lint[0, :, 6] + Lint[1, :, 6]
Q8 = {m: complex(int(rng.integers(-4, 5))) for m in monos(N, 2)}
Q9 = {m: complex(int(rng.integers(-4, 5))) for m in monos(N, 2)}
if os.environ.get("QSCALE"):
    c_ = int(os.environ["QSCALE"]); Q8 = {m: c_ * v for m, v in Q8.items()}; Q9 = {m: c_ * v for m, v in Q9.items()}
    print("SCALED Q8,Q9 by", c_, flush=True)
if os.environ.get("LPERT"):
    i_, j_, k_, dv_ = [int(t) for t in os.environ["LPERT"].split(",")]; Lint[i_, j_, k_] += dv_
    print("PERTURBED L", (i_, j_, k_), "by", dv_, flush=True)
PERT = os.environ.get("PERT", "")          # e.g. "8:0,6:+2"  -> add 2 to the coefficient of x0*x6 in Q8
if PERT:
    which, mono, dv = PERT.split(":"); idxs = [int(t) for t in mono.split(",")]
    e = [0] * N
    for t in idxs: e[t] += 1
    Q = Q8 if which == "8" else Q9; Q[tuple(e)] = Q.get(tuple(e), 0) + complex(int(dv))
    print("PERTURBED Q" + which, tuple(e), "by", dv, flush=True)
L = [[lin(N, list(Lint[i, j]) + [0, 0]) for j in range(3)] for i in range(3)]
f = Poly.add(Poly.mul(X(8), Q8), Poly.mul(X(9), Q9))
h1 = [{} for _ in range(3)]; h2 = [{} for _ in range(3)]
for i in range(3):
    for j in range(3):
        f = Poly.add(f, Poly.mul(Poly.mul(X(i), X(3 + j)), L[i][j]))
        h1[i] = Poly.add(h1[i], Poly.mul(X(3 + j), L[i][j])); h2[j] = Poly.add(h2[j], Poly.mul(X(i), L[i][j]))
forms = [(0, 1, 2, 8, 9), (3, 4, 5, 8, 9)]
hs = [h1 + [Q8, Q9], h2 + [Q8, Q9]]

def functional(j):
    gs = [X(v) for v in forms[j]]
    rows = []
    for pp in gs + hs[j]: rows += ag.multiples(pp, sigma)
    _, sv, vh = np.linalg.svd(np.array(rows))
    assert vh.shape[0] - int((sv > 1e-9 * sv[0]).sum()) == 1
    phi = vh[-1].conj()
    # Jacobian of (g, h): five constant unit rows -> ± det of the 5x5 minor on the complementary columns
    comp = [c for c in range(N) if c not in forms[j]]
    minor = [[Poly.diff(hh, c) for c in comp] for hh in hs[j]]
    Jm = det_poly(minor)
    # sign of the Laplace expansion, checked numerically at a random point
    pt = rng.normal(size=N)
    full = np.zeros((N, N))
    for r, v in enumerate(forms[j]): full[r, v] = 1.0
    for r, hh in enumerate(hs[j]):
        for c in range(N):
            full[5 + r, c] = sum(co.real * np.prod(pt ** np.array(e)) for e, co in Poly.diff(hh, c).items())
    mval = sum(co.real * np.prod(pt ** np.array(e)) for e, co in Jm.items())
    sgn = np.sign(np.linalg.det(full) / mval)
    val = phi @ ag.vec(Jm, sigma) * sgn
    return phi * (2 ** 5 / val)
phi = [functional(0), functional(1)]

m8, i8 = ag.B(8); m5, i5 = ag.B(5); m6, _ = ag.B(6); m3, i3 = ag.B(3); m2, i2 = ag.B(2)
df = [Poly.diff(f, k) for k in range(N)]

def solve_psi(j, chunk=4000):
    """ALL Griffiths equations (k, a ∈ S_6), accumulated as normal equations in chunks."""
    supp = [g for g in m8 if sum(g[v] for v in forms[j]) <= 1]
    col = {g: c for c, g in enumerate(supp)}
    allpairs = [(k, a) for k in range(N) for a in m6]
    def rows_of(pairs):
        A = np.zeros((len(pairs), len(supp))); b = np.zeros(len(pairs))
        for r, (k, a) in enumerate(pairs):
            for e, c in df[k].items():
                g = tuple(x + y for x, y in zip(e, a))
                cc = col.get(g)
                if cc is not None: A[r, cc] += c.real
            if a[k]:
                aa = list(a); aa[k] -= 1; b[r] = 0.2 * a[k] * phi[j][i5[tuple(aa)]].real
        return A, b
    AtA = np.zeros((len(supp), len(supp))); Atb = np.zeros(len(supp)); bb = 0.0
    for s0 in range(0, len(allpairs), chunk):
        A, b = rows_of(allpairs[s0:s0 + chunk])
        AtA += A.T @ A; Atb += A.T @ b; bb += b @ b
    w, V = np.linalg.eigh(AtA)
    rk = int((w > 1e-14 * w.max()).sum())            # keep every direction above float noise
    solve_n = lambda r: V @ ((V.T @ r) / w)
    sol = solve_n(Atb)
    for it in range(4):                               # iterative refinement on the true residual
        r_At = np.zeros(len(supp)); res2 = 0.0
        for s0 in range(0, len(allpairs), chunk):
            A, b = rows_of(allpairs[s0:s0 + chunk]); rr = b - A @ sol
            r_At += A.T @ rr; res2 += rr @ rr
        print(f"      Π{j+1} refinement {it}: relative residual {np.sqrt(res2 / bb):.1e}", flush=True)
        sol = sol + solve_n(r_At)
    res2 = 0.0
    for s0 in range(0, len(allpairs), chunk):
        A, b = rows_of(allpairs[s0:s0 + chunk]); res2 += np.sum((A @ sol - b) ** 2)
    psi = np.zeros(len(m8))
    for g, c in col.items(): psi[i8[g]] = sol[c]
    return psi, rk, len(supp), np.sqrt(res2 / bb), w

psis = []
print("MODE", MODE, flush=True)
for j in range(2):
    psi, rk, ns, res, w = solve_psi(j)
    psis.append(psi)
    print(f"seed {seed} Π{j+1}: ψ unknowns {ns}, rank {rk} ({'unique' if rk == ns else 'NOT unique'}) using all "
          f"{N * len(m6)} equations, consistency residual {res:.1e}, smallest eigenvalues {np.sort(w)[:3] / w.max()}", flush=True)

phis_r = [p.real for p in phi]
def tangent(ph):           # rows P ∈ S_2 : A -> φ(P A)
    Mx = np.zeros((len(m2), len(m3)))
    for r, P in enumerate(m2):
        for c, A in enumerate(m3):
            Mx[r, c] = ph[i5[tuple(x + y for x, y in zip(P, A))]]
    return Mx
D1, D2 = tangent(phis_r[0]), tangent(phis_r[1])
rk = lambda Mx: int((np.linalg.svd(Mx, compute_uv=False) > 1e-9 * np.abs(Mx).max()).sum())
print(f"   rank dΦ1 = {rk(D1)} (expect 10), rank [dΦ1; dΦ2] = {rk(np.vstack([D1, D2]))} (expect 20), "
      f"rank dΦ_λ (λ=-1, 2) = {rk(D1 - D2)}, {rk(D1 + 2 * D2)} (expect 19)")
# (E1, E2): D2 E1 = 0, D1 E2 = 0, D1 E1 = D2 E2  ; solution space = TVZ x TVZ + one extra direction
Z = np.zeros_like(D1)
Big = np.block([[D2, Z], [Z, D1], [D1, -D2]])
_, s, vh = np.linalg.svd(Big); null = vh[int((s > 1e-9 * s[0]).sum()):]
S = np.vstack([D1, D2]); _, s2, vh2 = np.linalg.svd(S); TVZ = vh2[int((s2 > 1e-9 * s2[0]).sum()):]
proj = null - (null @ np.kron(np.eye(2), TVZ.T @ TVZ).T)          # remove TVZ x TVZ components
u_, s3, vh3 = np.linalg.svd(proj)
E = vh3[0]; E1, E2 = E[:len(m3)], E[len(m3):]
print(f"   pair space dim = {null.shape[0]} (expect 2·dim TVZ + 1 = {2 * TVZ.shape[0] + 1}), extra direction gap {s3[1]/s3[0]:.1e}")

def prod_idx(P):           # index table of P·m_a·m_b in S_8
    T = np.zeros((len(m3), len(m3)), dtype=int)
    for a, ea in enumerate(m3):
        for b, eb in enumerate(m3):
            T[a, b] = i8[tuple(x + y + z for x, y, z in zip(P, ea, eb))]
    return T
# coker spanned by I(Π1∪Π2)_2 = (x8, x9)·S_1 + span(x_i x_{3+j})
coker = []
for v in (8, 9):
    for u in range(N):
        e = [0] * N; e[v] += 1; e[u] += 1; coker.append(tuple(e))
for i in range(3):
    for j in range(3):
        e = [0] * N; e[i] += 1; e[3 + j] += 1; coker.append(tuple(e))
coker = sorted(set(coker))
Ts = [prod_idx(P) for P in coker]
cok_rows = np.array([D1[i2[P]] + 0 * D2[i2[P]] for P in coker])
print(f"   coker check: max |φ_δ(P·S_3)| for P in I(Π1∪Π2)_2 = {max(np.abs(D1[i2[P]]).max() + np.abs(D2[i2[P]]).max() for P in coker):.1e}")
def II(lam):
    A = lam * E1 - E2; psi = psis[0] + lam * psis[1]
    return np.array([A @ psi[T] @ A for T in Ts])
ref = np.abs(np.array([E1 @ psis[0][T] @ E1 for T in Ts])).max()
kvec = II(-1) / ((-1) * (-1 - 1))
for lam in [1, -1, 2, 0.5, -3]:
    v = II(lam)
    rel = np.abs(v - lam * (lam - 1) * kvec).max() / max(np.abs(kvec).max(), 1e-300)
    print(f"   λ={lam:>4}: max|II_P| / ref = {np.abs(v).max()/ref:.3e}   nonzero comps = {(np.abs(v) > 1e-8 * ref).sum()}/{len(coker)}"
          f"   |II - λ(λ-1)κ⃗| / |κ⃗| = {rel:.1e}")
# well-definedness mod T V_Z
U1 = TVZ.T @ rng.normal(size=TVZ.shape[0]); U1 *= np.linalg.norm(E1) / np.linalg.norm(U1)
A = -1 * (E1 + U1) - E2; psi = psis[0] - psis[1]
v2 = np.array([A @ psi[T] @ A for T in Ts])
print(f"   well-defined mod T V_Z: |II(E1+u) - II(E1)| / |II| = {np.abs(v2 - II(-1)).max() / np.abs(II(-1)).max():.1e}")

# ---- law exploration: obstruction components vs. the binary cubic det(s M6 + u M7)
import sympy as sp
sv, uv = sp.symbols("s u")
M6 = sp.Matrix(3, 3, lambda i, j: int(Lint[i, j, 6])); M7 = sp.Matrix(3, 3, lambda i, j: int(Lint[i, j, 7]))
cub = sp.Poly(sp.expand((sv * M6 + uv * M7).det()), sv, uv)
coeffs = [cub.coeff_monomial(sv**(3 - k) * uv**k) for k in range(4)]
print("   binary cubic det(s M6 + u M7) coefficients [s^3, s^2u, su^2, u^3]:", coeffs)
# the common functional F(P) = φ1(P E1) = φ2(P E2) on quadrics (n=6 analogue: evaluation at the node p)
Fv = D1 @ E1; Fv2 = D2 @ E2
print("   |φ1(P E1) - φ2(P E2)| max:", f"{np.abs(Fv - Fv2).max() / np.abs(Fv).max():.1e}")
for P, val in zip(m2, Fv):
    if abs(val) > 1e-8 * np.abs(Fv).max():
        print("     F(", "·".join(f"x{i}" + ("" if e == 1 else f"^{e}") for i, e in enumerate(P) if e), f") = {val:+.6e}")
# binary data on the line ℓ = span(e6, e7):  q8 = Q8|ℓ, q9 = Q9|ℓ, Jacobian J = ∂(q8,q9)/∂(s,u)
def binq(Q):
    return [Q.get(tuple(2 * int(k == 6) for k in range(N)), 0).real, Q.get(tuple(int(k in (6, 7)) for k in range(N)), 0).real,
            Q.get(tuple(2 * int(k == 7) for k in range(N)), 0).real]           # [s^2, su, u^2]
q8, q9 = sp.Poly(sum(c * m for c, m in zip(binq(Q8), [sv**2, sv*uv, uv**2])), sv, uv), sp.Poly(sum(c * m for c, m in zip(binq(Q9), [sv**2, sv*uv, uv**2])), sv, uv)
J = sp.Poly(sp.expand(sp.diff(q8.as_expr(), sv) * sp.diff(q9.as_expr(), uv) - sp.diff(q8.as_expr(), uv) * sp.diff(q9.as_expr(), sv)), sv, uv)
A_, B_, C_ = [float(J.coeff_monomial(m)) for m in (sv**2, sv*uv, uv**2)]
apolar = np.array([C_, -B_ / 2, A_])                     # functional P=(s^2,su,u^2) -> <J, P>
Fl = np.array([Fv[i2[tuple(2 * int(k == 6) for k in range(N))]], Fv[i2[tuple(int(k in (6, 7)) for k in range(N))]], Fv[i2[tuple(2 * int(k == 7) for k in range(N))]]])
print("   q8|ℓ =", binq(Q8), " q9|ℓ =", binq(Q9), " J =", [A_, B_, C_])
print("   F on (s^2, su, u^2):", Fl / Fl[np.argmax(np.abs(Fl))], "  apolar(J):", apolar / apolar[np.argmax(np.abs(Fl))])
scale = (apolar @ Fl) / (Fl @ Fl)                        # rescale E so that F = apolar(J)  (canonical normalisation)
print(f"   F ∝ apolar(J)?  residual {np.abs(scale * Fl - apolar).max() / np.abs(apolar).max():.1e}")
v = II(-1) / 2.0 * scale ** 2          # κ⃗ in the canonical normalisation
for P, val in zip(coker, v):
    if abs(val) > 1e-8 * np.abs(v).max():
        print("     κ_P  P =", "·".join(f"x{i}" + ("" if e == 1 else f"^{e}") for i, e in enumerate(P) if e), f"  {val.real:+.6f}")
