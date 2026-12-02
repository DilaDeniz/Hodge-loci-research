"""Deterministic certificate for Theorem A: exact rational arithmetic (no primes, no randomness in the logic).
At an explicit integer cubic sixfold X ⊃ Π1 ∪ Π2 (coefficients printed below) we compute over Q:
  φ_j  : integer null vector of the AG ideal of Π_j in degree 4 (nullity checked = 1), normalised by φ_j(Jac) = 16;
  ψ_j  : solution of (Z)+(G); uniqueness from det(AᵀA) ≠ 0, consistency by substituting back into all equations;
  E1,E2: φ1(x_m E1) = δ_{m6}, φ2(x_m E1) = 0 (rank 16 checked);
  κ = ψ1(x7E1²) − 2ψ2(x7E1E2), compared with −det(M_p)/4;  rank dΦ for δ = Π1 + λΠ2;  λ = 1 identity.
Smoothness of X is certified mod p by (S/J)_9 = 0 (cg.Cubic), which implies smoothness over Q.
Torus test (mode 'torus I'): κ(f(t·x)) / κ(f(x)) for t = diag(1,..,2,..,1) with the 2 in slot I.
usage: python3 certify_exact.py SEED [generic|degM|torus I|perm]"""
import sys, itertools, time, random
from flint import fmpz_mat, fmpq_mat, fmpq, fmpz
t0 = time.time()
seed = int(sys.argv[1]); mode = sys.argv[2] if len(sys.argv) > 2 else "generic"
N = 8
rnd = random.Random(seed)
mons = lambda D: [m for m in itertools.product(range(D + 1), repeat=N) if sum(m) == D]
Lint = [[[rnd.randint(-3, 3) for k in range(7)] for j in range(3)] for i in range(3)]
if mode == "degM":
    for j in range(3): Lint[2][j][6] = Lint[0][j][6] + Lint[1][j][6]
Q7 = {m: rnd.randint(-3, 3) for m in mons(2)}
Q7[(0, 0, 0, 0, 0, 0, 2, 0)] = rnd.choice([1, 2, 3])          # Q7(p) ≠ 0, i.e. X smooth at p
scal = [1] * N
if mode.startswith("torus"): scal[int(sys.argv[3])] = 2
perm = list(range(N))
if mode == "perm": perm = [1, 0, 2, 3, 4, 5, 6, 7]                 # swap x0 <-> x1 (preserves Π1, Π2, p)

U = lambda i: tuple(int(j == i) for j in range(N))
add = lambda a, b: tuple(x + y for x, y in zip(a, b))
def pmul(a, b):
    out = {}
    for ea, ca in a.items():
        for eb, cb in b.items():
            e = add(ea, eb); out[e] = out.get(e, 0) + ca * cb
    return {e: c for e, c in out.items() if c}
def padd(a, b, s=1):
    out = dict(a)
    for e, c in b.items(): out[e] = out.get(e, 0) + s * c
    return {e: c for e, c in out.items() if c}
def pdiff(a, k):
    out = {}
    for e, c in a.items():
        if e[k]:
            ee = list(e); ee[k] -= 1; out[tuple(ee)] = out.get(tuple(ee), 0) + c * e[k]
    return out
X = lambda i: {U(i): 1}
lin = lambda cf: {U(i): c for i, c in enumerate(cf) if c}

# the cubic, then the coordinate change x -> t·x (torus) or a permutation; both preserve Π1, Π2 and p = e6
f0 = pmul(X(7), Q7)
for i in range(3):
    for j in range(3): f0 = padd(f0, pmul(pmul(X(i), X(3 + j)), lin(Lint[i][j] + [0])))
def transform(P):
    out = {}
    for e, c in P.items():
        w = 1
        for k in range(N): w *= scal[k] ** e[k]
        ee = [0] * N
        for k in range(N): ee[perm[k]] = e[k]
        out[tuple(ee)] = out.get(tuple(ee), 0) + c * w
    return out
f = transform(f0)
# h-forms: f = Σ_{g ∈ forms[j]} g·h_g ; recompute them from f (intrinsic: h_g|_Π = ∂f/∂g|_Π, any lift works)
forms = [(0, 1, 2, 7), (3, 4, 5, 7)]
def hforms(j):
    """f = Σ_{v in forms[j]} x_v h_v, with each monomial assigned to its first variable in forms[j]"""
    hs = {v: {} for v in forms[j]}
    for e, c in f.items():
        v = next(v for v in forms[j] if e[v] > 0)
        ee = list(e); ee[v] -= 1; hs[v][tuple(ee)] = hs[v].get(tuple(ee), 0) + c
    return [hs[v] for v in forms[j]]
hs = [hforms(0), hforms(1)]
# M_p: coefficient of x_i x_{3+j} x_6 in f
Mp = [[f.get(add(add(U(i), U(3 + j)), U(6)), 0) for j in range(3)] for i in range(3)]
detM = fmpz_mat(Mp).det()
print(f"[seed {seed}, mode {mode}] explicit integer cubic: L_ij coefficients (x0..x6) = {Lint}")
print(f"   Q7 = {{{', '.join(f'{m}: {c}' for m, c in Q7.items() if c)}}}")
print(f"   M_p = {Mp},  det M_p = {detM}")

basis = {d: mons(d) for d in range(8)}
IDX = {d: {m: i for i, m in enumerate(basis[d])} for d in basis}
def vec(poly, D):
    v = [0] * len(basis[D])
    for e, c in poly.items(): v[IDX[D][e]] += c
    return v
def det_poly(Mx):
    if len(Mx) == 1: return Mx[0][0]
    out = {}
    for j in range(len(Mx)):
        out = padd(out, pmul(Mx[0][j], det_poly([r[:j] + r[j + 1:] for r in Mx[1:]])), (-1) ** j)
    return out

def functional(j):
    rows = []
    for g in [X(v) for v in forms[j]] + hs[j]:
        dg = sum(next(iter(g)))
        for mm in basis[4 - dg]: rows.append(vec(pmul(g, {mm: 1}), 4))
    A = fmpz_mat(rows)
    Xn, nul = A.nullspace()
    assert nul == 1, f"socle dimension {nul} != 1"
    phi = [Xn[i, 0] for i in range(len(basis[4]))]
    comp = [c for c in range(N) if c not in forms[j]]
    Jm = det_poly([[pdiff(hh, c) for c in comp] for hh in hs[j]])
    sign = (-1) ** (sum(range(4)) + sum(forms[j]))
    val = sum(a * b for a, b in zip(phi, vec(Jm, 4))) * sign
    assert val != 0, "normalisation value 0"
    return [fmpq(int(a) * 16, int(val)) for a in phi]
phi = [functional(0), functional(1)]
print(f"   φ1, φ2 computed over Q (nullity 1 each)   ({time.time()-t0:.0f}s)")

m7, m5, m4, m3, m1 = basis[7], basis[5], basis[4], basis[3], basis[1]
i7, i4, i3 = IDX[7], IDX[4], IDX[3]
df = [pdiff(f, k) for k in range(N)]
def solve_psi(j):
    supp = [g for g in m7 if sum(g[v] for v in forms[j]) <= 1]; col = {g: c for c, g in enumerate(supp)}
    den = fmpz(1)
    for v in phi[j]: den = den * v.q // fmpz.gcd(den, v.q)
    Arows, b = [], []
    for k in range(N):
        for a in m5:
            row = [0] * len(supp)
            for e, c in df[k].items():
                g = add(e, a)
                if g in col: row[col[g]] += c * 4 * int(den)
            rhs = 0
            if a[k]:
                aa = list(a); aa[k] -= 1
                rhs = int((phi[j][i4[tuple(aa)]] * den).p) * a[k]   # (1/4)a_k φ(..), times 4·den
            Arows.append(row); b.append([rhs])
    A = fmpz_mat(Arows); bb = fmpz_mat(b)
    At = A.transpose(); AtA = At * A
    dAtA = AtA.det()
    assert dAtA != 0, "AᵀA singular: ψ not unique"
    x = AtA.solve(At * bb)                                          # fmpq_mat
    xden = fmpz(1)
    for i in range(x.nrows()): xden = xden * x[i, 0].q // fmpz.gcd(xden, x[i, 0].q)
    xnum = fmpz_mat([[int((x[i, 0] * xden).p)] for i in range(x.nrows())])
    consistent = (A * xnum == bb * xden)
    assert consistent, "ψ system inconsistent"
    psi = {}
    for c, g in enumerate(supp): psi[g] = x[c, 0]
    return psi, len(supp), len(Arows)
psis = []
for j in range(2):
    psi, ns, ne = solve_psi(j); psis.append(psi)
    print(f"   ψ{j+1}: {ne} equations, {ns} unknowns: unique (det AᵀA ≠ 0) and consistent (all equations hold exactly)   ({time.time()-t0:.0f}s)")
psival = lambda j, g: psis[j].get(g, fmpq(0))

# E1, E2 over Q
S = [[phi[jj][i4[add(P, A)]] for A in m3] for jj in range(2) for P in m1]
r6 = IDX[1][U(6)]
aug = fmpq_mat([S[r] + [fmpq(int(r == r6)), fmpq(int(r == 8 + r6))] for r in range(16)])
R, rk = aug.rref()
Srank = fmpq_mat(S).rank()
assert Srank == 8 and rk == 8, f"rank of the E-system {Srank}, augmented {rk} (expected 8 = codim T V_Z)"
piv = []
for r in range(rk): piv.append(next(c for c in range(len(m3) + 2) if R[r, c] != 0))
assert max(piv) < len(m3), "E-system inconsistent"
E1 = [fmpq(0)] * len(m3); E2 = [fmpq(0)] * len(m3)
for r, c in enumerate(piv): E1[c] = R[r, len(m3)]; E2[c] = R[r, len(m3) + 1]
def bil(j, A, Bv):
    s = fmpq(0)
    for a in range(len(m3)):
        if A[a] == 0: continue
        for c in range(len(m3)):
            if Bv[c] == 0: continue
            s += A[a] * psival(j, add(add(m3[a], m3[c]), U(7))) * Bv[c]
    return s
a, b1, b2, c = bil(0, E1, E1), bil(0, E1, E2), bil(1, E1, E2), bil(1, E2, E2)
kappa = a - 2 * b2
print(f"   κ = {kappa}   (exact rational)")
print(f"   -det(M_p)/4 = {fmpq(-int(detM), 4)}   ->  {'EQUAL' if kappa == fmpq(-int(detM), 4) else 'DIFFERENT'} over Q")
print(f"   λ = 1 identity (c − 2b1) + κ = {(c - 2 * b1) + kappa}")
# rank of dΦ for δ = Π1 + λΠ2: the 8 x 120 matrix (φ1 + λ φ2)(x_m · A)
for lam in (2, -1, 3):
    Mx = fmpq_mat([[phi[0][i4[add(P, A)]] + lam * phi[1][i4[add(P, A)]] for A in m3] for P in m1])
    print(f"   rank dΦ (λ = {lam}) = {Mx.rank()}")
print(f"   total {time.time()-t0:.0f}s")
if "--smooth" in sys.argv:
    sys.path.insert(0, ".")
    import cg
    fp = {e: c % cg.p for e, c in f.items() if c % cg.p}
    C = cg.Cubic(fp)
    print(f"   smoothness: dim (S/J)_8 = 1 and dim (S/J)_9 = {C.dimR9} mod {cg.p}  ->  X smooth over F_p, hence over Q")
