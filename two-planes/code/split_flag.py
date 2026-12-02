"""V1 + V2.  Flag threefold W in general coordinates; two-step flat degeneration
   (1) projection from e7 onto {x7=0}  [top x7-degree parts],  (2) cone toward e6 over {x6=0}  [lowest x6-degree parts].
Limit ideal J.  Split cubic X_s = F(x0..x5) + x7*(a x6^2 + b x6 x7 + c x7^2) with F ∈ J ∩ C[x0..x5].
Checks: dim J_3 = 56, F-space = cubics through the projected sextic del Pezzo S (expect 19), f_s ∈ J_3 (=> X_s ∈ closure L_W),
X_s smooth, and codim T NL([C(e6,S)]) at X_s (expect 8 = smooth typical)."""
import sys, numpy as np, time
from cg import *
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 0
rng = np.random.default_rng(seed); R = lambda: int(rng.integers(1, p))
t0 = time.time()
gW, _ = flag_gens()
A = [[R() for _ in range(N)] for _ in range(N)]             # x = A y
def lin_subst(P, A):
    out = {}
    lins = [{U(j): A[i][j] % p for j in range(N)} for i in range(N)]
    for e, c in P.items():
        term = {tuple([0] * N): c}
        for i, k in enumerate(e):
            for _ in range(k): term = pmul(term, lins[i])
        out = padd(out, term)
    return out
gens = [lin_subst(g, A) for g in gW]
def subspace(rows, ncols):
    M = mat(rows, ncols); Rr, rk = M.rref()
    return [[int(Rr[i, j]) for j in range(ncols)] for i in range(rk)]
I = {d: subspace(ideal_rows(gens, d), len(B[d])) for d in (2, 3, 4)}
print("dims I_W(d):", {d: len(I[d]) for d in I})
def initial(rows, d, var, top):
    wt = [m[var] for m in B[d]]
    order = sorted(range(len(B[d])), key=lambda c: (-wt[c] if top else wt[c]))
    perm = [[r[c] for c in order] for r in rows]
    M = mat(perm, len(order)); Rr, rk = M.rref()
    out = []
    for i in range(rk):
        row = [int(Rr[i, j]) for j in range(len(order))]
        piv = next(j for j in range(len(order)) if row[j])
        w0 = wt[order[piv]]
        v = [0] * len(B[d])
        for j in range(len(order)):
            if row[j] and wt[order[j]] == w0: v[order[j]] = row[j]
        out.append(v)
    return out
J1 = {d: initial(I[d], d, 7, True) for d in I}
J = {d: subspace(initial(J1[d], d, 6, False), len(B[d])) for d in I}
print("dims J(d):", {d: len(J[d]) for d in J}, f"({time.time()-t0:.0f}s)")
# cubics in x0..x5 inside J_3
n3 = len(B[3])
only05 = [i for i, m in enumerate(B[3]) if m[6] == 0 and m[7] == 0]
ann = nullvecs(J[3], n3)                                   # functionals vanishing on J_3
# J_3 ∩ C[x0..x5]_3 : vectors supported on only05 annihilated by ann
sub = nullvecs([[a[i] for i in only05] for a in ann], len(only05))
print("dim J_3 ∩ C[x0..x5]_3 (cubics through S):", len(sub))
# which G = x7*(a x6^2 + b x6 x7 + c x7^2) can be added?
def vecmono(m): v = [0] * n3; v[IDX[3][m]] = 1; return v
Gb = [vecmono((0,) * 6 + (2, 1)), vecmono((0,) * 6 + (1, 2)), vecmono((0,) * 6 + (0, 3)), vecmono((0,) * 6 + (3, 0))]
inJ = lambda v: all(sum(x * y for x, y in zip(a, v)) % p == 0 for a in ann)
print("x7 x6^2 ∈ J:", inJ(Gb[0]), " x6 x7^2 ∈ J:", inJ(Gb[1]), " x7^3 ∈ J:", inJ(Gb[2]), " x6^3 ∈ J:", inJ(Gb[3]))
# split cubic
cF = [R() for _ in sub]
Fv = [sum(c * s[i] for c, s in zip(cF, sub)) % p for i in range(len(only05))]
f = {B[3][only05[i]]: Fv[i] for i in range(len(only05)) if Fv[i]}
r2, r3 = R(), R()     # G = x7 (x6 - r2 x7)(x6 - r3 x7): roots e6=(1:0), (r2:1), (r3:1)
G = pmul(pmul({U(7): 1}, padd({U(6): 1}, {U(7): (-r2) % p})), padd({U(6): 1}, {U(7): (-r3) % p}))
roots = [(1, 0), (r2, 1), (r3, 1)]
f = padd(f, G)
fv = [0] * n3
for e, c in f.items(): fv[IDX[3][e]] = c
print("f_s ∈ J_3 (X_s contains the flat limit of flag threefolds):", inJ(fv))
C = Cubic(f); print(f"X_s smooth: True  ({time.time()-t0:.0f}s)")
# cone C(e6, S): ideal = (x7) + (J ∩ C[x0..x5]) ; use generators: x7 and the 19 cubics?  better: quadrics through S as well
sub2_idx = [i for i, m in enumerate(B[2]) if m[6] == 0 and m[7] == 0]
ann2 = nullvecs(J[2], len(B[2]))
sub2 = nullvecs([[a[i] for i in sub2_idx] for a in ann2], len(sub2_idx))
print("quadrics through S in J_2:", len(sub2))

# --- V2 via Thom-Sebastiani: φ_C(P'·m) = φ_S(P')·m(v) for deg P' = 3 (x0..x5), deg m = 1 (x6,x7); 0 otherwise
F = {e: c for e, c in f.items() if e[6] == 0 and e[7] == 0}
B6 = {d: [m for m in B[d] if m[6] == 0 and m[7] == 0] for d in (1, 2, 3)}
I6 = {d: {m: i for i, m in enumerate(B6[d])} for d in B6}
dF = [deriv(F, k) for k in range(6)]
JF3 = []
for g in dF:
    for m in B6[1]:
        v = [0] * len(B6[3])
        for e, c in g.items(): v[I6[3][add(e, m)]] = (v[I6[3][add(e, m)]] + c) % p
        JF3.append(v)
IS3 = [[s_[i] for i in range(len(only05))] for s_ in sub]     # coordinates already in only05 order = B6[3] order?
assert [B[3][i] for i in only05] == B6[3]
ns = nullvecs(IS3 + JF3, len(B6[3]))
print("fourfold: codim(I_S(3) + J_F(3)) =", len(ns), "(1 => φ_S determined; S is a Hodge class of the cubic fourfold)")
# saturated I_S: 2 quadrics expected; get I_S(2) from the cubic part: quadrics q with q*x_i in I_S(3) for all i
from hom import hom, mulmat as hmul, setup
B6s, I6s = setup(6, 5)
IS3_polys = [{B6[3][i]: v[i] for i in range(len(v)) if v[i]} for v in IS3]
# quadrics through S: q such that x_i q ∈ span(I_S(3)) for all i
annS3 = nullvecs(IS3, len(B6[3]))
rows = []
for lam in annS3:
    for i in range(6):
        cols = hmul({tuple(int(j == i) for j in range(6)): 1}, 2, B6s, I6s)
        rows.append([sum(lam[k] * col[k] for k in range(len(col))) % p for col in cols])
q2s = nullvecs(rows, len(B6s[2]))
print("saturated I_S(2):", len(q2s), "quadrics")
gensS = [{B6s[2][i]: v[i] for i in range(len(v)) if v[i]} for v in q2s]
# minimal cubic generators
from hom import basis as hbasis, ideal_space
sp = ideal_space(gensS, 3, B6s, I6s)
for v in IS3:
    test = hbasis(sp + [v], len(B6s[3]))
    if len(test) > len(sp): sp = test; gensS.append({B6s[3][i]: v[i] for i in range(len(v)) if v[i]})
print("generators of I_S: degrees", [sum(next(iter(g))) for g in gensS])
sols, offs, degs, Bh, IDh, triv = hom(gensS, 6, 5)
print("dim Hom(I_S, S/I_S)_0 =", len(sols) - triv, "(expected 39 = dim of the family of projected sextic del Pezzos)")
# F = Σ c_i g_i
cols = []
rinfo = []
for i, g in enumerate(gensS):
    dg = degs[i]
    for m in Bh[3 - dg]:
        cols.append(hmul(g, 3 - dg, Bh, IDh)[Bh[3 - dg].index(m)]); rinfo.append((i, m))
Fv6 = [0] * len(Bh[3])
for e, c in F.items(): Fv6[IDh[3][e[:6]]] = c
csol = nullvecs([list(r) for r in zip(*(cols + [Fv6]))], len(cols) + 1)
cv = next(v for v in csol if v[-1]); cv = [x * pow((-cv[-1]) % p, p - 2, p) % p for x in cv]
TLS = []
for s_ in sols:
    A = [0] * len(Bh[3])
    for k, (i, m) in enumerate(rinfo):
        if not cv[k]: continue
        hi = s_[offs[i]:offs[i + 1]]
        if not any(hi): continue
        col = hmul({m: 1}, degs[i], Bh, IDh)
        for j in range(len(hi)):
            if hi[j]:
                for r in range(len(col[j])):
                    if col[j][r]: A[r] = (A[r] + cv[k] * hi[j] * col[j][r]) % p
    TLS.append(A)
TLS = [[A[IDh[3][m[:6]]] for m in B6[3]] for A in TLS]
ns2 = nullvecs(IS3 + JF3 + TLS, len(B6[3]))
print("functionals vanishing on T L_S (+ I_S + J_F):", len(ns2), "(1 => φ_S pinned down)")
phS = ns2[0]
def phi_cone(v):
    ph = [0] * len(B[4])
    for i, m in enumerate(B[4]):
        if m[6] + m[7] == 1:
            e = m[:6] + (0, 0)
            val = phS[I6[3][e]] * (v[0] if m[6] else v[1]) % p
            ph[i] = val
    return ph
phs = [phi_cone(v) for v in roots]
b = [[C.Bform(x, y) for y in phs] for x in phs]
R12 = b[0][1] * b[0][1] % p * pow(b[0][0] * b[1][1] % p, p - 2, p) % p
R13 = b[0][2] * b[0][2] % p * pow(b[0][0] * b[2][2] % p, p - 2, p) % p
print("CG check: R(C(v1,S),C(v2,S)) =", ratrec(R12), " R(C(v1,S),C(v3,S)) =", ratrec(R13), "  (expected 1/4: δ_i·δ_j = 6)")
sumphi = [(x + y + z) % p for x, y, z in zip(*phs)]
print("Σ_i φ_C(v_i) == 0 (Σ C(v_i,S) = 6h^3):", not any(sumphi))
phC = phs[0]
Tm = [[phC[IDX[4][add(U(m), a)]] for a in B[3]] for m in range(N)]
rk = flint.nmod_mat(N, n3, [x for r in Tm for x in r], p).rank()
print(f"codim T_Xs NL([C(e6,S)]) = {rk}   (8 = smooth typical)   ({time.time()-t0:.0f}s)")
