"""Enriques-Fano threefolds in a cubic sixfold.
 EF6: rank<=2 symmetric 4x4 matrices ∩ general P^6 ⊂ P^7 (degree 10, genus 6)  -> expected lattice D = 44 (λ = -2)
 EF7: (P^1 x dP4)/σ ⊂ P^7 (degree 12, genus 7)                                   -> expected lattice D = 36 (λ = 2)
For a random cubic X ⊃ Z: smoothness, Z^2 via Carlson-Griffiths with a disjoint reference 3-plane, D = (d^2 - 3Z^2)/2,
codim T_X L_Z (graded Hom with syzygies up to EMAX) and codim T_X NL([Z]).   usage: python3 ef.py {EF6|EF7} SEED [EMAX]"""
import sys, itertools, numpy as np, time
from fractions import Fraction
from cg import *
import hom as H
name = sys.argv[1]; seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0; EMAX = int(sys.argv[3]) if len(sys.argv) > 3 else 5
rng = np.random.default_rng(seed); R = lambda: int(rng.integers(1, p)); t0 = time.time()
def subspace(rows, n):
    if not rows: return []
    M = mat(rows, n); Rr, rk = M.rref(); return [[int(Rr[i, j]) for j in range(n)] for i in range(rk)]
if name == "EF6":
    # P^6 ⊂ Sym^2 C^4 (10-dim): m = Σ_k y_k M_k, M_k random symmetric; ideal = 3x3 minors (cubics) in y0..y6, plus y7
    Ms = []
    for k in range(7):
        A = [[0] * 4 for _ in range(4)]
        for i in range(4):
            for j in range(i, 4): A[i][j] = A[j][i] = R()
        Ms.append(A)
    m = [[{U(k): Ms[k][i][j] for k in range(7)} for j in range(4)] for i in range(4)]
    def det3(r, c):
        tot = {}
        for perm in itertools.permutations(range(3)):
            sgn = 1
            for a in range(3):
                for b in range(a + 1, 3):
                    if perm[a] > perm[b]: sgn = -sgn
            term = {tuple([0] * N): 1}
            for a in range(3): term = pmul(term, m[r[a]][c[perm[a]]])
            tot = padd(tot, term, sgn)
        return tot
    gens = [det3(r, c) for r in itertools.combinations(range(4), 3) for c in itertools.combinations(range(4), 3)]
    gens = [g for g in gens if g]
    rows3 = subspace([[g.get(mm, 0) for mm in B[3]] for g in gens], len(B[3]))
    gens = [{B[3][i]: r[i] for i in range(len(r)) if r[i]} for r in rows3] + [{U(7): 1}]
    d = 10
elif name == "EF7":
    # S4 = {q1(x0,x1,x2) + b1(x3,x4) = 0, q2 + b2 = 0} ⊂ P^4 ; map (z,x) -> (z0^2 x0, z0^2 x1, z0^2 x2, z1^2 x0, z1^2 x1, z1^2 x2, z0 z1 x3, z0 z1 x4)
    nz, nx = 2, 5
    def quad(vars_):
        return {tuple(int(v == a) + int(v == b) for v in range(nx)): R() for a in vars_ for b in vars_ if a <= b}
    Q1 = padd(quad([0, 1, 2]), quad([3, 4])); Q2 = padd(quad([0, 1, 2]), quad([3, 4]))
    from hom import setup
    Bx, Ix = setup(nx, 6); Bz, Iz = setup(nz, 12)
    def img(dd):
        # substitution matrix: rows = monomials y^e (deg dd), cols = (z-monomial of deg 2dd) x (x-monomial deg dd mod (Q1,Q2))
        Qid = subspace(sum((H.mulmat(Q, dd - 2, Bx, Ix) for Q in (Q1, Q2)), []) if dd >= 2 else [], len(Bx[dd]))
        annQ = H.nullv(Qid, len(Bx[dd])) if Qid else [[int(i == j) for i in range(len(Bx[dd]))] for j in range(len(Bx[dd]))]
        comp = {}
        lin = [((2, 0), 0), ((2, 0), 1), ((2, 0), 2), ((0, 2), 0), ((0, 2), 1), ((0, 2), 2), ((1, 1), 3), ((1, 1), 4)]
        rows = []
        for e in B[dd]:
            ze = [0, 0]; xe = [0] * nx
            for k, cnt in enumerate(e):
                for _ in range(cnt):
                    ze[0] += lin[k][0][0]; ze[1] += lin[k][0][1]; xe[lin[k][1]] += 1
            zi = Iz[2 * dd][tuple(ze)]; xi = Ix[dd][tuple(xe)]
            row = [0] * (len(Bz[2 * dd]) * len(annQ))
            for j, lam in enumerate(annQ):
                row[zi * len(annQ) + j] = lam[xi] % p
            rows.append(row)
        return rows
    gens = []
    for dd in (2, 3):
        rows = img(dd)
        ker = H.nullv([list(c) for c in zip(*rows)], len(B[dd]))      # combinations of y-monomials mapping to 0
        sp = subspace([[sum(v[i] * (1 if j == i else 0) for i in range(len(v))) for j in range(len(B[dd]))] for v in ker], len(B[dd]))
        gens += [{B[dd][i]: r[i] for i in range(len(r)) if r[i]} for r in sp]
    d = 12
print(f"[{name} seed {seed}] generators: {len(gens)} ; degrees {sorted(set(sum(next(iter(g))) for g in gens))}")
for dd in (2, 3, 4):
    I = subspace(ideal_rows(gens, dd), len(B[dd]))
    print(f"   h_Z({dd}) = {len(B[dd]) - len(I)}", end="")
print(f"   ({time.time()-t0:.0f}s)")
# random cubic containing Z (and, for EF7, a disjoint reference 3-plane P for the Carlson-Griffiths check)
if name == "EF7":
    P = linear_space([[R() for _ in range(8)] for _ in range(4)])
    f, dsp = random_cubic_in([gens, P], rng)
else:
    f, dsp = random_cubic_in([gens], rng)
print(f"   cubics ⊃ Z{' ∪ P' if name == 'EF7' else ''}: {dsp}-dim")
C = Cubic(f); print(f"   X smooth ({time.time()-t0:.0f}s)")
NZ = nullvecs(ideal_rows(gens, 4) + C.J4, len(B[4]))
print(f"   codim(I_Z(4) + J_4) = {len(NZ)}")
phZ = NZ[0]
if name == "EF7":
    phP = C.phi(P)
    bZZ, bPP, bZP = C.Bform(phZ, phZ), C.Bform(phP, phP), C.Bform(phZ, phP)
    Rv = ratrec(bZP * bZP % p * pow(bZZ * bPP % p, p - 2, p), 5000)
    Zp2 = Fraction(-d * d, 48) / Rv if Rv else None
    Z2 = Zp2 + Fraction(d * d, 3) if Zp2 is not None else None
    print(f"   R(Z,P) = {Rv}  ->  Z_p^2 = {Zp2},  Z^2 = {Z2},  D = (d^2 - 3Z^2)/2 = {Fraction(d*d,1) / 2 - Fraction(3,2) * Z2 if Z2 is not None else None}")
# tangent spaces
Tm = [[phZ[IDX[4][add(U(mm), a)]] for a in B[3]] for mm in range(N)]
cNL = flint.nmod_mat(N, len(B[3]), [x for r in Tm for x in r], p).rank()
print(f"   codim T_X NL([Z]) = {cNL}")
sols, offs, degs, Bh, IDh, triv = H.hom(gens, 8, EMAX)
print(f"   dim Hom(I_Z, S/I_Z)_0 (syzygies to degree {EMAX}) = {len(sols) - triv}   ({time.time()-t0:.0f}s)")
# T L_Z = I_Z(3) + {h(f)}
I3 = subspace(ideal_rows(gens, 3), len(B[3]))
cols, rinfo = [], []
for i, g in enumerate(gens):
    dg = degs[i]
    if dg > 3: continue
    mm = H.mulmat(g, 3 - dg, Bh, IDh)
    for j, m_ in enumerate(Bh[3 - dg]): cols.append(mm[j]); rinfo.append((i, m_))
fv = [0] * len(B[3])
for e, c_ in f.items(): fv[IDX[3][e]] = c_
cs = nullvecs([list(r) for r in zip(*(cols + [fv]))], len(cols) + 1)
cv = next(v for v in cs if v[-1]); cv = [x * pow((-cv[-1]) % p, p - 2, p) % p for x in cv]
TL = list(I3)
for s_ in sols:
    A = [0] * len(B[3])
    for k, (i, m_) in enumerate(rinfo):
        if not cv[k]: continue
        hi = s_[offs[i]:offs[i + 1]]
        if not any(hi): continue
        colm = H.mulmat({m_: 1}, degs[i], Bh, IDh)
        for j in range(len(hi)):
            if hi[j]:
                for r_ in range(len(colm[j])):
                    if colm[j][r_]: A[r_] = (A[r_] + cv[k] * hi[j] * colm[j][r_]) % p
    TL.append(A)
rkTL = len(subspace(TL, len(B[3])))
# functionals in span(NZ) killing x_m * T L_Z
cons = []
for v in subspace(TL, len(B[3])):
    for mm in range(N):
        cons.append([sum(ph[IDX[4][add(U(mm), B[3][a])]] * v[a] for a in range(len(B[3])) if v[a]) % p for ph in NZ])
K = nullvecs(cons, len(NZ)) if cons else [[int(i == j) for i in range(len(NZ))] for j in range(len(NZ))]
print(f"   functionals in the AG null space compatible with T L_Z: {len(K)}")
for kv in K:
    ph = [sum(c * ph_[i] for c, ph_ in zip(kv, NZ)) % p for i in range(len(B[4]))]
    Tq = [[ph[IDX[4][add(U(mm), a)]] for a in B[3]] for mm in range(N)]
    print("      codim T NL(φ) =", flint.nmod_mat(N, len(B[3]), [x for r in Tq for x in r], p).rank())
for i, ph in enumerate(NZ):
    Tq = [[ph[IDX[4][add(U(mm), a)]] for a in B[3]] for mm in range(N)]
    print(f"      basis φ_{i}: codim T NL = {flint.nmod_mat(N, len(B[3]), [x for r in Tq for x in r], p).rank()}")
print(f"   codim T_X L_Z = {len(B[3]) - rkTL}   ({time.time()-t0:.0f}s)")

