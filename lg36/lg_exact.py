#!/usr/bin/env python3
"""
Exact (over Z/Q) certificate for the six extra tangent directions of NL([LG(3,6)]) on cubic 12-folds.

Model: V14 = primitive 3-vectors of (C^6, omega), omega = e1^e4 + e2^e5 + e3^e6.
  I(Z)_2  = moment quadrics mu_A(z) = omega_V(A.z, z), A in sp6 (21 of them),
  f(z)    = omega_V(L(z).z, z),  L : V14 -> sp6 linear (random small integers),
  c(z)    = z _| (L(z)^T Omega L(z))  in C^6  (six cubics).
Checks, all in exact integer arithmetic (flint fmpz_mat ranks):
  (1) dim (I(Z) + J_f)_3 = 404  (so B_3 = 156),
  (2) c_1..c_6 are independent modulo (I(Z) + J_f)_3   (rank goes to 410),
  (3) x_k c_a in (I(Z) + J_f)_4 for all k, a            (socle relations).
Then c_a in I_tau and h_tau(3) <= 560 - 410 = 150 over Q at this explicit f.
Writes f and the generators in Singular syntax for the mod-p lower bound (lg_modp.sing).
usage: lg_exact.py SEED
"""
import sys, itertools, random, time
from fractions import Fraction
from flint import fmpz_mat, fmpq_mat
t0 = time.time()
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
rnd = random.Random(seed)
n = 6
idx3 = list(itertools.combinations(range(n), 3))            # basis e_ijk of wedge^3 C^6
pos3 = {t: i for i, t in enumerate(idx3)}
def sort_sign(t):
    t = list(t); s = 1
    for i in range(len(t)):
        for j in range(len(t) - 1 - i):
            if t[j] > t[j + 1]: t[j], t[j + 1] = t[j + 1], t[j]; s = -s
    return s, tuple(t)
Om = [[0] * n for _ in range(n)]
for i in range(3): Om[i][i + 3] = 1; Om[i + 3][i] = -1
# Lefschetz contraction Lambda: wedge^3 -> wedge^1, contract with bivector sum f_i ^ f_{i+3}
def Lam(vec):            # vec: dict triple->coef
    out = [Fraction(0)] * n
    for (i, j, k), c in vec.items():
        for (a, b) in ((0, 3), (1, 4), (2, 5)):
            trip = (i, j, k)
            if a in trip and b in trip:
                rest = [x for x in trip if x not in (a, b)][0]
                s, _ = sort_sign((a, b, rest))
                # e_a^e_b^e_rest = s * e_trip  -> contraction gives s^{-1}... coefficient of e_rest
                out[rest] += c * s
    return out
# primitive subspace: kernel of Lambda on wedge^3 (20 -> 6), dimension 14
M = [[0] * 20 for _ in range(6)]
for col, t in enumerate(idx3):
    v = Lam({t: Fraction(1)})
    for r in range(6): M[r][col] = v[r]
import sympy
K = sympy.Matrix(6, 20, [int(x) for row in M for x in row])
ns = K.nullspace()
assert len(ns) == 14, len(ns)
import math
basis = []
for v in ns:
    den = 1
    for c_ in v: den = den * sympy.Rational(c_).q // math.gcd(den, sympy.Rational(c_).q)
    w = [int(c_ * den) for c_ in v]
    g = 0
    for x in w: g = math.gcd(g, x)
    basis.append([x // g for x in w])
B = basis                                                     # 14 vectors in Z^20
# polynomials in z_0..z_13 : dict exponent-tuple -> int
NV = 14
def mono(i):
    e = [0] * NV; e[i] = 1; return tuple(e)
def padd(a, b, s=1):
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, 0) + s * v
        if r[k] == 0: del r[k]
    return r
def pmul(a, b):
    r = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            k = tuple(x + y for x, y in zip(ka, kb)); r[k] = r.get(k, 0) + va * vb
    return {k: v for k, v in r.items() if v}
def pscal(a, c): return {k: v * c for k, v in a.items() if v * c}
# z as a 3-vector with linear-form coefficients: Zv[t] = sum_r B[r][t] z_r
Zv = [{} for _ in range(20)]
for r in range(14):
    for t in range(20):
        if B[r][t]: Zv[t] = padd(Zv[t], {mono(r): B[r][t]})
def act(A, vec):      # A in gl6 (int matrix) acting on wedge^3 vector (list of 20 polys) as derivation
    out = [{} for _ in range(20)]
    for t, (i, j, k) in enumerate(idx3):
        if not vec[t]: continue
        for slot in range(3):
            trip = [i, j, k]
            src = trip[slot]
            for dst in range(n):
                if A[dst][src] == 0: continue
                new = trip.copy(); new[slot] = dst
                if len(set(new)) < 3: continue
                s, st = sort_sign(new)
                out[pos3[st]] = padd(out[pos3[st]], pscal(vec[t], A[dst][src] * s))
    return out
def wedge33(u, v):    # coefficient of e_012345 in u ^ v
    tot = {}
    for t1, a in enumerate(idx3):
        if not u[t1]: continue
        comp = tuple(x for x in range(n) if x not in a)
        t2 = pos3[comp]
        if not v[t2]: continue
        s, _ = sort_sign(a + comp)
        tot = padd(tot, pscal(pmul(u[t1], v[t2]), s))
    return tot
# sp6 basis: A with A^T Om + Om A = 0
sp = []
for i in range(n):
    for j in range(n):
        A = [[0] * n for _ in range(n)]
        A[i][j] = 1
        # symplectic projection: A_sp = A + Om^{-1} A^T Om  ... build candidates and orthonormalize by rank later
        sp.append(A)
def is_sp(A):
    for a in range(n):
        for b in range(n):
            s = sum(A[k][a] * Om[k][b] for k in range(n)) + sum(Om[a][k] * A[k][b] for k in range(n))
            if s: return False
    return True
# explicit basis of sp6: block form [[P, Q],[R, -P^T]] with Q, R symmetric
spb = []
for i in range(3):
    for j in range(3):
        A = [[0] * n for _ in range(n)]; A[i][j] = 1; A[3 + j][3 + i] = -1; spb.append(A)
for i in range(3):
    for j in range(i, 3):
        A = [[0] * n for _ in range(n)]; A[i][3 + j] = 1; A[j][3 + i] = 1; spb.append(A)
        Bm = [[0] * n for _ in range(n)]; Bm[3 + i][j] = 1; Bm[3 + j][i] = 1; spb.append(Bm)
assert len(spb) == 21 and all(is_sp(A) for A in spb)
mu = [wedge33(act(A, Zv), Zv) for A in spb]
# random linear L(z) = sum_A l_A(z) A
lA = [{mono(r): rnd.randint(-3, 3) for r in range(14) if rnd.random() < 0.8} for _ in range(21)]
lA = [{k: v for k, v in l.items() if v} for l in lA]
f = {}
for l, m in zip(lA, mu): f = padd(f, pmul(l, m))
# L(z) as 6x6 matrix of linear forms
Lz = [[{} for _ in range(n)] for _ in range(n)]
for l, A in zip(lA, spb):
    for a in range(n):
        for b in range(n):
            if A[a][b]: Lz[a][b] = padd(Lz[a][b], pscal(l, A[a][b]))
# beta = L^T Om L (6x6 of quadrics)
OL = [[{} for _ in range(n)] for _ in range(n)]
for a in range(n):
    for b in range(n):
        for k in range(n):
            if Om[a][k]: OL[a][b] = padd(OL[a][b], pscal(Lz[k][b], Om[a][k]))
beta = [[{} for _ in range(n)] for _ in range(n)]
for a in range(n):
    for b in range(n):
        for k in range(n):
            if Lz[k][a] and OL[k][b]: beta[a][b] = padd(beta[a][b], pmul(Lz[k][a], OL[k][b]))
# contraction z _| beta : (i,j,k) -> beta_ij e_k - beta_ik e_j + beta_jk e_i
c = [{} for _ in range(n)]
for t, (i, j, k) in enumerate(idx3):
    if not Zv[t]: continue
    c[k] = padd(c[k], pmul(Zv[t], beta[i][j]))
    c[j] = padd(c[j], pmul(Zv[t], beta[i][k]), -1)
    c[i] = padd(c[i], pmul(Zv[t], beta[j][k]))
assert all(sum(e) == 3 for p in c for e in p), "c must be cubic"
def deriv(p, i):
    r = {}
    for e, v in p.items():
        if e[i]:
            ee = list(e); ee[i] -= 1; r[tuple(ee)] = r.get(tuple(ee), 0) + v * e[i]
    return r
Jf = [deriv(f, i) for i in range(NV)]
gens2 = mu + Jf                                               # 35 quadrics
def monos(d):
    out = []
    for comb in itertools.combinations_with_replacement(range(NV), d):
        e = [0] * NV
        for i in comb: e[i] += 1
        out.append(tuple(e))
    return out
S1, S2, S3, S4 = monos(1), monos(2), monos(3), monos(4)
def matrix(polys, mons):
    ix = {m: i for i, m in enumerate(mons)}
    return fmpz_mat(len(polys), len(mons), [p.get(m, 0) for p in polys for m in mons]) if polys else None
deg3 = [pmul({m: 1}, g) for m in S1 for g in gens2]
r3 = matrix(deg3, S3).rank()
r3c = matrix(deg3 + c, S3).rank()
print(f"seed {seed}: f has {len(f)} terms; c_a nonzero: {[len(p) > 0 for p in c]}")
print(f"(1) dim (I(Z)+J_f)_3 = {r3}   (expect 404, so B_3 = {560 - r3})")
print(f"(2) with the six c_a: rank {r3c}  -> c independent mod (I+J)_3: {r3c - r3 == 6}  (B_3 / <c> = {560 - r3c})")
deg4 = [pmul({m: 1}, g) for m in S2 for g in gens2]
M4 = matrix(deg4, S4)
r4 = M4.rank()
xc = [pmul({m: 1}, ca) for m in S1 for ca in c]
r4x = matrix(deg4 + xc, S4).rank()
print(f"(3) dim (I+J)_4 = {r4};  adding all 84 products x_k c_a: rank {r4x}  -> socle relations hold: {r4x == r4}")
print(f"conclusion at this f: h_tau(3) <= {560 - r3c}   ({time.time() - t0:.0f}s)")
# export for Singular
names = [f"z{i}" for i in range(NV)]
def sing(p):
    terms = []
    for e, v in p.items():
        mon = "*".join(f"{names[i]}^{k}" if k > 1 else names[i] for i, k in enumerate(e) if k)
        terms.append(f"({v})*{mon}" if mon else f"({v})")
    return "+".join(terms) if terms else "0"
with open(f"lg_f_seed{seed}.sing", "w") as fh:
    fh.write("poly f=" + sing(f) + ";\n")
    fh.write("ideal I=" + ",".join(sing(m) for m in mu) + ";\n")
    fh.write("ideal C=" + ",".join(sing(ca) for ca in c) + ";\n")
print("wrote", f"lg_f_seed{seed}.sing")
