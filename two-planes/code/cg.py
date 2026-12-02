"""Carlson–Griffiths intersection numbers of algebraic 3-cycles on a smooth cubic sixfold X = V(f) ⊂ P^7, exactly mod p.
For a cycle Z with ideal I_Z, φ_Z = null vector of I_Z(4) + J_4 in S_4^* (the pole-4 period functional of [Z], up to scale).
The cup product on primitive classes is (1/c)·φ^T G^{-1} φ' with G_{ab} = Res_0(m_a m_b) (Res_0 = socle functional of S/J in degree 8).
Hence B(φ,φ') := φ'(a_φ), with Res_0(a_φ·b) = φ(b), satisfies  B(Z,Z') ∝ s_Z s_Z' (Z_prim · Z'_prim)  with unknown scales s_Z.
Normalisation-free invariants:  R(Z,Z') = B(Z,Z')^2 / (B(Z,Z) B(Z',Z'))  = (Z_p·Z'_p)^2/(Z_p^2 Z'_p^2),
and triangle ratios  B(1,2)B(2,3)B(3,1)/(B11 B22 B33).   Z_p = Z − (deg Z/3) h^3."""
import numpy as np, itertools, flint
from fractions import Fraction
p = 1000003
N = 8
def mons(D): return [m for m in itertools.product(range(D + 1), repeat=N) if sum(m) == D]
B = {d: mons(d) for d in range(10)}
IDX = {d: {m: i for i, m in enumerate(B[d])} for d in B}
add = lambda a, b: tuple(x + y for x, y in zip(a, b))
U = lambda i: tuple(int(j == i) for j in range(N))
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
def deg(P): return sum(next(iter(P)))
def deriv(P, k): return {add(e, tuple(-int(j == k) for j in range(N))): c * e[k] % p for e, c in P.items() if e[k]}
def mat(rows, ncols):
    return flint.nmod_mat(len(rows), ncols, [int(x) % p for r in rows for x in r], p)
def nullvecs(rows, ncols):
    """basis of {v : r·v = 0 for all rows r}"""
    M = mat(rows, ncols)
    X, nul = M.nullspace()
    return [[int(X[i, j]) for i in range(ncols)] for j in range(nul)]
def ideal_rows(gens, d):
    rows = []
    for g in gens:
        dg = deg(g)
        if dg > d: continue
        for m in B[d - dg]:
            v = [0] * len(B[d])
            for e, c in g.items(): v[IDX[d][add(e, m)]] = (v[IDX[d][add(e, m)]] + c) % p
            rows.append(v)
    return rows
class Cubic:
    def __init__(self, f, check_smooth=True):
        self.f = f
        self.df = [deriv(f, k) for k in range(N)]
        self.J4 = ideal_rows(self.df, 4)
        J8 = ideal_rows(self.df, 8)
        ns = nullvecs(J8, len(B[8]))
        self.smooth8 = (len(ns) == 1)
        if len(ns) != 1: raise ValueError(f"dim (S/J)_8 = {len(ns)} != 1: X is singular")
        self.res0 = ns[0]
        # dim (S/J)_8 = 1 does not certify smoothness (a cubic with one node also has it).  Smooth <=> (S/J)_9 = 0.
        # Since R_9 = S_1 R_8 and R_8 = C·ν, R_9^* = {c in C^8 : c_i ν(x_j m) = c_j ν(x_i m) for all m in S_7, i<j}.
        nu = self.res0; rows = []
        for m in B[7]:
            for i in range(N):
                for j in range(i + 1, N):
                    r = [0] * N
                    r[i] = nu[IDX[8][add(m, U(j))]]; r[j] = (-nu[IDX[8][add(m, U(i))]]) % p
                    rows.append(r)
        self.dimR9 = N - mat(rows, N).rank()
        if self.dimR9 != 0: raise ValueError(f"dim (S/J)_9 = {self.dimR9} != 0: X is singular")
        # Gram on S_4 x S_4
        n4 = len(B[4])
        G = [[self.res0[IDX[8][add(B[4][a], B[4][b])]] for b in range(n4)] for a in range(n4)]
        self.G = flint.nmod_mat(n4, n4, [x for r in G for x in r], p)
    def phi(self, gens):
        ns = nullvecs(ideal_rows(gens, 4) + self.J4, len(B[4]))
        if len(ns) != 1: raise ValueError(f"codim(I_Z(4)+J_4) = {len(ns)}")
        return ns[0]
    def dual(self, ph):
        n4 = len(B[4])
        rhs = flint.nmod_mat(n4, 1, [int(x) for x in ph], p)
        a = self.G.solve(rhs) if False else None
        # G singular (kernel J_4): solve via rref of augmented
        A = flint.nmod_mat(n4, n4 + 1, [int(self.G[i, j]) for i in range(n4) for j in range(n4)] and
                           [int(self.G[i, j]) if j < n4 else int(ph[i]) for i in range(n4) for j in range(n4 + 1)], p)
        R, rk = A.rref()
        sol = [0] * n4
        for r in range(rk):
            lead = next(j for j in range(n4 + 1) if int(R[r, j]) != 0)
            if lead == n4: raise ValueError("inconsistent: φ not in image")
            sol[lead] = int(R[r, n4])
        return sol
    def Bform(self, ph1, ph2):
        a = self.dual(ph1)
        return sum(int(x) * int(y) for x, y in zip(a, ph2)) % p
def frac_mod(fr): fr = Fraction(fr); return fr.numerator % p * pow(fr.denominator % p, p - 2, p) % p
def as_fraction(x, maxden=2000):
    """recognise a small rational number from its residue mod p"""
    x %= p
    for d in range(1, maxden + 1):
        n = x * d % p
        if n < 10**6 // 2 and n < p // 2: return Fraction(n, d)
        if p - n < p // 2 and (p - n) < 10**6 // 2: return Fraction(-(p - n), d)
    return None
def ratrec(x, bound=1000):
    """rational reconstruction of x mod p with |num|,den <= bound"""
    x %= p
    r0, r1, s0, s1 = p, x, 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > bound: return None
    fr = Fraction(r1, s1)
    return fr if frac_mod(fr) == x else None
def flag_gens(Bmat=None):
    """flag threefold (Bmat=None: traceless 3x3 rank<=1, coordinates M00,M11,M01,M02,M10,M12,M20,M21 with M22=-M00-M11)
       or the hyperplane section of Segre P2xP2 by sum_ij Bmat[i][j] M_ij = 0, written in 8 coordinates."""
    X = lambda i: {U(i): 1}
    neg = lambda P: {e: (-c) % p for e, c in P.items()}
    if Bmat is None:
        M = [[X(0), X(2), X(3)], [X(4), X(1), X(5)], [X(6), X(7), padd(neg(X(0)), X(1), -1)]]
    else:
        # solve the hyperplane for M22 (Bmat[2][2] != 0 assumed): M22 = -(1/B22) Σ_{(i,j)≠(2,2)} B_ij M_ij
        order = [(0, 0), (1, 1), (0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)]
        inv22 = pow(Bmat[2][2] % p, p - 2, p)
        M = [[None] * 3 for _ in range(3)]
        for k, (i, j) in enumerate(order): M[i][j] = X(k)
        m22 = {}
        for k, (i, j) in enumerate(order):
            if Bmat[i][j] % p: m22 = padd(m22, {U(k): (-Bmat[i][j] * inv22) % p})
        M[2][2] = m22
    gens = []
    for i1, i2 in itertools.combinations(range(3), 2):
        for j1, j2 in itertools.combinations(range(3), 2):
            gens.append(padd(pmul(M[i1][j1], M[i2][j2]), pmul(M[i1][j2], M[i2][j1]), -1))
    return [g for g in gens if g], M
def subspace_intersection_rows(rowsA, rowsB, ncols):
    """basis of span(A) ∩ span(B)"""
    A = mat(rowsA, ncols); Bm = mat(rowsB, ncols)
    KA = nullvecs(rowsA, ncols)   # A-annihilator: vectors orthogonal to A
    KB = nullvecs(rowsB, ncols)
    # intersection = annihilator of (annA ∪ annB)
    return nullvecs(KA + KB, ncols)
def random_cubic_in(gens_list, rng):
    """random cubic vanishing on every scheme in gens_list (list of generator lists)"""
    n3 = len(B[3])
    ann = []
    for gens in gens_list:
        ann += nullvecs(ideal_rows(gens, 3), n3)       # functionals vanishing on I(3)
    space = nullvecs(ann, n3)                            # ∩ I(3)
    coef = [int(rng.integers(0, p)) for _ in space]
    v = [sum(c * s[i] for c, s in zip(coef, space)) % p for i in range(n3)]
    return {B[3][i]: v[i] for i in range(n3) if v[i]}, len(space)
def linear_space(points):
    """generators (linear forms) of the span of given points (lists of 8 coords)"""
    ns = nullvecs([list(pt) for pt in points], N)
    return [{U(i): c for i, c in enumerate(v) if c} for v in ns]
def segre_section(Bmat):
    """hyperplane section of Segre P2xP2 ⊂ P(gl3) by Σ B_ij M_ij = 0, in 8 coordinates.
       Returns (gens, M (3x3 of linear forms), embed(Mmat)->8 coords)."""
    X = lambda i: {U(i): 1}
    piv = next((i, j) for i in range(3) for j in range(3) if Bmat[i][j] % p)
    order = [(i, j) for i in range(3) for j in range(3) if (i, j) != piv]
    invb = pow(Bmat[piv[0]][piv[1]] % p, p - 2, p)
    M = [[None] * 3 for _ in range(3)]
    for k, (i, j) in enumerate(order): M[i][j] = X(k)
    mp = {}
    for k, (i, j) in enumerate(order):
        if Bmat[i][j] % p: mp = padd(mp, {U(k): (-Bmat[i][j] * invb) % p})
    M[piv[0]][piv[1]] = mp
    gens = []
    for i1, i2 in itertools.combinations(range(3), 2):
        for j1, j2 in itertools.combinations(range(3), 2):
            g = padd(pmul(M[i1][j1], M[i2][j2]), pmul(M[i1][j2], M[i2][j1]), -1)
            if g: gens.append(g)
    embed = lambda Mm: [Mm[i][j] % p for (i, j) in order]
    return gens, M, embed
def tri(C, phs):
    a, b, c = phs
    bab, bbc, bca = C.Bform(a, b), C.Bform(b, c), C.Bform(c, a)
    baa, bbb, bcc = C.Bform(a, a), C.Bform(b, b), C.Bform(c, c)
    return bab * bbc % p * bca % p * pow(baa * bbb % p * bcc % p, p - 2, p) % p, \
           {"R_ab": ratrec(bab * bab % p * pow(baa * bbb % p, p - 2, p)), "R_bc": ratrec(bbc * bbc % p * pow(bbb * bcc % p, p - 2, p)),
            "R_ca": ratrec(bca * bca % p * pow(bcc * baa % p, p - 2, p))}
