"""Step 1 of the algebraicity theorem for sixfolds: the Fano scheme of planes along the planes of a 3-plane (exact mod p).
X0 = V(sum_{i<4} x_i Q_i) contains Pi = V(x0..x3).  For a plane Lam in Pi the tangent space of F_2(X0) at Lam is
   T = { (l_0..l_4) linear forms on Lam : sum_c l_c (d_c f)|Lam = 0 },   c over the five coordinates normal to Lam,
and dim T = 3 + dim{linear syzygies of the conics Q_i|Lam}.   Claim: dim T = 5 (the expected dimension, so F_2 is smooth
there) if and only if the four conics Q_i|Lam are linearly independent, i.e. no quadric of the web <Q_i|Pi> contains Lam.
usage: python3 cylinder_planes.py SEED"""
import sys, random, itertools
import numpy as np
from locN import mons, nullspace, Ring
p = 16777213; seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
rnd = random.Random(seed); R = lambda: rnd.randrange(p)
N = 8; ring = Ring(N, p); U = ring.U
def tangent_dim(f, Lam_param):
    """Lam_param: 3 vectors a0,a1,a2 in F_p^8 spanning Lam. Complete to a basis; normal coordinates = the other five."""
    while True:
        extra = [[R() for _ in range(N)] for _ in range(5)]
        Bm = np.array(Lam_param + extra, dtype=object)
        # substitution x = sum_s s_i a_i + sum_c n_c e_c ;  f(x) to first order in n
        break
    S3 = mons(3, 3); idx = {m: i for i, m in enumerate(S3)}
    def subst(poly, extra_dir=None):
        """restrict poly (or its directional derivative along extra_dir) to Lam, as a dict in the parameters s"""
        out = {}
        for e, c in poly.items():
            term = {(0, 0, 0): c}
            for v in range(N):
                for _ in range(e[v]):
                    nt = {}
                    for m, cc in term.items():
                        for i in range(3):
                            a = Lam_param[i][v]
                            if a:
                                mm = list(m); mm[i] += 1; mm = tuple(mm); nt[mm] = (nt.get(mm, 0) + cc * a) % p
                    term = nt
            for m, cc in term.items(): out[m] = (out.get(m, 0) + cc) % p
        return out
    rows = []
    for c in range(5):
        dpoly = {}
        for v in range(N):
            if extra[c][v]: dpoly = ring.add(dpoly, ring.diff(f, v), extra[c][v])
        g = subst(dpoly)                                  # quadric on Lam
        for i in range(3):
            row = np.zeros(len(S3), dtype=np.int64)
            for m, cc in g.items():
                mm = list(m); mm[i] += 1; row[idx[tuple(mm)]] = cc
            rows.append(row)
    _, piv = nullspace(np.array(rows), p)
    return 15 - len(piv)
def cubic(Qs):
    f = {}
    for i in range(4): f = ring.add(f, ring.mul({U(i): 1}, Qs[i]))
    return f
def randquad(): return {m: R() for m in mons(2, N)}
# (i) general X0 and general planes of Pi
Qs = [randquad() for _ in range(4)]; f = cubic(Qs)
dims = []
for trial in range(8):
    lam = [[0, 0, 0, 0] + [R() for _ in range(4)] for _ in range(3)]
    dims.append(tangent_dim(f, lam))
print(f"[seed {seed}] general planes of Pi: dim T_Lam F_2(X0) = {dims}   (expected dimension 5)")
# (ii) a plane contained in a quadric of the web: Q_0|Pi = l * l', Lam = {l = 0} in Pi
l = [0, 0, 0, 0] + [R() for _ in range(4)]; l2 = [0, 0, 0, 0] + [R() for _ in range(4)]
lin = lambda cf: {U(v): cf[v] for v in range(N) if cf[v]}
Q0 = ring.mul(lin(l), lin(l2))
for v in range(4):                                         # arbitrary terms vanishing on Pi
    Q0 = ring.add(Q0, ring.mul({U(v): 1}, lin([R() for _ in range(N)])))
f2 = cubic([Q0] + Qs[1:])
# three points of Pi on {l = 0}
basis = []
while len(basis) < 3:
    v = [0, 0, 0, 0] + [R() for _ in range(3)] + [0]
    v[7] = (-sum(l[4 + i] * v[4 + i] for i in range(3)) * pow(l[7], p - 2, p)) % p
    basis.append(v)
print(f"   plane inside a rank-2 quadric of the web: dim T = {tangent_dim(f2, basis)}   (four conics dependent: 6 expected)")
dims = [tangent_dim(f2, [[0, 0, 0, 0] + [R() for _ in range(4)] for _ in range(3)]) for _ in range(4)]
print(f"   same cubic, general planes of Pi: {dims}")
# (iii) the web of a general X0 contains exactly ten quadrics of rank <= 2: Hilbert function of the 3x3 minors
import sympy as sp
t = sp.symbols("t0:4")
def symm(Q):                                               # 4x4 symmetric matrix of Q restricted to Pi (variables x4..x7)
    A = sp.zeros(4, 4)
    for e, c in Q.items():
        vs = [v for v in range(N) for _ in range(e[v])]
        if all(v >= 4 for v in vs):
            a, b = vs[0] - 4, vs[1] - 4
            if a == b: A[a, a] += 2 * c
            else: A[a, b] += c; A[b, a] += c
    return A
Aweb = sum((t[i] * symm(Qs[i]) for i in range(4)), sp.zeros(4, 4))
minors = []
for rows_ in itertools.combinations(range(4), 3):
    for cols_ in itertools.combinations(range(4), 3):
        if rows_ <= cols_: minors.append(sp.Poly(Aweb.extract(list(rows_), list(cols_)).det(), *t, modulus=p))
def hilb(d):                                               # dim of (C[t]/minors)_d
    B = mons(d, 4); ix = {m: i for i, m in enumerate(B)}; rows = []
    for mnr in minors:
        for m in mons(d - 3, 4):
            row = np.zeros(len(B), dtype=np.int64)
            for e, c in mnr.terms(): row[ix[tuple(a + b for a, b in zip(e, m))]] = int(c) % p
            rows.append(row)
    _, piv = nullspace(np.array(rows), p)
    return len(B) - len(piv)
print(f"   quadrics of rank <= 2 in the web: Hilbert function in degrees 5,6,7 = {[hilb(d) for d in (5, 6, 7)]}   (10 points)")
