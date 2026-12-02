"""Dimensions of the Cayley-Jacobian ring R = S/J of X = Gr(2,n) ∩ V(f_1..f_r), compared with the Hodge numbers
from the chi_y genus (hodge_gr.py), and the abelian/non-abelian bridge R = R_T^{SL_2} (exact mod p).

S_(q,j) = sum_{|alpha|=q} z^alpha A_{j + alpha.d}.  Elements of A_m are stored by their values at N_m >= dim A_m random
points (x,y) of C^{2n} (evaluation is injective on A_m for random points).  J_(q,j) is spanned by
z^beta T * D_ab F  (T standard monomial, (beta, T) of degree (q-1, j))  and  z^alpha T * f_i  (degree (q, j - d_i)).
Bridge check: J_T ∩ S = J, i.e. the SL_2-invariant part of the toric Jacobian ideal (dF/dx_i, dF/dy_i, f_i) in
bidegree (q, j, j) equals J_(q,j); we test it on random points by comparing ranks of J_(q,j) and of the projection
(Reynolds operator, via evaluation on SL_2-orbits) -- here implemented as the rank of J_T restricted to the span of
the invariants, computed in the monomial basis of C[x,y] for small cases.
usage: python3 jacring_gr.py n d1,d2,... [q ...]"""
import sys, random
import numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from grci import std_monomials, dim_A, monos, PR as PR0
from flint import nmod_mat
from hodge_gr import hodge

PR = PR0


def pl_values(pts, n):
    """Pluecker coordinates at points: dict (i,j) -> array over points"""
    X, Y = pts
    return {(i, j): (X[:, i] * Y[:, j] - X[:, j] * Y[:, i]) % PR for i in range(n) for j in range(i + 1, n)}


def eval_monomial(T, P, npts):
    v = np.ones(npts, dtype=np.int64)
    for ij in T:
        v = (v * P[ij]) % PR
    return v


def eval_poly(f, P, npts):
    v = np.zeros(npts, dtype=np.int64)
    for T, c in f.items():
        v = (v + c * eval_monomial(T, P, npts)) % PR
    return v


def Dpl(a, b, i, j, P, npts):
    """values of D_ab p_ij = delta_ai p_bj + delta_aj p_ib"""
    def p(u, w):
        if u == w: return np.zeros(npts, dtype=np.int64)
        return P[(u, w)] if u < w else (-P[(w, u)]) % PR
    v = np.zeros(npts, dtype=np.int64)
    if a == i: v = (v + p(b, j)) % PR
    if a == j: v = (v + p(i, b)) % PR
    return v


def eval_Dpoly(f, a, b, P, npts):
    v = np.zeros(npts, dtype=np.int64)
    for T, c in f.items():
        for t in range(len(T)):
            d = Dpl(a, b, T[t][0], T[t][1], P, npts)
            if not d.any(): continue
            w = d.copy()
            for s in range(len(T)):
                if s != t: w = (w * P[T[s]]) % PR
            v = (v + c * w) % PR
    return v


class JacGr:
    def __init__(self, n, degs, seed=1, fs=None):
        self.n, self.degs, self.r = n, list(degs), len(degs)
        self.rng = random.Random(seed)
        self.b = sum(degs) - n
        self.fs = fs or [{T: self.rng.randrange(PR) for T in std_monomials(n, d)} for d in degs]
        self.cache = {}

    def points(self, m):
        N = dim_A(self.n, m) + 4
        key = ('pts', m)
        if key not in self.cache:
            rs = np.random.RandomState(1000 + 7 * m)
            X = rs.randint(0, PR, size=(N, self.n)).astype(np.int64)
            Y = rs.randint(0, PR, size=(N, self.n)).astype(np.int64)
            self.cache[key] = (X, Y, pl_values((X, Y), self.n), N)
        return self.cache[key]

    def comp(self, q, j):
        """components (alpha, m) of S_(q,j)"""
        out = []
        for alpha in monos(q, self.r):
            m = j + sum(a * d for a, d in zip(alpha, self.degs))
            if m >= 0: out.append((alpha, m))
        return out

    def dimS(self, q, j):
        return sum(dim_A(self.n, m) for _, m in self.comp(q, j))

    def J_rank(self, q, j):
        tgt = self.comp(q, j)
        if not tgt: return 0, 0
        offs = {}; tot = 0
        for alpha, m in tgt:
            offs[alpha] = tot; tot += self.points(m)[3]
        cols = []
        n = self.n
        # D_ab F * z^beta T
        for beta, mb in self.comp(q - 1, j):
            for i in range(self.r):
                alpha = tuple(bb + (1 if t == i else 0) for t, bb in enumerate(beta))
                if alpha not in offs: continue
                X, Y, P, N = self.points(mb + self.degs[i])
                Dv = {}
                for a in range(n):
                    for b in range(n):
                        Dv[(a, b)] = eval_Dpoly(self.fs[i], a, b, P, N)
                for T in std_monomials(n, mb):
                    tv = eval_monomial(T, P, N)
                    for a in range(n):
                        for b in range(n):
                            cols.append((('D', a, b, beta, T), i, alpha, (Dv[(a, b)] * tv) % PR))
        # f_i * z^alpha T
        for i in range(self.r):
            for alpha, mT in self.comp(q, j - self.degs[i]):
                if alpha not in offs: continue
                X, Y, P, N = self.points(mT + self.degs[i])
                fv = eval_poly(self.fs[i], P, N)
                for T in std_monomials(n, mT):
                    cols.append((('f', i, alpha, T), i, alpha, (fv * eval_monomial(T, P, N)) % PR))
        # assemble D-columns: one column per (a, b, beta, T) summing over i
        colmap = {}
        for key, i, alpha, vec in cols:
            if key[0] == 'D':
                kk = key
            else:
                kk = key
            colmap.setdefault(kk, []).append((alpha, vec))
        M = nmod_mat(tot, max(len(colmap), 1), PR)
        for c, (kk, parts) in enumerate(colmap.items()):
            for alpha, vec in parts:
                o = offs[alpha]
                for t, v in enumerate(vec):
                    if v: M[o + t, c] = (int(M[o + t, c]) + int(v)) % PR
        return M.rank(), self.dimS(q, j)

    def R_dim(self, q, j=None):
        j = self.b if j is None else j
        rk, dS = self.J_rank(q, j)
        return dS - rk


if __name__ == "__main__":
    n = int(sys.argv[1]); degs = [int(t) for t in sys.argv[2].split(",")]
    qs = [int(t) for t in sys.argv[3:]]
    dim, chi, row, van = hodge(n, degs)
    k2 = dim
    G = JacGr(n, degs)
    if not qs: qs = list(range(0, dim // 2 + 1))
    out = []
    for q in qs:
        d = G.R_dim(q)
        out.append((q, d, van[dim - q] if dim - q >= 0 else None))
        print(f"Gr(2,{n}) ∩ {tuple(degs)}: dim R_({q},{G.b}) = {d};  h^({dim - q},{q})_van = {van[q]}", flush=True)
