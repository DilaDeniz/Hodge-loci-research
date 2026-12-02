"""Hassett cones at split points: first-order deformation test (v27).

X* = F(x0..x5) + G(x6,x7) split cubic sixfold, S subset V(F) a surface in P^5, v a root of G.
The cone C = C(v,S) lies in X*.  First-order deformations of the pair (X*, C):
   g in W_C  <=>  g|_C = -phi(f) for some phi in Hom(I_C, O_C)_0.
With O_C = (S'/I_S)[x6] this splits by x6-degree, and
   codim W_C = codim(A_0 in (S'/I_S)_3) + codim(A_1 in (S'/I_S)_2),
   A_e = { phi(F) : phi in Hom(I_S, S'/I_S)_{-e} }   (e = 0, 1).
W_C is contained in T NL(delta) = T H_lambda (codim 8; 7 for lambda = 1).
"""
import itertools, random, sys
from flint import nmod_mat

P = 32003


def monos(d, n):
    return [m for m in itertools.product(range(d + 1), repeat=n) if sum(m) == d]


class Poly:
    """homogeneous polys in n vars as dict monomial -> coeff mod P"""
    @staticmethod
    def mul(a, b):
        r = {}
        for ma, ca in a.items():
            for mb, cb in b.items():
                m = tuple(x + y for x, y in zip(ma, mb))
                r[m] = (r.get(m, 0) + ca * cb) % P
        return {m: c for m, c in r.items() if c}

    @staticmethod
    def add(a, b, s=1):
        r = dict(a)
        for m, c in b.items():
            r[m] = (r.get(m, 0) + s * c) % P
        return {m: c for m, c in r.items() if c}

    @staticmethod
    def ev(a, pt):
        t = 0
        for m, c in a.items():
            v = c
            for x, e in zip(pt, m):
                if e: v = v * pow(x, e, P) % P
            t = (t + v) % P
        return t


def rref_rows(rows, N):
    if not rows:
        return [], []
    A = nmod_mat(len(rows), N, [x for r in rows for x in r], P)
    R, rk = A.rref()
    out, piv = [], []
    for i in range(rk):
        row = [int(R[i, j]) for j in range(N)]
        piv.append(next(j for j in range(N) if row[j])); out.append(row)
    return out, piv


def nullspace(rows, N):
    """basis of {x : rows . x = 0}"""
    if not rows:
        return [[1 if i == j else 0 for i in range(N)] for j in range(N)]
    A = nmod_mat(len(rows), N, [x for r in rows for x in r], P)
    X, nul = A.nullspace()
    return [[int(X[i, j]) for i in range(N)] for j in range(nul)]


class Surface:
    """Homogeneous ideal of S in S' = F_p[x0..x5], computed degree by degree."""

    def __init__(self, n=6, ideal_by_degree=None, points=None, maxdeg=5):
        self.n = n
        self.mon = {d: monos(d, n) for d in range(maxdeg + 2)}
        self.idx = {d: {m: i for i, m in enumerate(self.mon[d])} for d in self.mon}
        self.I = {}
        for d in range(maxdeg + 2):
            if points is not None:
                rows = [[Poly.ev({m: 1}, pt) for m in self.mon[d]] for pt in points]
                self.I[d] = nullspace(rows, len(self.mon[d]))
            else:
                self.I[d] = ideal_by_degree(self, d)
            self.I[d], _ = rref_rows(self.I[d], len(self.mon[d])) if self.I[d] else ([], [])
        self.red = {d: rref_rows(self.I[d], len(self.mon[d])) for d in self.I}
        self.hf = {d: len(self.mon[d]) - len(self.I[d]) for d in self.I}

    def vec(self, p, d):
        v = [0] * len(self.mon[d])
        for m, c in p.items():
            v[self.idx[d][m]] = (v[self.idx[d][m]] + c) % P
        return v

    def poly(self, v, d):
        return {self.mon[d][i]: c for i, c in enumerate(v) if c}

    def reduce(self, v, d):
        rows, piv = self.red[d]
        v = list(v)
        for j0, row in zip(piv, rows):
            c = v[j0]
            if c:
                for j, x in enumerate(row):
                    if x: v[j] = (v[j] - c * x) % P
        return v

    def generators(self, maxdeg):
        """minimal generators of I up to maxdeg (as polys with degrees)."""
        gens = []
        for d in range(1, maxdeg + 1):
            # span of S'_1 * I_{d-1}
            rows = []
            for (g, dg) in gens:
                for m in self.mon[d - dg]:
                    rows.append(self.vec(Poly.mul(g, {m: 1}), d))
            span, piv = rref_rows(rows, len(self.mon[d]))
            # add elements of I_d not in span
            cur = span[:]
            for v in self.I[d]:
                test, _ = rref_rows(cur + [v], len(self.mon[d]))
                if len(test) > len(cur):
                    gens.append((self.poly(v, d), d)); cur = test
        return gens


def hom_neg(S, gens, e, kmax, F):
    """phi in Hom(I_S, S'/I_S) of degree -e (e = 1: negative degree, e = 0: degree 0).
    Returns (dim Hom, rank of A_e = {phi(F)} in (S'/I_S)_{3-e}, dim (S'/I_S)_{3-e})."""
    r = len(gens)
    # unknown phi_i in S'_{d_i - e}: coordinates
    blocks, off = [], 0
    for (g, d) in gens:
        blocks.append((off, d - e)); off += len(S.mon[d - e]) if d - e >= 0 else 0
    Nunk = off
    eqs = []
    for k in range(min(d for _, d in gens) + 1, kmax + 1):
        # syzygies of degree k: kernel of (a_i) in + S'_{k-d_i} -> S'_k
        cols, colinfo = [], []
        for i, (g, d) in enumerate(gens):
            if k - d < 0: continue
            for m in S.mon[k - d]:
                cols.append(S.vec(Poly.mul(g, {m: 1}), k)); colinfo.append((i, m))
        if not cols: continue
        Ncol = len(cols)
        rows = [[cols[c][rr] for c in range(Ncol)] for rr in range(len(S.mon[k]))]
        syz = nullspace(rows, Ncol)
        # each syzygy a gives: sum_i a_i phi_i == 0 in (S'/I)_{k-e}
        tdeg = k - e
        for a in syz:
            # build linear map unknowns -> S'_{tdeg}, then reduce mod I
            M = [[0] * Nunk for _ in range(len(S.mon[tdeg]))]
            for c, coef in enumerate(a):
                if not coef: continue
                i, m = colinfo[c]
                o, dd = blocks[i]
                if dd < 0: continue
                for j, mm in enumerate(S.mon[dd]):
                    prod = tuple(x + y for x, y in zip(m, mm))
                    M[S.idx[tdeg][prod]][o + j] = (M[S.idx[tdeg][prod]][o + j] + coef) % P
            # reduce columns mod I_tdeg
            Mt = [S.reduce([M[rr][c] for rr in range(len(M))], tdeg) for c in range(Nunk)]
            for rr in range(len(S.mon[tdeg])):
                row = [Mt[c][rr] for c in range(Nunk)]
                if any(row): eqs.append(row)
    sol = nullspace(eqs, Nunk) if eqs else [[1 if i == j else 0 for i in range(Nunk)] for j in range(Nunk)]
    # trivial solutions: phi_i in I_{d_i - e}
    triv = []
    for i, (g, d) in enumerate(gens):
        o, dd = blocks[i]
        if dd < 0: continue
        for v in S.I[dd]:
            w = [0] * Nunk
            for j, x in enumerate(v): w[o + j] = x
            triv.append(w)
    rk_all = len(rref_rows(sol, Nunk)[0]) if sol else 0
    rk_triv = len(rref_rows(triv, Nunk)[0]) if triv else 0
    dimHom = rk_all - rk_triv
    # write F = sum c_i g_i
    dF = 3
    cols, colinfo = [], []
    for i, (g, d) in enumerate(gens):
        if dF - d < 0: continue
        for m in S.mon[dF - d]:
            cols.append(S.vec(Poly.mul(g, {m: 1}), dF)); colinfo.append((i, m))
    # solve sum coef * cols = F
    Ncol = len(cols)
    A = nmod_mat(len(S.mon[dF]), Ncol, [cols[c][rr] for rr in range(len(S.mon[dF])) for c in range(Ncol)], P)
    b = nmod_mat(len(S.mon[dF]), 1, S.vec(F, dF), P)
    # least: use rref of augmented
    aug = nmod_mat(len(S.mon[dF]), Ncol + 1, P)
    for rr in range(len(S.mon[dF])):
        for c in range(Ncol): aug[rr, c] = A[rr, c]
        aug[rr, Ncol] = b[rr, 0]
    R, rk = aug.rref()
    coef = [0] * Ncol
    for i in range(rk):
        row = [int(R[i, j]) for j in range(Ncol + 1)]
        j0 = next(j for j in range(Ncol + 1) if row[j])
        assert j0 < Ncol, "F not in ideal"
        coef[j0] = row[Ncol]
    tdeg = dF - e
    imgs = []
    for s in sol:
        out = [0] * len(S.mon[tdeg])
        for c, cf in enumerate(coef):
            if not cf: continue
            i, m = colinfo[c]
            o, dd = blocks[i]
            if dd < 0: continue
            for j, mm in enumerate(S.mon[dd]):
                x = s[o + j]
                if x:
                    prod = tuple(a + bb for a, bb in zip(m, mm))
                    out[S.idx[tdeg][prod]] = (out[S.idx[tdeg][prod]] + cf * x) % P
        imgs.append(S.reduce(out, tdeg))
    rkA = len(rref_rows([v for v in imgs if any(v)], len(S.mon[tdeg]))[0]) if any(any(v) for v in imgs) else 0
    return dimHom, rkA, S.hf[tdeg]


def report(name, S, F, kmax=None):
    gens = S.generators(4)
    degs = [d for _, d in gens]
    if kmax is None: kmax = max(degs) + 3
    print(f"== {name}: HF {[S.hf[d] for d in range(5)]}, generators degrees {degs}")
    h1, a1, n2 = hom_neg(S, gens, 1, kmax, F)
    h0, a0, n3 = hom_neg(S, gens, 0, kmax, F)
    c = (n3 - a0) + (n2 - a1)
    print(f"   Hom_-1 = {h1}, rank A_1 = {a1} of {n2};  Hom_0 = {h0}, rank A_0 = {a0} of {n3}  ->  codim W_C = {n3-a0} + {n2-a1} = {c}")
    return c
