"""Obstructions of every order for the Hodge locus NL(Pi1 + lam*Pi2), by localisation on the two planes (exact mod p).
n = 6: f = sum x_i x_{3+j} L_ij(x0..x6) + x7 Q7,            Pi1 = V(x0,x1,x2,x7),    Pi2 = V(x3,x4,x5,x7)
n = 8: f = sum x_i x_{3+j} L_ij(x0..x7) + x8 Q8 + x9 Q9,    Pi1 = V(x0,x1,x2,x8,x9), Pi2 = V(x3,x4,x5,x8,x9)

Period functionals of a k-plane Pi (k = n/2, ideal I):  Theta_K(G) = int_Pi Res(G Omega / f^K),  theta_L := Theta_{k+1+L}
on forms of degree k+1+3L.  They are characterised by
  (Z)  theta_L(I^{L+1}) = 0          (the period of Pi is constant along cubics containing Pi),
  (G)  theta_L(sum_m C_m d_m f) = theta_{L-1}(sum_m d_m C_m) / (k+L)       (Griffiths reduction),
and theta_0 = phi is the socle functional of C[Pi]/(hbar), hbar_w = (d_w f)|Pi for the normal coordinates x_w.
Jets: write G = sum_nu x^nu G_nu with G_nu in C[Pi].  Since (C[Pi]/(hbar))_d = 0 for d > k+1, the jet is reduced degree by
degree in nu:  G_nu = sum_w q_w hbar_w,  G -= x^nu q_w d_w f,  and the reduced form is R = sum_{nu,w} nu_w x^{nu-e_w} q_w, so
  theta_L(G) = theta_{L-1}(R) / (k+L).
The quotients q_w are taken in C[Pi], so they have no normal derivatives.

Taylor expansion of the period:  Phi_P(f+g) = sum_{m>=1} (-1)^m binom(k+m-1,m) theta_{m-1}(P g^m).  Along an arc
g = eps A_1 + eps^2 A_2 + ...,  the eps^r coefficient gives
  phi(P A_r) = (1/k) sum_{m=2..r} (-1)^m binom(k+m-1,m) theta_{m-1}(P [g^m]_r)  =: rhs_r(P),
and for P in the cokernel of dPhi the right-hand side is the obstruction of order r.
"""
import itertools, random, sys, time
from math import comb
import numpy as np


def mons(d, t):
    if t == 1: return [(d,)]
    return [(e,) + r for e in range(d, -1, -1) for r in mons(d - e, t - 1)]


def _elim(M, p, ncols):
    """row-reduce M (in place, mod p) on its first ncols columns; returns pivot columns"""
    m = M.shape[0]; piv = []; r = 0
    for c in range(ncols):
        if r == m: break
        nz = np.nonzero(M[r:, c])[0]
        if len(nz) == 0: continue
        pr = r + nz[0]
        if pr != r: M[[r, pr]] = M[[pr, r]]
        M[r] = M[r] * pow(int(M[r, c]), p - 2, p) % p
        col = M[:, c].copy(); col[r] = 0
        nzr = np.nonzero(col)[0]
        if len(nzr): M[nzr] = (M[nzr] - col[nzr, None] * M[r][None, :]) % p
        piv.append(c); r += 1
    return piv


def right_inverse(m, colfun, n, p, rng):
    """Columns of an m x n matrix of rank m are given sparsely by colfun(c) = (rows, vals).  Returns a list cols of m column
    indices and an m x m matrix T with T @ A[:, cols] = I.  Columns are tried in random order; a column is accepted when it
    is independent of the accepted ones (tested with the current transform T)."""
    T = np.eye(m, dtype=np.int64); free = np.ones(m, dtype=bool); row2col = [-1] * m; count = 0
    for c in rng.permutation(n):
        rows, vals = colfun(int(c))
        v = T[:, rows] @ vals % p
        cand = np.nonzero(v * free)[0]
        if len(cand) == 0: continue
        r = int(cand[0])
        T[r] = T[r] * pow(int(v[r]), p - 2, p) % p
        v[r] = 0
        nz = np.nonzero(v)[0]
        if len(nz): T[nz] = (T[nz] - v[nz, None] * T[r][None, :]) % p
        free[r] = False; row2col[r] = int(c); count += 1
        if count == m: break
    assert count == m, f"division matrix has rank {count} < {m}: the cubic is singular along the plane"
    return np.array(row2col, dtype=np.int64), T


def nullspace(A, p):
    A = A.copy() % p; n = A.shape[1]
    piv = _elim(A, p, n)
    free = [c for c in range(n) if c not in set(piv)]; out = []
    for fc in free:
        v = np.zeros(n, dtype=np.int64); v[fc] = 1
        for i, c in enumerate(piv): v[c] = (-A[i, fc]) % p
        out.append(v)
    return out, piv


def solve(A, b, p):
    m, n = A.shape
    M = np.concatenate([A % p, (np.asarray(b, dtype=np.int64) % p).reshape(m, 1)], axis=1)
    piv = _elim(M, p, n); r = len(piv)
    consistent = not np.any(M[r:, n])
    x = np.zeros(n, dtype=np.int64)
    for i, c in enumerate(piv): x[c] = M[i, n]
    return x, consistent, r


def rank(rows, p):
    if len(rows) == 0: return 0
    A = np.array(rows, dtype=np.int64) % p
    return len(_elim(A, p, A.shape[1]))


class Ring:
    def __init__(self, N, p): self.N, self.p = N, p
    def U(self, i): return tuple(int(j == i) for j in range(self.N))
    def mul(self, a, b):
        p = self.p; out = {}
        for ea, ca in a.items():
            for eb, cb in b.items():
                e = tuple(x + y for x, y in zip(ea, eb)); out[e] = (out.get(e, 0) + ca * cb) % p
        return {e: c for e, c in out.items() if c}
    def add(self, a, b, s=1):
        p = self.p; out = dict(a)
        for e, c in b.items(): out[e] = (out.get(e, 0) + s * c) % p
        return {e: c for e, c in out.items() if c}
    def diff(self, a, k):
        p = self.p; out = {}
        for e, c in a.items():
            if e[k]:
                ee = list(e); ee[k] -= 1; out[tuple(ee)] = c * e[k] % p
        return out
    def det(self, Mx):
        if len(Mx) == 1: return Mx[0][0]
        out = {}
        for j in range(len(Mx)):
            out = self.add(out, self.mul(Mx[0][j], self.det([r[:j] + r[j + 1:] for r in Mx[1:]])), (-1) ** j)
        return out


class Jet:
    """deg: total degree; comps: normal exponent nu -> dense vector over the tangential monomials of degree deg-|nu|"""
    __slots__ = ("deg", "comps")
    def __init__(self, deg, comps=None): self.deg = deg; self.comps = comps if comps is not None else {}


class Plane:
    def __init__(self, f, N, normal, p, sign, maxlevel, seed=0):
        self.p, self.N = p, N
        self.nor = list(normal); self.tan = [v for v in range(N) if v not in normal]
        self.r = len(self.nor); self.t = len(self.tan); self.k = k = self.r - 1
        self.maxlevel = maxlevel; self.rng = np.random.default_rng(seed + 12345)
        maxdeg = k + 1 + 3 * maxlevel
        self.B = {d: mons(d, self.t) for d in range(maxdeg + 1)}
        self.IDX = {d: {m: i for i, m in enumerate(self.B[d])} for d in self.B}
        self.zero = (0,) * self.r
        self.unit = [tuple(int(j == i) for j in range(self.r)) for i in range(self.r)]
        self.nmon = {j: mons(j, self.r) for j in range(maxlevel + 1)}
        ring = Ring(N, p)
        self.Dterms = [self.sparse(ring.diff(f, w), 2) for w in self.nor]
        self.hbar = [{m: c for (nu, m, c) in Dw if nu == self.zero} for Dw in self.Dterms]
        self.Dhigher = [[(nu, m, c) for (nu, m, c) in Dw if nu != self.zero] for Dw in self.Dterms]
        self._shift = {}
        RT = Ring(self.t, p)
        rows = []
        for h in self.hbar:
            for m in self.B[k - 1]:
                v = np.zeros(len(self.B[k + 1]), dtype=np.int64)
                for e, c in h.items(): v[self.IDX[k + 1][tuple(a + b for a, b in zip(e, m))]] = c
                rows.append(v)
        ker, _ = nullspace(np.array(rows), p)
        assert len(ker) == 1, f"socle dimension {len(ker)} (the cubic is singular along the plane)"
        Jm = RT.det([[RT.diff(h, c) for c in range(self.t)] for h in self.hbar])
        val = sum(int(ker[0][self.IDX[k + 1][e]]) * c for e, c in Jm.items()) % p
        assert val, "normalisation value 0"
        self.phibar = ker[0] * (sign * 2 ** (k + 1) * pow(val, p - 2, p) % p) % p
        self.divdata = {}

    def sparse(self, F, maxnd):
        """terms (nu, m, c) of a polynomial F with normal degree <= maxnd"""
        out = {}
        for e, c in F.items():
            nu = tuple(e[v] for v in self.nor)
            if sum(nu) <= maxnd:
                key = (nu, tuple(e[v] for v in self.tan)); out[key] = (out.get(key, 0) + c) % self.p
        return [(nu, m, c) for (nu, m), c in out.items() if c]
    def shift(self, m, d):
        key = (m, d)
        if key not in self._shift:
            ix = self.IDX[d + sum(m)]
            self._shift[key] = np.array([ix[tuple(a + b for a, b in zip(e, m))] for e in self.B[d]], dtype=np.int64)
        return self._shift[key]
    def jet(self, F, deg, maxnd):
        J = Jet(deg)
        for (nu, m, c) in self.sparse(F, maxnd):
            d = deg - sum(nu)
            v = J.comps.get(nu)
            if v is None: v = J.comps[nu] = np.zeros(len(self.B[d]), dtype=np.int64)
            v[self.IDX[d][m]] = c
        return J
    def jmul(self, J, S, sdeg, maxnd):
        """dense jet J times sparse polynomial S (terms (nu, m, c), total degree sdeg), truncated at normal degree maxnd"""
        p = self.p; out = Jet(J.deg + sdeg)
        for nu, v in J.comps.items():
            sn = sum(nu); d = J.deg - sn
            for (nu2, m, c) in S:
                if sn + sum(nu2) > maxnd: continue
                key = tuple(a + b for a, b in zip(nu, nu2))
                w = out.comps.get(key)
                if w is None: w = out.comps[key] = np.zeros(len(self.B[out.deg - sn - sum(nu2)]), dtype=np.int64)
                w[self.shift(m, d)] += c * v % p
        for key in out.comps: out.comps[key] %= p
        return out
    def jadd(self, A, B, s=1):
        if A is None: return Jet(B.deg, {nu: (s * v) % self.p for nu, v in B.comps.items()})
        assert A.deg == B.deg
        for nu, v in B.comps.items():
            if nu in A.comps: A.comps[nu] = (A.comps[nu] + s * v) % self.p
            else: A.comps[nu] = (s * v) % self.p
        return A
    def div(self, v, d):
        """v: tangential form of degree d >= k+2 (dense).  Returns q (r x dim_{d-2}) with sum_w q_w hbar_w = v."""
        p = self.p
        if d not in self.divdata:
            assert d >= self.k + 2
            nd2 = len(self.B[d - 2])
            rws = [np.array([self.shift(m, d - 2) for m in self.hbar[w]], dtype=np.int64) for w in range(self.r)]
            vls = [np.array(list(self.hbar[w].values()), dtype=np.int64) for w in range(self.r)]
            colfun = lambda c: (rws[c // nd2][:, c % nd2], vls[c // nd2])
            cols, T = right_inverse(len(self.B[d]), colfun, self.r * nd2, p, self.rng)
            self.divdata[d] = (cols, T, nd2)
        cols, T, nd2 = self.divdata[d]
        q = np.zeros(self.r * nd2, dtype=np.int64)
        q[cols] = T @ v % p
        return q.reshape(self.r, nd2)
    def theta(self, L, J):
        """theta_L of a jet of degree k+1+3L (only the components of normal degree <= L are used)"""
        p = self.p; k = self.k
        assert J.deg == k + 1 + 3 * L
        if L == 0:
            v = J.comps.get(self.zero)
            return 0 if v is None else int(self.phibar @ v % p)
        G = {nu: v.copy() for nu, v in J.comps.items() if sum(nu) <= L}
        Rj = Jet(J.deg - 3)
        for j in range(L + 1):
            for nu in self.nmon[j]:
                v = G.pop(nu, None)
                if v is None or not v.any(): continue
                d = J.deg - j
                q = self.div(v, d)
                for w in range(self.r):
                    qw = q[w]
                    if not qw.any(): continue
                    if j < L:
                        for (nu2, m, c) in self.Dhigher[w]:
                            if j + sum(nu2) > L: continue
                            key = tuple(a + b for a, b in zip(nu, nu2))
                            g = G.get(key)
                            if g is None: g = G[key] = np.zeros(len(self.B[J.deg - j - sum(nu2)]), dtype=np.int64)
                            g[self.shift(m, d - 2)] -= c * qw % p
                            g %= p
                    if nu[w]:
                        key = tuple(a - b for a, b in zip(nu, self.unit[w]))
                        if key in Rj.comps: Rj.comps[key] = (Rj.comps[key] + nu[w] * qw) % p
                        else: Rj.comps[key] = nu[w] * qw % p
        return self.theta(L - 1, Rj) * pow(k + L, p - 2, p) % p


class TwoPlanes:
    def __init__(self, n, p, f, lam, maxorder=3, seed=0):
        """maxorder: highest order of obstruction to be computed (3: third order, needs theta_2; 4: theta_3)"""
        self.n, self.p, self.lam = n, p, lam % p
        N = n + 2; self.N = N; k = n // 2; self.k = k; self.maxorder = maxorder
        self.R = Ring(N, p); self.f = f
        extra = list(range(N - (k - 2), N))
        self.forms = [[0, 1, 2] + extra, [3, 4, 5] + extra]
        self.planes = []
        for j in range(2):
            sign = (-1) ** (sum(range(k + 1)) + sum(self.forms[j]))
            self.planes.append(Plane(f, N, self.forms[j], p, sign, maxorder - 1, seed + j))
        self.S = {d: mons(d, N) for d in (1, 2, 3)}
        self.Pbasis = self.S[k - 2]
        inI = lambda e, j: any(e[v] for v in self.forms[j])
        self.coker = [e for e in self.Pbasis if inI(e, 0) and inI(e, 1)]
        self.cokidx = [self.Pbasis.index(e) for e in self.coker]
        self.IZ3 = [e for e in self.S[3] if inI(e, 0) and inI(e, 1)]
        # dPhi: rows P, columns cubic monomials
        vals = []
        for j, pl in enumerate(self.planes):
            d = {}
            for i, m in enumerate(pl.B[k + 1]):
                e = [0] * N
                for v, a in zip(pl.tan, m): e[v] = a
                d[tuple(e)] = int(pl.phibar[i])
            vals.append(d)
        M = np.zeros((len(self.Pbasis), len(self.S[3])), dtype=np.int64)
        for a, P in enumerate(self.Pbasis):
            for b, m in enumerate(self.S[3]):
                e = tuple(x + y for x, y in zip(P, m))
                M[a, b] = (vals[0].get(e, 0) + self.lam * vals[1].get(e, 0)) % p
        self.M = M
        self.ker, piv = nullspace(M, p); self.rank = len(piv)
    def w(self, j): return 1 if j == 0 else self.lam
    def vec2poly(self, v): return {m: int(c) for m, c in zip(self.S[3], v) if c}
    def random_kernel(self, rnd):
        v = np.zeros(len(self.S[3]), dtype=np.int64)
        for kv in self.ker: v = (v + rnd.randrange(self.p) * kv) % self.p
        return self.vec2poly(v)
    def random_tangent(self, rnd, nterms=25):
        return {e: rnd.randrange(self.p) for e in rnd.sample(self.IZ3, min(len(self.IZ3), nterms))}
    def theta_poly(self, L, F):
        """(theta_L of plane 1) + lam (theta_L of plane 2) on a polynomial F of degree k+1+3L"""
        k = self.k
        return sum(self.w(j) * pl.theta(L, pl.jet(F, k + 1 + 3 * L, L)) for j, pl in enumerate(self.planes)) % self.p
    def powers(self, As, r):
        """As = [A_1, ..., A_s] (cubics).  Returns, for each plane, G[m][q] = jet of [g^m]_q for 1 <= m <= q <= r,
        truncated at normal degree r-1."""
        out = []
        for pl in self.planes:
            sp = [pl.sparse(A, r - 1) for A in As]
            G = {1: {i + 1: pl.jet(A, 3, r - 1) for i, A in enumerate(As) if i + 1 <= r}}
            for m in range(2, r + 1):
                G[m] = {}
                for q in range(m, r + 1):
                    acc = None
                    for i, S in enumerate(sp):
                        prev = G[m - 1].get(q - (i + 1))
                        if prev is not None and S: acc = pl.jadd(acc, pl.jmul(prev, S, 3, r - 1))
                    if acc is not None: G[m][q] = acc
            out.append(G)
        return out
    def rhs(self, r, Plist, G):
        """rhs_r(P) for P in Plist, from the power jets G (output of powers)"""
        p, k = self.p, self.k; invk = pow(k, p - 2, p); res = []
        coef = {m: (-1) ** m * comb(k + m - 1, m) % p for m in range(2, r + 1)}
        for P in Plist:
            tot = 0
            for j, pl in enumerate(self.planes):
                Psp = pl.sparse({P: 1}, r - 1)
                if not Psp: continue
                for m in range(2, r + 1):
                    Gm = G[j][m].get(r)
                    if Gm is None: continue
                    J = pl.jmul(Gm, Psp, k - 2, m - 1)
                    if J.comps: tot += self.w(j) * coef[m] * pl.theta(m - 1, J)
            res.append(tot % p * invk % p)
        return res
    def obstruction(self, r, As):
        """given A_1..A_{r-1}: the order-r obstruction on the cokernel monomials only"""
        return self.rhs(r, self.coker, self.powers(As, r))
    def solve_order(self, r, As):
        """given A_1..A_{r-1}: the order-r right-hand sides, the obstruction on the cokernel, and a solution A_r if it exists"""
        G = self.powers(As, r)
        b = self.rhs(r, self.Pbasis, G)
        x, consistent, _ = solve(self.M, np.array(b, dtype=np.int64), self.p)
        obs = [b[i] for i in self.cokidx]
        return consistent, obs, (self.vec2poly(x) if consistent else None)


def make_cubic(n, p, seed, mode="generic"):
    """random cubic containing the two planes; mode 'D': on the vanishing locus of the second-order obstruction;
    mode 'cone' (n=8): F(x0..x5,x6,x8) + x9 x7 (x7 + x9) with V(F) a sixfold on D, the planes being cones with vertex e7"""
    rnd = random.Random(seed); R = lambda: rnd.randrange(p)
    N = n + 2; ring = Ring(N, p); U = ring.U
    nl = 7 if n == 6 else 8
    Lc = [[[R() for _ in range(nl)] for _ in range(3)] for _ in range(3)]
    Q = {a: {m: R() for m in mons(2, N)} for a in range(nl, N)}
    inv = lambda x: pow(x % p, p - 2, p)
    def rand_gl3():
        while True:
            G = [[R() for _ in range(3)] for _ in range(3)]
            d = (G[0][0] * (G[1][1] * G[2][2] - G[1][2] * G[2][1]) - G[0][1] * (G[1][0] * G[2][2] - G[1][2] * G[2][0])
                 + G[0][2] * (G[1][0] * G[2][1] - G[1][1] * G[2][0])) % p
            if d: return G
    mm = lambda A, B: [[sum(A[i][l] * B[l][j] for l in range(3)) % p for j in range(3)] for i in range(3)]
    blk = lambda Nn: [[Nn[0][0], Nn[0][1], 0], [Nn[1][0], Nn[1][1], 0], [0, 0, 0]]
    if mode == "D" and n == 6:
        M = mm(mm(rand_gl3(), blk([[R(), R()], [R(), R()]])), rand_gl3())
        for i in range(3):
            for j in range(3): Lc[i][j][6] = M[i][j]
    if mode == "D" and n == 8:
        e2 = lambda a, b: tuple((1 if l == a else 0) + (1 if l == b else 0) for l in range(N))
        (a8, b8, c8), (a9, b9, c9) = [(Q[a][e2(6, 6)], Q[a][e2(6, 7)], Q[a][e2(7, 7)]) for a in (8, 9)]
        J0, J1, J2 = (2 * a8 * b9 - 2 * a9 * b8) % p, (4 * a8 * c9 - 4 * c8 * a9) % p, (2 * b8 * c9 - 2 * c8 * b9) % p
        N6 = [[R(), R()], [R(), R()]]; N7 = [[R(), R()], [R(), R()]]
        d2 = (N7[0][0] * N7[1][1] - N7[0][1] * N7[1][0]) % p
        rest1 = (N7[0][0] * N6[1][1] - N6[0][1] * N7[1][0] - N7[0][1] * N6[1][0]) % p
        num = (-4 * J0 * d2 + 2 * J1 * rest1 + 4 * J2 * N6[0][1] * N6[1][0]) % p
        den = (4 * J2 * N6[1][1] - 2 * J1 * N7[1][1]) % p
        N6[0][0] = num * inv(den) % p
        G1, G2 = rand_gl3(), rand_gl3()
        M6, M7 = mm(mm(G1, blk(N6)), G2), mm(mm(G1, blk(N7)), G2)
        for i in range(3):
            for j in range(3): Lc[i][j][6] = M6[i][j]; Lc[i][j][7] = M7[i][j]
    if mode == "cone":
        assert n == 8
        # sixfold part in the variables x0..x5, x6 (the point q) and x8 (the form vanishing on both 3-planes)
        M = mm(mm(rand_gl3(), blk([[R(), R()], [R(), R()]])), rand_gl3())
        for i in range(3):
            for j in range(3): Lc[i][j][6] = M[i][j]; Lc[i][j][7] = 0
        six = [0, 1, 2, 3, 4, 5, 6, 8]
        Q[8] = {m: c for m, c in Q[8].items() if all(m[v] == 0 for v in (7, 9))}
        Q[9] = {tuple(2 * int(l == 7) for l in range(N)): 1, tuple(int(l in (7, 9)) for l in range(N)): 1}   # x7^2 + x7 x9
    if mode in ("conesec", "conesec_generic"):
        # the hyperplane section x9 = 0 is the cone, with vertex e7, over the cubic sixfold V(F), F in x0..x6, x8.
        # 'conesec': V(F) on the divisor D of sixfolds (rank M_q = 2);  'conesec_generic': V(F) a general sixfold with two 3-planes.
        assert n == 8
        if mode == "conesec":
            M = mm(mm(rand_gl3(), blk([[R(), R()], [R(), R()]])), rand_gl3())
            for i in range(3):
                for j in range(3): Lc[i][j][6] = M[i][j]
        for i in range(3):
            for j in range(3): Lc[i][j][7] = 0
        Q[8] = {m: c for m, c in Q[8].items() if all(m[v] == 0 for v in (7, 9))}
    f = {}
    for a in range(nl, N): f = ring.add(f, ring.mul({U(a): 1}, Q[a]))
    for i in range(3):
        for j in range(3):
            f = ring.add(f, ring.mul(ring.mul({U(i): 1}, {U(3 + j): 1}), {U(l): Lc[i][j][l] for l in range(nl) if Lc[i][j][l]}))
    return f, Lc, Q
