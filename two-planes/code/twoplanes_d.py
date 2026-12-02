"""Two k-planes meeting in a point, on a hypersurface of degree d (exact mod p).  Version 2.6.

Variables x_0..x_{2k+1}:  group A = x_0..x_{k-1},  group B = x_k..x_{2k-1},  p = x_{2k},  last = x_{2k+1}.
   f = sum_{i in A, j in B} x_i x_j L_ij  +  x_last Q        (deg L = d-2, deg Q = d-1)
   Pi1 = V(A, last) = span(B, p),   Pi2 = V(B, last) = span(A, p),   Pi1 cap Pi2 = p.
The borderline case of Movasati's question: d = 3, k = 3 (cubic sixfolds) and d = 4, k = 2 (quartic fourfolds).

Period functionals of a k-plane (normal coordinates w, plane coordinates u, hbar_w = (d_w f)|Pi):
   theta_0 = phi  on forms of degree sigma = (d-2)(k+1):  phi(P) = Res_Pi[P / hbar], normalised by
          phi(sgn * det(d hbar_w / d u)) = (d-1)^(k+1),  sgn = sign of the permutation (w..., u...),
   theta_1 on forms of degree sigma + d, by jet reduction:  G|Pi = sum q_w hbar_w,  G -= sum q_w d_w f,
          then the x_w-linear parts G_w = sum_v q_{w,v} hbar_v and theta_1(G) = sum_w phi(q_{w,w}) / (k+1).
dPhi_P(A) = -k phi(PA),  d^2 Phi_P(A,A) = k(k+1) theta_1(P A^2),  P in S_{sigma-d}.
"""
import itertools, random, sys
from flint import nmod_mat

PR = 1000003


def monos(deg, nv):
    if nv == 1: return [(deg,)]
    return [(e,) + r for e in range(deg, -1, -1) for r in monos(deg - e, nv - 1)]


def padd(a, b, c=1):
    r = dict(a)
    for m, v in b.items():
        r[m] = (r.get(m, 0) + c * v) % PR
        if not r[m]: del r[m]
    return r


def pmul(a, b):
    r = {}
    for ma, va in a.items():
        for mb, vb in b.items():
            m = tuple(x + y for x, y in zip(ma, mb))
            r[m] = (r.get(m, 0) + va * vb) % PR
    return {m: v for m, v in r.items() if v}


def pdiff(a, i):
    r = {}
    for m, v in a.items():
        if m[i]:
            mm = list(m); mm[i] -= 1; mm = tuple(mm)
            r[mm] = (r.get(mm, 0) + v * m[i]) % PR
    return {m: v for m, v in r.items() if v}


def perm_sign(seq):
    s, seq = 1, list(seq)
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]: s = -s
    return s


def det_poly(M):
    """determinant of a small matrix of polys (Leibniz)."""
    n = len(M); tot = {}
    for perm in itertools.permutations(range(n)):
        prod = None
        for i in range(n):
            e = M[i][perm[i]]
            if not e: prod = {}; break
            prod = e if prod is None else pmul(prod, e)
        if prod:
            tot = padd(tot, prod, perm_sign(perm))
    return tot


class Plane:
    def __init__(self, f, nvar, normal, d, k):
        self.f, self.nvar, self.W, self.d, self.k = f, nvar, list(normal), d, k
        self.U = [i for i in range(nvar) if i not in normal]
        self.sigma = (d - 2) * (k + 1)
        self.df = {w: pdiff(f, w) for w in self.W}
        self.hbar = {w: self.restrict(self.df[w]) for w in self.W}   # polys in u (tuples over U)
        self.mon = {}
        self._div = {}
        # socle data
        J = [[{m: v for m, v in pdiff_u(self.hbar[w], j).items()} for j in range(len(self.U))] for w in self.W]
        jac = det_poly(J)
        sgn = perm_sign(self.W + self.U)
        self.jac = {m: (sgn * v) % PR for m, v in jac.items()}
        self.soc_vec = None
        self.setup_socle()

    def restrict(self, g):
        """set normal coordinates to 0; return poly in the U variables"""
        r = {}
        for m, v in g.items():
            if all(m[w] == 0 for w in self.W):
                mu = tuple(m[u] for u in self.U)
                r[mu] = (r.get(mu, 0) + v) % PR
        return {m: v for m, v in r.items() if v}

    def umon(self, deg):
        if deg not in self.mon: self.mon[deg] = monos(deg, len(self.U))
        return self.mon[deg]

    def division_data(self, deg):
        """matrix of (q_w) -> sum q_w hbar_w from C[U]_{deg-d+1}^{k+1} to C[U]_deg, as nmod_mat, with index maps"""
        if deg in self._div: return self._div[deg]
        tgt = self.umon(deg); tix = {m: i for i, m in enumerate(tgt)}
        sdeg = deg - (self.d - 1)
        src = [(w, m) for w in self.W for m in (self.umon(sdeg) if sdeg >= 0 else [])]
        A = nmod_mat(len(tgt), len(src), PR)
        for c, (w, m) in enumerate(src):
            for mh, v in self.hbar[w].items():
                mm = tuple(a + b for a, b in zip(m, mh))
                A[tix[mm], c] = (int(A[tix[mm], c]) + v) % PR
        self._div[deg] = (A, tgt, tix, src)
        return self._div[deg]

    def divide(self, g_u, deg):
        """write g (poly in u, degree deg > socle) as sum q_w hbar_w; returns dict w -> poly in u"""
        A, tgt, tix, src = self.division_data(deg)
        b = nmod_mat(len(tgt), 1, PR)
        for m, v in g_u.items(): b[tix[m], 0] = v
        x = A.solve(b) if A.nrows() == A.ncols() else solve_rect(A, b)
        q = {w: {} for w in self.W}
        for c, (w, m) in enumerate(src):
            v = int(x[c, 0])
            if v: q[w][m] = v
        return q

    def setup_socle(self):
        """basis of (I = (hbar))_sigma and a functional vanishing on it, normalised on jac"""
        s = self.sigma
        A, tgt, tix, src = self.division_data(s)
        # image of A has codim 1; find a left null vector
        At = A.transpose()
        X, nul = At.nullspace()  # vectors y with A^T y = 0  <=> y^T A = 0
        assert nul == 1, nul
        y = [int(X[i, 0]) for i in range(len(tgt))]
        self.soc_tgt, self.soc_tix = tgt, tix
        jv = sum(y[tix[m]] * v for m, v in self.jac.items()) % PR
        assert jv, "Jacobian is in the ideal"
        scale = pow(self.d - 1, self.k + 1, PR) * pow(jv, PR - 2, PR) % PR
        self.soc_vec = [yy * scale % PR for yy in y]

    def phi(self, G):
        """theta_0 on a form G of degree sigma (poly in all variables)"""
        g = self.restrict(G)
        return sum(self.soc_vec[self.soc_tix[m]] * v for m, v in g.items()) % PR

    def theta1(self, G):
        """theta_1 on a form of degree sigma + d"""
        deg = self.sigma + self.d
        g0 = self.restrict(G)
        if g0:
            q = self.divide(g0, deg)
            for w in self.W:
                if q[w]:
                    G = padd(G, pmul(self.lift(q[w]), self.df[w]), -1)
        tot = 0
        for w0 in self.W:
            gw = {}
            for m, v in G.items():
                if m[w0] == 1 and all(m[w] == 0 for w in self.W if w != w0):
                    mu = tuple(m[u] for u in self.U)
                    gw[mu] = (gw.get(mu, 0) + v) % PR
            gw = {m: v for m, v in gw.items() if v}
            if not gw: continue
            q = self.divide(gw, deg - 1)
            tot = (tot + self.phi(self.lift(q[w0]))) % PR
        return tot * pow(self.k + 1, PR - 2, PR) % PR


    def theta(self, L, G):
        """theta_L on a form of degree sigma + d L (jet reduction, Lemma 5, any degree)"""
        if L == 0:
            return self.phi(G)
        deg = self.sigma + self.d * L
        G = dict(G); R = {}
        W = self.W
        for s in range(L + 1):
            # group the terms of G by their exponent vector in the normal variables, at level s
            groups = {}
            for m, v in G.items():
                nu = tuple(m[w] for w in W)
                if sum(nu) == s:
                    mu = tuple(m[u] for u in self.U)
                    g = groups.setdefault(nu, {})
                    g[mu] = (g.get(mu, 0) + v) % PR
            for nu, g in groups.items():
                g = {m: v for m, v in g.items() if v}
                if not g: continue
                q = self.divide(g, deg - s)
                xnu = [0] * self.nvar
                for w, e in zip(W, nu): xnu[w] = e
                for w in W:
                    if not q[w]: continue
                    lq = self.lift(q[w])
                    G = padd(G, pmul(pmul({tuple(xnu): 1}, lq), self.df[w]), -1)
                    iw = W.index(w)
                    if nu[iw]:
                        xm = list(xnu); xm[w] -= 1
                        R = padd(R, pmul({tuple(xm): nu[iw]}, lq))
        return self.theta(L - 1, R) * pow(self.k + L, PR - 2, PR) % PR

    def lift(self, g_u):
        r = {}
        for mu, v in g_u.items():
            m = [0] * self.nvar
            for u, e in zip(self.U, mu): m[u] = e
            r[tuple(m)] = v
        return r


def pdiff_u(g, j):
    r = {}
    for m, v in g.items():
        if m[j]:
            mm = list(m); mm[j] -= 1; mm = tuple(mm)
            r[mm] = (r.get(mm, 0) + v * m[j]) % PR
    return {m: v for m, v in r.items() if v}


def solve_rect(A, b):
    """one solution of A x = b (A has full row rank on the needed part)"""
    m, n = A.nrows(), A.ncols()
    aug = nmod_mat(m, n + 1, PR)
    for i in range(m):
        for j in range(n): aug[i, j] = A[i, j]
        aug[i, n] = b[i, 0]
    R, rk = aug.rref()
    x = nmod_mat(n, 1, PR)
    for i in range(rk):
        row = [int(R[i, j]) for j in range(n + 1)]
        j0 = next(j for j in range(n + 1) if row[j])
        assert j0 < n, "not divisible"
        x[j0, 0] = row[n]
    return x


def random_poly(deg, nv, rng, vars_allowed=None):
    p = {}
    for m in monos(deg, nv):
        if vars_allowed is not None and any(m[i] for i in range(nv) if i not in vars_allowed): continue
        p[m] = rng.randrange(PR)
    return {m: v for m, v in p.items() if v}


class TwoPlanesD:
    """two k-planes meeting in a P^(k-c):  groups A, B (size c), common C (size k-c+1), rest R (size k+1-c)
       f = sum_{i in A, j in B} x_i x_j L_ij + sum_{r in R} x_r Q_r ;  Pi1 = V(A u R) = span(B, C),  Pi2 = V(B u R) = span(A, C)."""
    def __init__(self, d, k, seed, M_override=None, c=None):
        rng = random.Random(seed)
        if c is None: c = {3: 3, 4: 2}[d]
        self.d, self.k, self.c = d, k, c
        self.nvar = nv = 2 * k + 2
        c0 = k - c + 1; r = k + 1 - c
        A = list(range(c)); B = list(range(c, 2 * c)); C = list(range(2 * c, 2 * c + c0)); R = list(range(2 * c + c0, nv))
        assert len(R) == r
        self.A, self.B, self.C, self.R = A, B, C, R
        self.pidx = C[0] if C else None
        f = {}
        self.L = {}
        for i in A:
            for j in B:
                L = random_poly(d - 2, nv, rng)
                self.L[(i, j)] = L
                f = padd(f, pmul({tuple(1 if t in (i, j) else 0 for t in range(nv)): 1}, L))
        self.Qd = {}
        for rr in R:
            Q = random_poly(d - 1, nv, rng)
            self.Qd[rr] = Q
            f = padd(f, pmul({tuple(1 if t == rr else 0 for t in range(nv)): 1}, Q))
        if M_override is not None and len(C) == 1:
            pidx = C[0]
            for (i, j), val in M_override.items():
                mp = tuple(d - 2 if t == pidx else 0 for t in range(nv))
                mono = tuple(1 if t in (i, j) else 0 for t in range(nv))
                mono = tuple(a + b for a, b in zip(mono, mp))
                cur = f.get(mono, 0)
                old = self.L[(i, j)].get(mp, 0)
                f[mono] = (cur - old + val) % PR
                self.L[(i, j)][mp] = val % PR
                if not f[mono]: del f[mono]
        self.f = f
        self.P1 = Plane(f, nv, A + R, d, k)
        self.P2 = Plane(f, nv, B + R, d, k)
        self.sigma = (d - 2) * (k + 1)
        if len(C) == 1:
            pidx = C[0]
            self.Mp = [[self.L[(i, j)].get(tuple(d - 2 if t == pidx else 0 for t in range(nv)), 0) for j in B] for i in A]
        else:
            self.Mp = None

    def dphi_matrices(self):
        """M_j[P, A] = phi_j(P A), P in S_{sigma-d}, A in S_d"""
        nv = self.nvar
        Ps = monos(self.sigma - self.d, nv); As = monos(self.d, nv)
        out = []
        for pl in (self.P1, self.P2):
            M = nmod_mat(len(Ps), len(As), PR)
            for a, mA in enumerate(As):
                for i, mP in enumerate(Ps):
                    m = tuple(x + y for x, y in zip(mA, mP))
                    v = pl.phi({m: 1})
                    if v: M[i, a] = v
            out.append(M)
        return Ps, As, out[0], out[1]
