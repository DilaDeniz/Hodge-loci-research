"""Two k-planes meeting in a P^(k-c) on a complete intersection X = V(f_1, ..., f_r) of dimension 2k (exact mod p).

Cayley trick: F = sum_i y_i f_i in S = C[x_0..x_n, y_1..y_r], bidegrees x_j = (0, 1), y_i = (1, -d_i), F = (1, 0),
n = 2k + r, D = sum d_i, b = D - n - 1.  H^{2k-q, q}_prim(X) = R_(q, b), R = S / J, J = (dF/dx_j, f_i).
NL(delta) is cut out by Phi_P = int_delta Res(P Omega / F^k), P in S_(k-1, b), and dPhi_P(A) = -k phi_delta(P A) for A in S_(1, 0).

Period functional of a linear k-plane Pi = V(x_w : w in W), |W| = k + r:  on the critical bidegree (k, b),
   phi_Pi(H) = toric (Cox) residue of H|Pi with respect to G_w = (dF/dx_w)|Pi, w in W, on the Cox ring C[u, y] of P(E|Pi),
normalised by phi_Pi(Delta) = sgn(W, U), where Delta is the toric Jacobian: y_r Delta = det[dG/du | dG/dy_1..y_(r-1)]
modulo (G).  For r = 1 this is the residue of the hypersurface code (twoplanes_d.py) divided by (d-1)^(k+1).

Configuration (as in twoplanes_d.py): groups A, B of size c, common group C (size k-c+1), rest R (size k+r-c);
   f_i = sum_{a in A, b in B} x_a x_b L^i_ab + sum_{rho in R} x_rho Q^i_rho,  Pi1 = V(A u R),  Pi2 = V(B u R)."""
import itertools, random, sys
from flint import nmod_mat

PR = 1000003


def monos(deg, nv):
    if nv == 0: return [()] if deg == 0 else []
    if nv == 1: return [(deg,)] if deg >= 0 else []
    return [(e,) + t for e in range(deg, -1, -1) for t in monos(deg - e, nv - 1)]


def padd(a, b, c=1):
    out = dict(a)
    for m, v in b.items():
        out[m] = (out.get(m, 0) + c * v) % PR
        if not out[m]: del out[m]
    return out


def pmul(a, b):
    out = {}
    for ma, va in a.items():
        for mb, vb in b.items():
            m = tuple(x + y for x, y in zip(ma, mb))
            out[m] = (out.get(m, 0) + va * vb) % PR
    return {m: v for m, v in out.items() if v}


def pdiff(a, i):
    out = {}
    for m, v in a.items():
        if m[i]:
            mm = list(m); mm[i] -= 1; mm = tuple(mm)
            out[mm] = (out.get(mm, 0) + v * m[i]) % PR
    return {m: v for m, v in out.items() if v}


def perm_sign(seq):
    s, seq = 1, list(seq)
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]: s = -s
    return s


def det_poly(M):
    n = len(M); tot = {}
    for perm in itertools.permutations(range(n)):
        prod = None
        for i in range(n):
            e = M[i][perm[i]]
            if not e: prod = {}; break
            prod = e if prod is None else pmul(prod, e)
        if prod: tot = padd(tot, prod, perm_sign(perm))
    return tot


def random_poly(deg, nv, rng, allowed=None):
    p = {}
    for m in monos(deg, nv):
        if allowed is not None and any(m[i] for i in range(nv) if i not in allowed): continue
        v = rng.randrange(PR)
        if v: p[m] = v
    return p


def bimonos(a, b, nu, degs):
    """monomials (u-exponents + y-exponents) of bidegree (a, b) in C[u (nu vars), y (deg (1, -d_i))]"""
    out = []
    for beta in monos(a, len(degs)):
        e = b + sum(bi * di for bi, di in zip(beta, degs))
        if e < 0: continue
        for mu in monos(e, nu): out.append(mu + beta)
    return out


def left_null(A):
    X, nul = A.transpose().nullspace()
    return [[int(X[i, j]) for i in range(A.nrows())] for j in range(nul)]


def in_span(cols_mat, vec):
    """solve cols_mat x = vec; return x (list) or None"""
    m, n = cols_mat.nrows(), cols_mat.ncols()
    aug = nmod_mat(m, n + 1, PR)
    for i in range(m):
        for j in range(n): aug[i, j] = cols_mat[i, j]
        aug[i, n] = vec[i]
    R, rk = aug.rref()
    sol = [0] * n
    for i in range(rk):
        row = [int(R[i, j]) for j in range(n + 1)]
        j0 = next(j for j in range(n + 1) if row[j])
        if j0 == n: return None
        sol[j0] = row[n]
    return sol


class CIPlane:
    def __init__(self, fs, degs, nx, W, k, removed=None, a=None):
        self.fs, self.degs, self.nx, self.r, self.k = fs, list(degs), nx, len(degs), k
        self.a = a
        self.W = list(W); self.U = [i for i in range(nx) if i not in W]
        assert len(self.W) == k + self.r and len(self.U) == k + 1
        self.n = nx - 1; self.b = sum(degs) - self.n - 1
        self.nv = nx + self.r; self.Yix = list(range(nx, nx + self.r))
        F = {}
        for i, f in enumerate(fs):
            F = padd(F, pmul({tuple(1 if t == nx + i else 0 for t in range(self.nv)): 1}, f))
        self.F = F
        self.G = {w: self.restrict(pdiff(F, w)) for w in self.W}
        self.nu = k + 1
        self._img = {}
        self.setup(removed)

    def restrict(self, H):
        """set x_W = 0; return poly on (U, Y)"""
        out = {}
        for m, v in H.items():
            if all(m[w] == 0 for w in self.W):
                mm = tuple(m[u] for u in self.U) + tuple(m[y] for y in self.Yix)
                out[mm] = (out.get(mm, 0) + v) % PR
        return {m: v for m, v in out.items() if v}

    def image(self, a, b):
        """matrix of (q_w) -> sum q_w G_w into bidegree (a, b), with target index"""
        key = (a, b)
        if key in self._img: return self._img[key]
        tgt = bimonos(a, b, self.nu, self.degs); tix = {m: i for i, m in enumerate(tgt)}
        src = [(w, m) for w in self.W for m in bimonos(a - 1, b + 1, self.nu, self.degs)]
        A = nmod_mat(len(tgt), max(len(src), 1), PR)
        for c, (w, m) in enumerate(src):
            for mg, v in self.G[w].items():
                mm = tuple(x + y for x, y in zip(m, mg))
                A[tix[mm], c] = (int(A[tix[mm], c]) + v) % PR
        self._img[key] = (A, tgt, tix)
        return self._img[key]

    def setup(self, removed=None):
        """removed: column of the Jacobian matrix [dG/du | dG/dy] left out (an x-index in U or ('y', i)); the toric
        Jacobian Delta satisfies z * Delta = minor (mod G), z the removed variable.  Default: try y_r, ..., y_1."""
        k, b = self.k, self.b
        A, tgt, tix = self.image(k, b)
        nul = left_null(A)
        assert len(nul) == 1, f"critical piece has dimension {len(nul)}"
        yv = nul[0]
        e = next(m for i, m in enumerate(tgt) if yv[i])      # a monomial representing the generator of R_crit
        sgn = perm_sign(self.W + self.U)
        if removed is None or removed == 'cone':
            self._cone_normalise(yv, tix, sgn)
            return
        cands = [removed]
        for rem in cands:
            if isinstance(rem, tuple):
                zpos = self.nu + rem[1]; zdeg = (1, -self.degs[rem[1]])
            else:
                zpos = self.U.index(rem); zdeg = (0, 1)
            cols = [j for j in range(self.nu + self.r) if j != zpos]
            minor = det_poly([[pdiff(self.G[w], j) for j in cols] for w in self.W])
            A2, tgt2, tix2 = self.image(k + zdeg[0], b + zdeg[1])
            ze = list(e); ze[zpos] += 1; ze = tuple(ze)
            if in_span(A2, [1 if m == ze else 0 for m in tgt2]) is not None:
                continue                                       # z kills R_crit: this column cannot be used
            Mcols = nmod_mat(A2.nrows(), A2.ncols() + 1, PR)
            for i in range(A2.nrows()):
                for j in range(A2.ncols()): Mcols[i, j] = A2[i, j]
            Mcols[tix2[ze], A2.ncols()] = 1
            vec = [0] * len(tgt2)
            for m, v in minor.items(): vec[tix2[m]] = v
            sol = in_span(Mcols, vec)
            assert sol is not None, "minor is not z times a critical element"
            c = sol[-1]
            if not c: continue
            # sign of the removed column's position (Laplace convention): (-1)^(position)
            csign = -1 if (self.nu + self.r - 1 - zpos) % 2 else 1
            scale = sgn * csign * pow(c * yv[tix[e]] % PR, PR - 2, PR) % PR
            self.yv = [v * scale % PR for v in yv]; self.tix = tix; self.removed = rem
            return
        raise AssertionError("no usable column for the toric Jacobian")

    def _cone_normalise(self, yv, tix, sgn):
        """CCD, Theorem 0.2: for the maximal cone sigma of P(E|Pi) spanned by all rays except u_a (a = self.a, the
        common point) and y_r, write G_w = A_w0 (u_a y_r) + sum_{z in sigma} A_wz z; then Delta_sigma = det(A) has
        toric residue +-1/det(eta_sigma), the same for every plane with the same combinatorics.  phi(Delta_sigma) = sgn."""
        nu, r = self.nu, self.r
        a = self.U.index(self.a)
        others = [l for l in range(nu) if l != a]
        cols = ['z0'] + others + [nu + i for i in range(r - 1)]
        cix = {c_: j for j, c_ in enumerate(cols)}
        A = [[{} for _ in cols] for _ in self.W]
        for row, w in enumerate(self.W):
            for m, v in self.G[w].items():
                yi = next(i for i in range(r) if m[nu + i])        # G is linear in y
                if yi < r - 1:
                    mm = list(m); mm[nu + yi] -= 1
                    A[row][cix[nu + yi]] = padd(A[row][cix[nu + yi]], {tuple(mm): v})
                else:
                    l = next((l for l in others if m[l]), None)
                    mm = list(m)
                    if l is not None:
                        mm[l] -= 1; A[row][cix[l]] = padd(A[row][cix[l]], {tuple(mm): v})
                    else:
                        mm[a] -= 1; mm[nu + r - 1] -= 1; A[row][0] = padd(A[row][0], {tuple(mm): v})
        Delta = det_poly(A)
        val = sum(yv[tix[m]] * v for m, v in Delta.items()) % PR
        assert val, "Delta_sigma lies in the ideal"
        scale = sgn * pow(val, PR - 2, PR) % PR
        self.yv = [x * scale % PR for x in yv]; self.tix = tix; self.removed = 'cone'

    def lift(self, g):
        """poly on (U, Y) -> poly on all variables"""
        out = {}
        for mm, v in g.items():
            m = [0] * self.nv
            for j, u in enumerate(self.U): m[u] = mm[j]
            for i, y in enumerate(self.Yix): m[y] = mm[self.nu + i]
            out[tuple(m)] = v
        return out

    def _solver(self, a, b):
        """cached: pivot columns of the image matrix and the inverse of an invertible square submatrix"""
        key = ('solver', a, b)
        if key in self._img: return self._img[key]
        A, tgt, tix = self.image(a, b)
        R, rk = A.rref()
        piv = []
        for i in range(rk):
            piv.append(next(j for j in range(A.ncols()) if int(R[i, j])))
        Ap = nmod_mat(A.nrows(), rk, PR)
        for i in range(A.nrows()):
            for jj, j in enumerate(piv): Ap[i, jj] = A[i, j]
        R2, rk2 = Ap.transpose().rref()
        rows = [next(j for j in range(Ap.nrows()) if int(R2[i, j])) for i in range(rk2)]
        Sq = nmod_mat(rk, rk, PR)
        for ii, i in enumerate(rows):
            for jj in range(rk): Sq[ii, jj] = Ap[i, jj]
        Sinv = Sq.inv()
        self._img[key] = (piv, rows, Sinv, Ap)
        return self._img[key]

    def divide(self, g, a, b):
        """write g (poly on (U, Y) of bidegree (a, b)) as sum_w q_w G_w; returns dict w -> poly on (U, Y)"""
        A, tgt, tix = self.image(a, b)
        src = [(w, m) for w in self.W for m in bimonos(a - 1, b + 1, self.nu, self.degs)]
        vec = [0] * len(tgt)
        for m, v in g.items(): vec[tix[m]] = v
        piv, rows, Sinv, Ap = self._solver(a, b)
        rhs = nmod_mat(len(rows), 1, [vec[i] for i in rows], PR)
        xs = Sinv * rhs
        xp = [int(xs[i, 0]) for i in range(len(piv))]
        chk = Ap * nmod_mat(len(piv), 1, xp, PR)
        assert all(int(chk[i, 0]) == vec[i] % PR for i in range(len(vec))), f"not in (G) at bidegree {(a, b)}"
        sol = [0] * A.ncols()
        for jj, j in enumerate(piv): sol[j] = xp[jj]
        q = {w: {} for w in self.W}
        for c_, (w, m) in enumerate(src):
            if c_ < len(sol) and sol[c_]: q[w][m] = sol[c_]
        return q

    def theta1(self, H):
        """second-order functional on bidegree (k+1, b): jet reduction with the vector fields d/dx_w, w in W"""
        k, b = self.k, self.b
        g0 = self.restrict(H)
        if g0:
            q = self.divide(g0, k + 1, b)
            for w in self.W:
                if q[w]: H = padd(H, pmul(self.lift(q[w]), pdiff(self.F, w)), -1)
        tot = 0
        for w0 in self.W:
            gw = {}
            for m, v in H.items():
                if m[w0] == 1 and all(m[w] == 0 for w in self.W if w != w0):
                    mm = tuple(m[u] for u in self.U) + tuple(m[y] for y in self.Yix)
                    gw[mm] = (gw.get(mm, 0) + v) % PR
            gw = {m: v for m, v in gw.items() if v}
            if not gw: continue
            q = self.divide(gw, k + 1, b - 1)
            tot = (tot + self.phi(self.lift(q[w0]))) % PR
        return tot * pow(k + 1, PR - 2, PR) % PR

    def phi(self, H):
        h = self.restrict(H)
        return sum(self.yv[self.tix[m]] * v for m, v in h.items() if m in self.tix) % PR


class TwoPlanesCI:
    def __init__(self, degs, k, c, seed=1, removed=None, N=None):
        rng = random.Random(seed)
        self.degs, self.k, self.c = list(degs), k, c
        r = len(degs); self.r = r
        n = 2 * k + r; nx = n + 1; self.nx = nx
        c0 = k - c + 1
        A = list(range(c)); B = list(range(c, 2 * c)); C = list(range(2 * c, 2 * c + c0)); R = list(range(2 * c + c0, nx))
        assert len(R) == k + r - c
        self.A, self.B, self.C, self.R = A, B, C, R
        nv = nx + r; self.nv = nv
        e = lambda *idx: tuple(sum(1 for t in idx if t == s) for s in range(nv))
        self.fs = []
        self.Lc, self.Qc = {}, {}          # coefficient forms L^i_ab, Q^i_rho (for the excess formula)
        for d in degs:
            f = {}
            for ia, a in enumerate(A):
                for ib, bb in enumerate(B):
                    Lab = random_poly(d - 2, nv, rng, range(nx))
                    if N is not None and d == 2 and len(self.fs) == 0:
                        Lab = {tuple([0] * nv): N[ia][ib] % PR} if N[ia][ib] % PR else {}
                    f = padd(f, pmul({e(a, bb): 1}, Lab))
                    self.Lc.setdefault(len(self.fs), {})[(a, bb)] = Lab
            for rho in R:
                Qr = random_poly(d - 1, nv, rng, range(nx))
                self.Qc.setdefault(len(self.fs), {})[rho] = Qr
                f = padd(f, pmul({e(rho): 1}, Qr))
            self.fs.append(f)
        a = C[0] if C else B[0]
        self.P1 = CIPlane(self.fs, degs, nx, A + R, k, removed, a if C else B[0])
        self.P2 = CIPlane(self.fs, degs, nx, B + R, k, self.P1.removed, a if C else A[0])
        self.b = self.P1.b
        self.F = self.P1.F

    def full_bimonos(self, a, b):
        """monomials in all variables (x, y) of bidegree (a, b)"""
        out = []
        for beta in monos(a, self.r):
            ex = b + sum(bi * di for bi, di in zip(beta, self.degs))
            if ex < 0: continue
            for mx in monos(ex, self.nx): out.append(mx + beta)
        return out

    def dphi(self):
        Ps = self.full_bimonos(self.k - 1, self.b); As = self.full_bimonos(1, 0)
        Ms = []
        for pl in (self.P1, self.P2):
            M = nmod_mat(len(Ps), len(As), PR)
            for a, mA in enumerate(As):
                for i, mP in enumerate(Ps):
                    v = pl.phi({tuple(x + y for x, y in zip(mA, mP)): 1})
                    if v: M[i, a] = v
            Ms.append(M)
        return Ps, As, Ms[0], Ms[1]

    def direct_codims(self, As):
        """codim in S_(1,0) of  I-part + J_(1,0)  for I = I(Pi1), I(Pi2), I(Pi1) cap I(Pi2)"""
        nx, nv, r = self.nx, self.nv, self.r
        aix = {m: i for i, m in enumerate(As)}
        J = []
        for j in range(nx):
            dF = pdiff(self.F, j)
            for l in range(nx):
                J.append(pmul(dF, {tuple(1 if t == l else 0 for t in range(nv)): 1}))
        for i, f in enumerate(self.fs):
            for i2, d2 in enumerate(self.degs):
                dm = d2 - self.degs[i]
                if dm < 0: continue
                for mx in monos(dm, nx):
                    J.append(pmul(f, {mx + tuple(1 if t == i2 else 0 for t in range(r)): 1}))
        out = []
        W1, W2 = set(self.A + self.R), set(self.B + self.R)
        for test in (lambda m: any(m[w] for w in W1), lambda m: any(m[w] for w in W2),
                     lambda m: any(m[w] for w in W1) and any(m[w] for w in W2)):
            vecs = [{m: 1} for m in As if test(m)] + J
            M = nmod_mat(len(As), len(vecs), PR)
            for c_, p in enumerate(vecs):
                for m, v in p.items(): M[aix[m], c_] = v
            out.append(len(As) - M.rank())
        return out


def stack_rank(Ms, coeffs):
    M1 = Ms[0]
    tot = nmod_mat(M1.nrows(), M1.ncols(), PR)
    for i in range(M1.nrows()):
        for j in range(M1.ncols()):
            tot[i, j] = sum(c * int(M[i, j]) for c, M in zip(coeffs, Ms)) % PR
    return tot.rank()


def vstack(M1, M2):
    st = nmod_mat(M1.nrows() + M2.nrows(), M1.ncols(), PR)
    for i in range(M1.nrows()):
        for j in range(M1.ncols()):
            st[i, j] = M1[i, j]; st[M1.nrows() + i, j] = M2[i, j]
    return st


def report(degs, k, c, seed=1, lams=(1, -1, 2, -2, 3, 7)):
    X = TwoPlanesCI(degs, k, c, seed)
    Ps, As, M1, M2 = X.dphi()
    cz = vstack(M1, M2).rank()
    d1, d2, dz = X.direct_codims(As)
    ranks = {lam: stack_rank([M1, M2], [1, lam % PR]) for lam in lams}
    rgen = max(ranks.values())
    exc = [lam for lam, rk in ranks.items() if rk < rgen]
    print(f"degs={tuple(degs)} k={k} c={c} seed={seed}: h^(k+1,k-1)-space {len(Ps)} P, {len(As)} A;"
          f"  rank phi_1 = {M1.rank()}, phi_2 = {M2.rank()} (direct codim V_Pi: {d1}, {d2});"
          f"  codim T V_Z = {cz} (direct {dz});  rank dPhi_lam = {ranks}  -> excess {cz - rgen}"
          + (f", rank drops at lam = {exc}" if exc else ""), flush=True)
    return X


if __name__ == "__main__":
    for s in sys.argv[1:]:
        parts = s.split(":")
        degs = [int(t) for t in parts[0].split(",")]
        k, c = int(parts[1]), int(parts[2])
        report(degs, k, c)
