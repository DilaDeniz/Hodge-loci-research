"""Double covers: two split k-planes on X = V(w^2 + w H + g) in P(1^(2k+1), e), a double cover of P^(2k) branched along a
hypersurface of degree 2e (exact mod p).

A k-plane Pi in P^(2k) on which the branch form is a square lifts to two k-planes Pi^+-; after the change w -> w - h the
lift is the coordinate subspace V(x_W, w).  Two such lifts over planes meeting in L = P^(k-c):
   F = w^2 + w H(x) + sum_{a in A, b in B} x_a x_b L_ab(x) + sum_{rho in R} x_rho Q_rho(x),
   deg H = e, deg L = 2e-2, deg Q = 2e-1;  Pi1 = V(x_A, x_R, w), Pi2 = V(x_B, x_R, w).
The variable w is normal to both planes, like the group R: by similarity Theorem E becomes
   excess = dim ker( det M_L : Lambda_L,e_c -> Lambda_L,2e ),  Lambda_L = C[L] / (Q_rho|L, H|L),  e_c = 2e - c(2e-2),
and the same proof applies (every ring involved is an ordinary complete intersection in the plane coordinates).
The period functional of a split plane is the Grothendieck residue on Pi = P^k with respect to hbar_w = dF/dx_w|Pi
(degrees 2e-1 for x-normals, e for w), normalised by phi(sgn det dhbar/du) = prod deg hbar_w."""
import sys, itertools, random
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from ci_planes import PR, monos, padd, pmul, pdiff, perm_sign, det_poly, nmod_mat, vstack, stack_rank


def wmonos(deg, nx, e):
    """monomials in x_0..x_(nx-1) (weight 1) and w (weight e) of weighted degree deg"""
    out = []
    j = 0
    while e * j <= deg:
        for mx in monos(deg - e * j, nx): out.append(mx + (j,))
        j += 1
    return out


class WPlane:
    def __init__(self, F, nv, wt, W, k):
        self.F, self.nv, self.wt, self.k = F, nv, wt, k
        self.W = list(W); self.U = [i for i in range(nv) if i not in W]
        assert len(self.U) == k + 1 and all(wt[u] == 1 for u in self.U)
        self.degF = max(sum(m[i] * wt[i] for i in range(nv)) for m in F)
        self.hbar = {w: self.restrict(pdiff(F, w)) for w in self.W}
        self.dh = {w: self.degF - wt[w] for w in self.W}
        self.sigma = sum(self.dh[w] - 1 for w in self.W)
        self.nu = k + 1
        self._img = {}
        jac = det_poly([[pdiff(self.hbar[w], j) for j in range(self.nu)] for w in self.W])
        sgn = perm_sign(self.W + self.U)
        A, tgt, tix = self.image(self.sigma)
        X, nul = A.transpose().nullspace()
        assert nul == 1, f"socle dimension {nul}"
        yv = [int(X[i, 0]) for i in range(A.nrows())]
        val = sum(yv[tix[m]] * v for m, v in jac.items()) % PR
        assert val
        target = 1
        for w in self.W: target = target * self.dh[w] % PR
        scale = sgn * target * pow(val, PR - 2, PR) % PR
        self.yv = [v * scale % PR for v in yv]; self.tix = tix

    def restrict(self, H):
        out = {}
        for m, v in H.items():
            if all(m[w] == 0 for w in self.W):
                mu = tuple(m[u] for u in self.U)
                out[mu] = (out.get(mu, 0) + v) % PR
        return {m: v for m, v in out.items() if v}

    def lift(self, g):
        out = {}
        for mu, v in g.items():
            m = [0] * self.nv
            for j, u in enumerate(self.U): m[u] = mu[j]
            out[tuple(m)] = v
        return out

    def image(self, D):
        if D in self._img: return self._img[D][:3]
        tgt = monos(D, self.nu); tix = {m: i for i, m in enumerate(tgt)}
        src = [(w, m) for w in self.W if D - self.dh[w] >= 0 for m in monos(D - self.dh[w], self.nu)]
        A = nmod_mat(len(tgt), max(len(src), 1), PR)
        for c, (w, m) in enumerate(src):
            for mh, v in self.hbar[w].items():
                mm = tuple(a + b for a, b in zip(m, mh))
                A[tix[mm], c] = (int(A[tix[mm], c]) + v) % PR
        self._img[D] = (A, tgt, tix, src)
        return self._img[D][:3]

    def _solver(self, D):
        key = ('s', D)
        if key in self._img: return self._img[key]
        A, tgt, tix = self.image(D)
        R, rk = A.rref()
        piv = [next(j for j in range(A.ncols()) if int(R[i, j])) for i in range(rk)]
        Ap = nmod_mat(A.nrows(), rk, PR)
        for i in range(A.nrows()):
            for jj, j in enumerate(piv): Ap[i, jj] = A[i, j]
        R2, rk2 = Ap.transpose().rref()
        rows = [next(j for j in range(Ap.nrows()) if int(R2[i, j])) for i in range(rk2)]
        Sq = nmod_mat(rk, rk, PR)
        for ii, i in enumerate(rows):
            for jj in range(rk): Sq[ii, jj] = Ap[i, jj]
        self._img[key] = (piv, rows, Sq.inv(), Ap)
        return self._img[key]

    def divide(self, g, D):
        A, tgt, tix = self.image(D); src = self._img[D][3]
        vec = [0] * len(tgt)
        for m, v in g.items(): vec[tix[m]] = v
        piv, rows, Sinv, Ap = self._solver(D)
        xs = Sinv * nmod_mat(len(rows), 1, [vec[i] for i in rows], PR)
        xp = [int(xs[i, 0]) for i in range(len(piv))]
        chk = Ap * nmod_mat(len(piv), 1, xp, PR)
        assert all(int(chk[i, 0]) == vec[i] % PR for i in range(len(vec))), f"not in (hbar) in degree {D}"
        q = {w: {} for w in self.W}
        for jj, j in enumerate(piv):
            if xp[jj]:
                w, m = src[j]; q[w][m] = xp[jj]
        return q

    def phi(self, H):
        h = self.restrict(H)
        return sum(self.yv[self.tix[m]] * v for m, v in h.items() if m in self.tix) % PR

    def theta1(self, H):
        D = self.sigma + self.degF
        g0 = self.restrict(H)
        if g0:
            q = self.divide(g0, D)
            for w in self.W:
                if q[w]: H = padd(H, pmul(self.lift(q[w]), pdiff(self.F, w)), -1)
        tot = 0
        for w0 in self.W:
            gw = {}
            for m, v in H.items():
                if m[w0] == 1 and all(m[w] == 0 for w in self.W if w != w0):
                    mu = tuple(m[u] for u in self.U)
                    gw[mu] = (gw.get(mu, 0) + v) % PR
            gw = {m: v for m, v in gw.items() if v}
            if not gw: continue
            q = self.divide(gw, D - self.wt[w0])
            tot = (tot + self.phi(self.lift(q[w0]))) % PR
        return tot * pow(self.k + 1, PR - 2, PR) % PR


class TwoPlanesDC:
    def __init__(self, e, k, c, seed=1):
        rng = random.Random(seed)
        self.e, self.k, self.c = e, k, c
        nx = 2 * k + 1; self.nx = nx; nv = nx + 1; self.nv = nv
        self.wt = [1] * nx + [e]; widx = nx
        c0 = k - c + 1
        A = list(range(c)); B = list(range(c, 2 * c)); C = list(range(2 * c, 2 * c + c0)); R = list(range(2 * c + c0, nx))
        assert len(R) == k - c
        self.A, self.B, self.C, self.R = A, B, C, R
        unit = lambda *idx: tuple(sum(1 for t in idx if t == s) for s in range(nv))
        rp = lambda deg: {m + (0,): rng.randrange(1, PR) for m in monos(deg, nx)} if deg >= 0 else {}
        self.L, self.Q = {}, {}
        F = {unit(widx, widx): 1}
        self.H = rp(e)
        F = padd(F, pmul({unit(widx): 1}, self.H))
        for a in A:
            for b in B:
                self.L[(a, b)] = rp(2 * e - 2); F = padd(F, pmul({unit(a, b): 1}, self.L[(a, b)]))
        for rho in R:
            self.Q[rho] = rp(2 * e - 1); F = padd(F, pmul({unit(rho): 1}, self.Q[rho]))
        self.F = F
        self.P1 = WPlane(F, nv, self.wt, A + R + [widx], k)
        self.P2 = WPlane(F, nv, self.wt, B + R + [widx], k)
        self.degP = 2 * e * k - (nx + e)
        assert self.P1.sigma == self.degP + 2 * e

    def dphi(self):
        Ps = wmonos(self.degP, self.nx, self.e); As = wmonos(2 * self.e, self.nx, self.e)
        Ms = []
        for pl in (self.P1, self.P2):
            M = nmod_mat(len(Ps), len(As), PR)
            for a, mA in enumerate(As):
                for i, mP in enumerate(Ps):
                    v = pl.phi({tuple(x + y for x, y in zip(mA, mP)): 1})
                    if v: M[i, a] = v
            Ms.append(M)
        return Ps, As, Ms[0], Ms[1]

    def hodge(self):
        """h^(k+1,k-1) = dim of S_degP modulo the Jacobian ideal"""
        Ps = wmonos(self.degP, self.nx, self.e); pix = {m: i for i, m in enumerate(Ps)}
        gens = []
        for j in range(self.nv):
            dF = pdiff(self.F, j)
            ddeg = 2 * self.e - self.wt[j]
            for m in wmonos(self.degP - ddeg, self.nx, self.e): gens.append(pmul(dF, {m: 1}))
        if not gens: return len(Ps)
        M = nmod_mat(len(Ps), len(gens), PR)
        for c_, p in enumerate(gens):
            for m, v in p.items(): M[pix[m], c_] = v
        return len(Ps) - M.rank()


def hilb_mixed(degs, j):
    """Hilbert function of a complete intersection with generators of the given degrees in len(degs) variables"""
    if j < 0: return 0
    poly = [1] + [0] * j
    for a in degs:
        new = [0] * (j + 1)
        for i, x in enumerate(poly):
            if x:
                for t in range(min(a, j + 1 - i)): new[i + t] += x
        poly = new
    return poly[j]


def predicted(e, k, c):
    """(excess, excess at lambda_c) from the Hilbert function: Lambda_L has k-c generators of degree 2e-1 and one of degree e"""
    ec = 2 * e - c * (2 * e - 2)
    if ec < 0: return 0, 0
    degs = [2 * e - 1] * (k - c) + [e]
    he = hilb_mixed(degs, ec)
    return max(0, he - hilb_mixed(degs, 2 * e)), he


def computed(X):
    Ps, As, M1, M2 = X.dphi()
    cz = vstack(M1, M2).rank()
    lc = (-1) ** (X.c + 1)
    return cz, cz - stack_rank([M1, M2], [1, 7]), cz - stack_rank([M1, M2], [1, lc % PR]), len(Ps)


if __name__ == "__main__":
    cases = [tuple(int(t) for t in s.split(",")) for s in sys.argv[1:]] or [
        (2, 1, 1), (3, 1, 1), (4, 1, 1), (2, 2, 1), (2, 2, 2), (3, 2, 1), (3, 2, 2), (4, 2, 1), (2, 3, 1), (2, 3, 2), (2, 3, 3),
        (3, 3, 1), (2, 4, 1), (2, 4, 2), (2, 4, 3)]
    print("double covers of P^(2k) branched in degree 2e, split k-planes meeting in P^(k-c):")
    for (e, k, c) in cases:
        X = TwoPlanesDC(e, k, c)
        pe, pc = predicted(e, k, c)
        cz, eg, ec, nP = computed(X)
        h = X.hodge()
        print(f"   e={e} k={k} c={c}: h^(k+1,k-1)={h}, codim TV_Z={cz}, rank dPhi={cz - eg};  formula {pe} / {pc};  computed {eg} / {ec}"
              f"  (lambda_c={(-1) ** (c + 1)})   agree: {(pe, pc) == (eg, ec)}", flush=True)
