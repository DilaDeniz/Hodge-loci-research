"""Theorem E for complete intersections in Gr(2,n): formula versus the rank of dPhi (exact mod p).

For two planes Pi1, Pi2 (sigma or rho) meeting in L, with plane rings Lambda_j = C[Pi_j, z] / a_j (a_j = J|_Pi_j,
saturated), put
   Lambda_L = C[L, z] / (a_1|_L + a_2|_L),
   theta    = generator of Ann_{Lambda_1}(I(L)),  theta_L = theta|_L   (the analogue of det M_L),
and predict  excess = dim (Lambda_L / theta_L Lambda_L)_(k-1,b)  (lambda generic),  dim Lambda_L,(k-1,b)  (lambda_c).
The abelian/non-abelian bridge: on P^{n-1} x P^{n-1} these are the y_1-degree-0 (SL_2-invariant) parts of the toric
rings of the lifted planes P(V_a) x P(V_b), where Theorem E_CI holds."""
import sys, itertools
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from grci import *
from twoplanes_gr import TwoPlanes, conf


def common_coords(P1, P2):
    return sorted(set(P1.rmap) & set(P2.rmap))


class LData:
    def __init__(self, T):
        self.T = T; X = T.X
        self.P1, self.P2 = X.planes
        self.cc = common_coords(self.P1, self.P2)
        self.nL = len(self.cc)
        # restriction maps C[P_j] -> C[L]: variable t of P_j -> (L var index, sign) or None
        self.res = []
        for P in (self.P1, self.P2):
            mp = {}
            for li, pq in enumerate(self.cc):
                t, s = P.rmap[pq]
                mp[t] = (li, s)
            self.res.append(mp)

    def to_L(self, pi, poly):
        """restrict a poly on (P_pi vars, z) to (L vars, z)"""
        P = (self.P1, self.P2)[pi]; mp = self.res[pi]; r = self.T.r
        out = {}
        for m, v in poly.items():
            if any(m[t] and t not in mp for t in range(P.nv)): continue
            e = [0] * self.nL; s = 1
            for t in range(P.nv):
                if m[t]:
                    li, sg = mp[t]; e[li] += m[t]; s *= sg ** m[t]
            mm = tuple(e) + tuple(m[P.nv:])
            out[mm] = (out.get(mm, 0) + v * s) % PR
        return {a: b for a, b in out.items() if b}

    def L_gens(self):
        gens = []
        for pi in range(2):
            for (ga, gb, g) in self.T.rings[pi].gens:
                gl = self.to_L(pi, g)
                if gl: gens.append((ga, gb, gl))
        return gens

    def ann_theta(self, maxq=None, verbose=False):
        """minimal-degree generator of Ann_{Lambda_1}(I(L)); returns (degree, poly on P1) or None"""
        R = self.T.rings[0]; P = self.P1; k, b = self.T.k, self.T.b; degs = self.T.degs
        nonL = [t for t in range(P.nv) if t not in self.res[0]]
        if not nonL: return None
        found = []
        maxq = k if maxq is None else maxq
        for q in range(0, maxq + 1):
            for j in range(-q * max(degs) - 1, 3):
                dims = self._ann(R, nonL, q, j)
                if dims and dims[0] > 0:
                    found.append(((q, j), dims))
        if verbose: print("   Ann degrees:", [(d, x[0]) for d, x in found])
        if not found: return None
        # minimal degree: one that is not a multiple of another found degree
        return found

    def _ann(self, R, nonL, q, j):
        degs = self.T.degs; nu = R.nu
        src = bimonos(q, j, nu, degs)
        if not src: return None
        A1, tgt1, tix1, nc1 = R.image(q, j + 1)
        if nc1:
            N = left_null(A1)
        else:
            N = [[1 if i == t else 0 for i in range(len(tgt1))] for t in range(len(tgt1))]
        if not N:
            # everything in degree (q, j+1) is in the ideal: Ann = all of degree (q, j) mod a
            A0, tgt0, tix0, nc0 = R.image(q, j)
            rk0 = A0.rank() if nc0 else 0
            ker = [[1 if i == c else 0 for i in range(len(src))] for c in range(len(src))]
            return (len(src) - rk0, (src, ker, A0, nc0))
        rows = []
        for t in nonL:
            for nrow in N:
                row = []
                for m in src:
                    mm = list(m); mm[t] += 1; mm = tuple(mm)
                    row.append(nrow[tix1[mm]])
                rows.append(row)
        Mt = nmod_mat(len(rows), len(src), PR)
        for i, row in enumerate(rows):
            for jj, v in enumerate(row): Mt[i, jj] = v
        Xk, nul = Mt.nullspace()
        A0, tgt0, tix0, nc0 = R.image(q, j)
        rk0 = A0.rank() if nc0 else 0
        ker = [[int(Xk[i, c]) for i in range(len(src))] for c in range(nul)]
        return (nul - rk0, (src, ker, A0, nc0))

    def theta_element(self, q, j):
        R = self.T.rings[0]; nonL = [t for t in range(self.P1.nv) if t not in self.res[0]]
        dims, data = self._ann(R, nonL, q, j)
        assert dims == 1, f"Ann in degree {(q, j)} has dim {dims}"
        src, ker, A0, nc0 = data
        rk0 = A0.rank() if nc0 else 0
        for vec in ker:
            # pick a kernel vector not in the span of a_(q,j)
            if nc0:
                Mx = nmod_mat(A0.nrows(), A0.ncols() + 1, PR)
                for i in range(A0.nrows()):
                    for c in range(A0.ncols()): Mx[i, c] = A0[i, c]
                    Mx[i, A0.ncols()] = vec[i]
                if Mx.rank() == rk0: continue
            return {src[i]: vec[i] for i in range(len(src)) if vec[i]}
        raise AssertionError("no theta found")


def L_quot_dim(T, LD, gens, q, j, extra=None):
    degs = T.degs; nu = LD.nL
    tgt = bimonos(q, j, nu, degs)
    if not tgt: return 0
    tix = {m: i for i, m in enumerate(tgt)}
    cols = []
    for (ga, gb, g) in gens + (extra or []):
        for m in bimonos(q - ga, j - gb, nu, degs):
            cols.append((m, g))
    if not cols: return len(tgt)
    A = nmod_mat(len(tgt), len(cols), PR)
    for c, (m, g) in enumerate(cols):
        for mg, v in g.items():
            mm = tuple(x + y for x, y in zip(m, mg))
            if mm in tix: A[tix[mm], c] = (int(A[tix[mm], c]) + v) % PR
    return len(tgt) - A.rank()


def deg_of(poly, nv, degs):
    m = next(iter(poly))
    q = sum(m[nv:]); j = sum(m[:nv]) - sum(a * d for a, d in zip(m[nv:], degs))
    return q, j


def analyse(n, degs, specs, seed=1, verbose=True):
    T = TwoPlanes(n, degs, specs, seed)
    cz, r1, r2, ex = T.excess()
    LD = LData(T)
    k, b = T.k, T.b
    gens = LD.L_gens()
    lam_c_pred = L_quot_dim(T, LD, gens, k - 1, b)
    found = LD.ann_theta()
    gen_pred = None; thdeg = None
    if found:
        # minimal degree: the found degree (q, j) with the smallest q, then smallest j such that dim is 1
        cand = sorted([d for d, x in found if x[0] == 1])
        if cand:
            thdeg = cand[0]
            th = LD.theta_element(*thdeg)
            thL = LD.to_L(0, th)
            gen_pred = L_quot_dim(T, LD, gens, k - 1, b, extra=[(thdeg[0], thdeg[1], thL)] if thL else None)
    else:
        gen_pred = lam_c_pred
    if verbose:
        print(f"Gr(2,{n}) ∩ {tuple(degs)} {specs}: L has {LD.nL} coords; codim TV_Z={cz}; computed excess {ex[7]};"
              f" formula: generic {gen_pred} (theta degree {thdeg}), at lambda_c {lam_c_pred}", flush=True)
    return ex[7], gen_pred, lam_c_pred


if __name__ == "__main__":
    n = int(sys.argv[1]); degs = [int(t) for t in sys.argv[2].split(",")]
    k = (2 * (n - 2) - len(degs)) // 2
    C = conf(n, k)
    for nm in (sys.argv[3:] or list(C)):
        print(nm, end=": ")
        analyse(n, degs, C[nm])
