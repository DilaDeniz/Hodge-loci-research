"""The linkage form of Theorem E on Gr(2,n), checked against the rank of dPhi, plus exceptional values of lambda.

Lambda_L = C[L,z]/(a_1|_L + a_2|_L).  For psi in (Lambda_L,(1,0))^v let theta_j(psi) in Lambda_j,(k-1,b) be the element
with phi_j(theta_j(psi) u) = psi(u|_L) for all u (Gorenstein duality of the plane ring).  Then
   excess(lambda) = dim Lambda_L,(k-1,b) - dim V_lambda,   V_lambda = < (theta_1(psi) + lambda^{-1} theta_2(psi))|_L >.
If theta_2(psi)|_L = kappa theta_1(psi)|_L for all psi, the excess jumps exactly at lambda = -kappa (lambda_c in the
normalisation of the two functionals), and V = theta_L * Lambda_L gives the closed (CI-shape) formula."""
import sys
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from grci import *
from twoplanes_gr import TwoPlanes, conf
from excess_gr import LData, L_quot_dim
from flint import nmod_poly


def solve(A, rhs):
    """solve A x = rhs mod p (A nmod_mat), return list or None"""
    m, n = A.nrows(), A.ncols()
    aug = nmod_mat(m, n + 1, PR)
    for i in range(m):
        for j in range(n): aug[i, j] = A[i, j]
        aug[i, n] = rhs[i] % PR
    R, rk = aug.rref()
    sol = [0] * n
    for i in range(rk):
        row = [int(R[i, j]) for j in range(n + 1)]
        j0 = next(j for j in range(n + 1) if row[j])
        if j0 == n: return None
        sol[j0] = row[n]
    return sol


class Linkage:
    def __init__(self, T):
        self.T = T; self.LD = LData(T); X = T.X
        self.k, self.b, self.degs, self.r = T.k, T.b, T.degs, T.r
        self.gensL = self.LD.L_gens()
        # Gorenstein closure: add Ann(phi_j) in the two degrees that matter, restricted to L
        k, b = self.k, self.b
        for pi in range(2):
            for (q, j) in ((1, 0), (k - 1, b)):
                for g in self.ann_gens(pi, q, j):
                    gl = self.LD.to_L(pi, g)
                    if gl: self.gensL.append((q, j, gl))

    def ann_gens(self, pi, q, j):
        """Ann(phi_pi) in degree (q, j) (q, j = (1,0) or (k-1,b)): kernel of the pairing with the complementary
        degree, as a list of polys on the plane (the Gorenstein ring C[P,z]/Ann(phi) is the one that matters)"""
        k, b = self.k, self.b
        R = self.T.rings[pi]; nul, tgt, tix = self.T.phis[pi]; y = nul[0]
        src = bimonos(q, j, R.nu, self.degs); oth = bimonos(k - q, b - j, R.nu, self.degs)
        if not src: return []
        if not oth: return [{m: 1} for m in src]
        B = nmod_mat(len(oth), len(src), PR)
        for i, o in enumerate(oth):
            for c, m in enumerate(src):
                B[i, c] = y[tix[tuple(a + bb for a, bb in zip(o, m))]]
        Xk, nk = B.nullspace()
        return [{src[i]: int(Xk[i, c]) for i in range(len(src)) if int(Xk[i, c])} for c in range(nk)]

    def L_image(self, q, j, extra=None):
        nu = self.LD.nL
        tgt = bimonos(q, j, nu, self.degs); tix = {m: i for i, m in enumerate(tgt)}
        cols = []
        for (ga, gb, g) in self.gensL + (extra or []):
            for m in bimonos(q - ga, j - gb, nu, self.degs): cols.append((m, g))
        A = nmod_mat(max(len(tgt), 1), max(len(cols), 1), PR)
        for c, (m, g) in enumerate(cols):
            for mg, v in g.items():
                mm = tuple(x + y for x, y in zip(m, mg))
                if mm in tix: A[tix[mm], c] = (int(A[tix[mm], c]) + v) % PR
        return A, tgt, tix, len(cols)

    def thetas(self):
        k, b = self.k, self.b
        A10, tgt10, tix10, nc = self.L_image(1, 0)
        if not tgt10: return [], None
        N = left_null(A10) if nc else [[1 if i == t else 0 for i in range(len(tgt10))] for t in range(len(tgt10))]
        out = [[], []]
        for pi in range(2):
            R = self.T.rings[pi]; nul, tgt, tix = self.T.phis[pi]; y = nul[0]
            U = bimonos(1, 0, R.nu, self.degs); Pm = bimonos(k - 1, b, R.nu, self.degs)
            B = nmod_mat(len(U), max(len(Pm), 1), PR)
            for i, u in enumerate(U):
                for j, p in enumerate(Pm):
                    B[i, j] = y[tix[tuple(a + c for a, c in zip(u, p))]]
            resU = [self.LD.to_L(pi, {u: 1}) for u in U]
            for psi in N:
                rhs = []
                for ru in resU:
                    s = 0
                    for m, v in ru.items(): s += v * psi[tix10[m]]
                    rhs.append(s % PR)
                th = solve(B, rhs)
                assert th is not None, "psi o res is not in the image of the pairing"
                poly = {Pm[j]: th[j] for j in range(len(Pm)) if th[j]}
                out[pi].append(self.LD.to_L(pi, poly))
        return out, N

    def excess_lambda(self, lam, th=None):
        k, b = self.k, self.b
        th = th or self.thetas()[0]
        Akb, tgt, tix, nc = self.L_image(k - 1, b)
        dimL = len(tgt) - (Akb.rank() if nc else 0) if tgt else 0
        if not th or not th[0]: return dimL, dimL, 0
        li = pow(lam, PR - 2, PR)
        V = [padd(t1, t2, li) for t1, t2 in zip(th[0], th[1])]
        extra = [(k - 1, b, v) for v in V if v]
        # V elements live in degree (k-1, b): add them as columns (multiplier of degree (0,0))
        A2, tgt2, tix2, nc2 = self.L_image(k - 1, b, extra=extra)
        dimLV = len(tgt2) - A2.rank()
        return dimLV, dimL, dimL - dimLV

    def proportional(self, th):
        """is theta_2(psi)|_L = kappa theta_1(psi)|_L mod a_L for one kappa?  returns kappa or None"""
        k, b = self.k, self.b
        A, tgt, tix, nc = self.L_image(k - 1, b)
        Nq = left_null(A) if nc else [[1 if i == t else 0 for i in range(len(tgt))] for t in range(len(tgt))]
        def proj(p):
            vec = [0] * len(tgt)
            for m, v in p.items(): vec[tix[m]] = v
            return [sum(r[i] * vec[i] for i in range(len(tgt))) % PR for r in Nq]
        kappa = None
        for t1, t2 in zip(th[0], th[1]):
            a, c = proj(t1), proj(t2)
            if not any(a) and not any(c): continue
            if not any(a): return None
            i0 = next(i for i in range(len(a)) if a[i])
            kp = c[i0] * pow(a[i0], PR - 2, PR) % PR
            if any((c[i] - kp * a[i]) % PR for i in range(len(a))): return None
            if kappa is None: kappa = kp
            elif kappa != kp: return None
        return kappa


def exceptional_lambdas(M1, M2, tries=2):
    """values lambda != 0 with rank(M1 + lambda M2) < generic rank (roots common to random square projections)"""
    import random
    rng = random.Random(5)
    rg = max((M1 + M2 * l).rank() for l in (3, 11, 101))
    common = None
    for _ in range(tries):
        P = nmod_mat(rg, M1.nrows(), PR); Q = nmod_mat(M1.ncols(), rg, PR)
        for i in range(rg):
            for j in range(M1.nrows()): P[i, j] = rng.randrange(PR)
        for i in range(M1.ncols()):
            for j in range(rg): Q[i, j] = rng.randrange(PR)
        A1 = P * M1 * Q; A2 = P * M2 * Q
        xs = list(range(1, rg + 2)); ys = [(A1 + A2 * x).det() for x in xs]
        # interpolate det(A1 + x A2) (degree <= rg)
        poly = nmod_poly([0], PR)
        for i, xi in enumerate(xs):
            num = nmod_poly([1], PR); den = 1
            for j, xj in enumerate(xs):
                if j != i:
                    num = num * nmod_poly([(-xj) % PR, 1], PR); den = den * (xi - xj) % PR
            poly = poly + num * (int(ys[i]) * pow(den, PR - 2, PR) % PR)
        roots = set()
        for fac, e in poly.factor()[1]:
            if fac.degree() == 1:
                rt = (-int(fac[0]) * pow(int(fac[1]), PR - 2, PR)) % PR
                if rt: roots.add(rt)
        common = roots if common is None else common & roots
    out = {}
    for lam in sorted(common or []):
        out[lam] = rg - (M1 + M2 * lam).rank()
    return rg, out


def run(n, degs, specs, seed=1, verbose=True):
    T = TwoPlanes(n, degs, specs, seed)
    cz, r1, r2, ex = T.excess()
    BA, BP, (M1, M2) = T.Mmats()
    rg, exc = exceptional_lambdas(M1, M2)
    Lk = Linkage(T)
    th, N = Lk.thetas()
    kappa = Lk.proportional(th) if th and th[0] else None
    res = {}
    for lam in [7, 13] + list(exc):
        res[lam] = Lk.excess_lambda(lam, th)[0]
    if verbose:
        exs = {l: cz - (M1 + M2 * l).rank() for l in [7, 13] + list(exc)}
        print(f"Gr(2,{n})∩{tuple(degs)} {specs}: codim TV_Z={cz}, rank generic={rg}; computed excess {exs};"
              f" linkage formula {res}; exceptional lambda (this normalisation) {exc}; kappa {kappa}"
              f" -> lambda_c = {(-kappa) % PR if kappa else None}", flush=True)
    return T, exc, kappa


if __name__ == "__main__":
    n = int(sys.argv[1]); degs = [int(t) for t in sys.argv[2].split(",")]
    k = (2 * (n - 2) - len(degs)) // 2
    C = conf(n, k)
    for nm in (sys.argv[3:] or list(C)):
        print(nm, end=": ")
        run(n, degs, C[nm])
