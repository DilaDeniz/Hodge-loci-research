"""Second-order obstruction II(lambda) for two planes on complete intersections in Gr(2,n) (exact mod p).

Second-order period functional of a plane (Griffiths reduction along the gl_n vector fields D_ab):
for l a Pluecker coordinate vanishing on Pi and G with G|_Pi = sum_ab beta_ab (D_ab F)|_Pi (division in the plane ring;
a saturation term gamma h_u with gamma = sum_j v_j gamma_j is rewritten as sum_j gamma_j (D_uj F)|_Pi),
    psi_Pi(l G) = phi_Pi( sum_ab (D_ab l)|_Pi * beta_ab ),
because l G = sum (l beta_ab) D_ab F mod I(Pi)^2, the reduction gives sum D_ab(l beta_ab) + 2 delta_ab l beta_ab, and
l|_Pi = 0.  (The overall factor 1/(pole order) is the same for every term and is dropped.)  psi_Pi kills I(Pi)^2, so
for P in I(Pi) only the monomials of P with exactly one factor off Pi contribute.

II(lambda)(A) = ( psi_1(P A^2) + lambda psi_2(P A^2) )_P,  A in ker dPhi_lambda,  P in (I(Pi1) ∩ I(Pi2))_(k-1,b).
Checks (paper, Lemma lambda-structure and Lemma welldef): psi_j(P E v) = 0 for E, v in T V_j; II unchanged by T V_Z;
the value of psi does not depend on the chosen division (syzygies give zero)."""
import sys, random, itertools
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from grci import *
from twoplanes_gr import TwoPlanes, pure_monomials, restrict_pmono
from linkage_gr import solve


def pmul_all(*ps):
    out = ps[0]
    for p in ps[1:]: out = pmul(out, p)
    return out


class PlanePsi:
    """second-order functional on plane pi of a TwoPlanes configuration"""
    def __init__(self, T, pi):
        self.T, self.pi = T, pi
        X = T.X; self.X = X
        self.P = X.planes[pi]; self.R = T.rings[pi]
        self.k, self.b, self.degs, self.r = X.k, X.b, X.degs, X.r
        self.nu = self.P.nv
        nul, tgt, tix = T.phis[pi]; self.y = nul[0]; self.ptix = tix
        self.Dgens = [(lab, g) for lab, g in X.gens[pi]]
        lab = dict(self.Dgens)
        # saturation generators h_u with the representation (D_uj F)|_P = v_j h_u
        self.sat = []
        if self.P.kind == 's':
            for u in range(X.n):
                if u in self.P.span: continue
                j0 = self.P.J[0]; g = lab.get((u, j0))
                if not g: continue
                t0 = 0
                h = {}
                for m, v in g.items():
                    assert m[t0] >= 1
                    mm = list(m); mm[t0] -= 1; h[tuple(mm)] = v
                # check D_uj F = v_j h for all j in J
                for tj, j in enumerate(self.P.J):
                    gj = lab.get((u, j), {})
                    vh = {tuple(c + (1 if i == tj else 0) for i, c in enumerate(m)): v for m, v in h.items()}
                    assert padd(gj, vh, -1) == {}, "D_uj F != v_j h_u"
                self.sat.append((u, h))
        self._div = {}

    def phi(self, poly):
        s = 0
        for m, v in poly.items():
            s += v * self.y[self.ptix[m]]
        return s % PR

    def division_setup(self, q, j):
        key = (q, j)
        if key in self._div: return self._div[key]
        tgt = bimonos(q, j, self.nu, self.degs); tix = {m: i for i, m in enumerate(tgt)}
        cols = []
        for gi, (lab, g) in enumerate(self.Dgens):
            for m in bimonos(q - 1, j, self.nu, self.degs): cols.append(('D', gi, m))
        for si, (u, h) in enumerate(self.sat):
            for m in bimonos(q - 1, j + 1, self.nu, self.degs): cols.append(('S', si, m))
        A = nmod_mat(len(tgt), len(cols), PR)
        for c, (kind, gi, m) in enumerate(cols):
            g = self.Dgens[gi][1] if kind == 'D' else self.sat[gi][1]
            for mg, v in g.items():
                mm = tuple(x + yy for x, yy in zip(m, mg))
                A[tix[mm], c] = (int(A[tix[mm], c]) + v) % PR
        Xk, nk = A.nullspace()
        ker = [[int(Xk[i, c]) for i in range(len(cols))] for c in range(nk)]
        self._div[key] = (A, tgt, tix, cols, ker)
        return self._div[key]

    def Dl(self, a, b, l):
        """(D_ab l)|_P as a linear poly on P (dict), l a pair (i,j)"""
        out = {}
        for s2, (i2, j2) in D_pair(a, b, l[0], l[1]):
            x = self.P.restrict_pair(i2, j2)
            if x is None: continue
            e = tuple((1 if t == x[0] else 0) for t in range(self.nu)) + (0,) * self.r
            out[e] = (out.get(e, 0) + s2 * x[1]) % PR
        return {m: v for m, v in out.items() if v}

    def value_from_solution(self, l, cols, sol):
        tot = {}
        for c, (kind, gi, m) in enumerate(cols):
            if not sol[c]: continue
            if kind == 'D':
                (a, b) = self.Dgens[gi][0]
                beta = {m: sol[c]}
            else:
                u = self.sat[gi][0]
                # m h_u = m' (D_uj F) with m = v_j m'
                tj = next((t for t in range(self.nu) if m[t] >= 1), None)
                assert tj is not None, "saturation coefficient of v-degree 0"
                mm = list(m); mm[tj] -= 1
                a, b = u, self.P.J[tj]
                beta = {tuple(mm): sol[c]}
            dl = self.Dl(a, b, l)
            if dl: tot = padd(tot, pmul(dl, beta))
        return self.phi(tot)

    def psi_lG(self, l, G, check=False):
        """psi(l * G~) where G = G~|_P is a poly on (P, z) of bidegree (k+1, b-1)"""
        if not G: return 0
        q, j = self.k + 1, self.b - 1
        A, tgt, tix, cols, ker = self.division_setup(q, j)
        rhs = [0] * len(tgt)
        for m, v in G.items(): rhs[tix[m]] = v
        sol = solve(A, rhs)
        assert sol is not None, "G|_P not in the plane ideal"
        val = self.value_from_solution(l, cols, sol)
        if check:
            for kv in ker[:6]:
                v2 = self.value_from_solution(l, cols, [(s + w) % PR for s, w in zip(sol, kv)])
                assert v2 == val, "psi depends on the division"
        return val

    def jet1(self, Ppoly):
        """P (dict {(alpha, T): c}, T tuple of Pluecker pairs) vanishing on the plane, modulo I(P)^2:
        returns {l: Q|_P} with P = sum l Q mod I^2"""
        out = {}
        for (alpha, Tm), c in Ppoly.items():
            imgs = [self.P.restrict_pair(i, j) for (i, j) in Tm]
            bad = [t for t, x in enumerate(imgs) if x is None]
            if len(bad) == 0:
                raise AssertionError("P does not vanish on the plane")
            if len(bad) > 1: continue
            t0 = bad[0]; l = Tm[t0]
            e = [0] * self.nu; s = 1
            for t, x in enumerate(imgs):
                if t == t0: continue
                e[x[0]] += 1; s *= x[1]
            mm = tuple(e) + tuple(alpha)
            q = out.setdefault(l, {})
            q[mm] = (q.get(mm, 0) + c * s) % PR
        return {l: {m: v for m, v in q.items() if v} for l, q in out.items()}

    def restrict(self, Apoly):
        out = {}
        for (alpha, Tm), c in Apoly.items():
            x = restrict_pmono(self.P, Tm)
            if x is None: continue
            mm = x[0] + tuple(alpha)
            out[mm] = (out.get(mm, 0) + c * x[1]) % PR
        return {m: v for m, v in out.items() if v}

    def psi(self, Ppoly, factors, check=False):
        """psi(P * prod(factors)) with P in I(Pi); factors = list of S-elements (dicts)"""
        jet = self.jet1(Ppoly)
        prod = {tuple([0] * (self.nu + self.r)): 1}
        for f in factors: prod = pmul(prod, self.restrict(f))
        tot = 0
        for l, Q in jet.items():
            tot += self.psi_lG(l, pmul(Q, prod), check)
        return tot % PR


def vec_to_poly(basis, vec):
    out = {}
    for el, c in zip(basis, vec):
        if c % PR: out[el] = (out.get(el, 0) + c) % PR
    return out


def nonpure_monomials(X, m, rng, count):
    """random Pluecker monomials of degree m vanishing on both planes"""
    pairs = [(i, j) for i in range(X.n) for j in range(i + 1, X.n)]
    P1, P2 = X.planes
    out = set(); tries = 0
    while len(out) < count and tries < 50 * count:
        tries += 1
        Tm = tuple(sorted(rng.choice(pairs) for _ in range(m)))
        if restrict_pmono(P1, Tm) is None and restrict_pmono(P2, Tm) is None:
            out.add(Tm)
    return sorted(out)


class Second:
    def __init__(self, T, seed=3):
        self.T = T; X = T.X; self.X = X
        self.k, self.b, self.r, self.degs = X.k, X.b, X.r, X.degs
        self.psis = [PlanePsi(T, 0), PlanePsi(T, 1)]
        self.BA, self.BP, (self.M1, self.M2) = T.Mmats()
        self.rng = random.Random(seed)

    def kernel_rows(self, M):
        """basis of {a : a^T M = 0} (vectors over BA)"""
        return left_null(M)

    def excess_basis(self, lam):
        """basis of ker dPhi_lambda modulo ker M1 ∩ ker M2 (vectors over BA)"""
        M = self.M1 + self.M2 * lam
        K = left_null(M)
        st = nmod_mat(self.M1.nrows(), 2 * self.M1.ncols(), PR)
        for i in range(self.M1.nrows()):
            for j in range(self.M1.ncols()):
                st[i, j] = self.M1[i, j]; st[i, self.M1.ncols() + j] = self.M2[i, j]
        K0 = left_null(st)
        # complement of K0 inside K
        basis = [list(v) for v in K0]; rk = len(basis); comp = []
        for v in K:
            Mx = nmod_mat(len(basis) + 1, len(v), PR)
            for i, w in enumerate(basis + [v]):
                for j, x in enumerate(w): Mx[i, j] = x
            if Mx.rank() > rk:
                basis.append(list(v)); rk += 1; comp.append(list(v))
        return comp, K0

    def cokernel_P(self, count=None):
        """cokernel directions: ALL z^alpha * (Pluecker monomial vanishing on both planes) in degree (k-1, b); these
        span (I(Pi1) ∩ I(Pi2))_(k-1,b), whose image is the cokernel in the cases computed (count: optional cap)"""
        k, b = self.k, self.b
        pairs = [(i, j) for i in range(self.X.n) for j in range(i + 1, self.X.n)]
        P1, P2 = self.X.planes
        out = []
        for alpha in monos(k - 1, self.r):
            m = b + sum(a * d for a, d in zip(alpha, self.degs))
            if m < 1: continue
            for Tm in itertools.combinations_with_replacement(pairs, m):
                if restrict_pmono(P1, Tm) is None and restrict_pmono(P2, Tm) is None:
                    out.append({(alpha, Tm): 1})
        if count and len(out) > count:
            out = self.rng.sample(out, count)
        return out

    def II(self, lam, A, Ps, check=False):
        """II(lambda)(A) on the list of cokernel directions"""
        Apoly = vec_to_poly(self.BA, A)
        vals = []
        for P in Ps:
            v = self.psis[0].psi(P, [Apoly, Apoly], check) + lam * self.psis[1].psi(P, [Apoly, Apoly], check)
            vals.append(v % PR)
        return vals
