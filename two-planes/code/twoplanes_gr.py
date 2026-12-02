"""Rank of dPhi for delta = Pi1 + lambda Pi2 on a complete intersection X in Gr(2,n) (exact mod p).

dPhi_lambda(A)(P) = phi_1(P A) + lambda phi_2(P A),  A in S_(1,0),  P in S_(k-1,b);  phi_j kills the saturated ideal
of Pi_j.  Both maps factor through the restrictions to Pi1, Pi2; we use the spanning set of Pluecker monomials that
are pure in the coordinates of one plane (all others restrict to zero on both planes).
excess(lambda) = rank[M1; M2] - rank(M1 + lambda M2)  ( = dim T NL(delta) - dim T V_Z )."""
import sys, itertools
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from grci import *


def plane_coords(P):
    return sorted(P.rmap.keys())


def pure_monomials(X, m):
    """Pluecker monomials (sorted tuples of pairs) of degree m, pure in the coordinates of one of the planes"""
    out = set()
    for P in X.planes:
        cs = plane_coords(P)
        for comb in itertools.combinations_with_replacement(cs, m):
            out.add(tuple(comb))
    return sorted(out)


def restrict_pmono(P, T):
    e = [0] * P.nv; s = 1
    for (i, j) in T:
        x = P.restrict_pair(i, j)
        if x is None: return None
        e[x[0]] += 1; s *= x[1]
    return tuple(e), s


class TwoPlanes:
    def __init__(self, n, degs, specs, seed=1, X=None):
        self.X = X or Gr2CI(n, degs, specs, seed)
        X = self.X
        self.k, self.b, self.r, self.degs = X.k, X.b, X.r, X.degs
        self.rings = [PlaneRing(X, pi, extra=sat_extra(X, pi)) for pi in range(2)]
        self.phis = []
        for R in self.rings:
            qd = R.quot_dim(self.k, self.b)
            assert qd == 1, f"critical piece of a plane ring has dimension {qd}"
            self.phis.append(R.functional())

    def basis(self, q, j):
        """spanning set of S_(q,j) modulo I(Pi1) ∩ I(Pi2): list of (alpha, Pluecker monomial)"""
        out = []
        for alpha in monos(q, self.r):
            m = j + sum(a * d for a, d in zip(alpha, self.degs))
            if m < 0: continue
            for T in pure_monomials(self.X, m): out.append((alpha, T))
        return out

    def restrict(self, pi, el):
        alpha, T = el
        x = restrict_pmono(self.X.planes[pi], T)
        if x is None: return None
        return x[0] + tuple(alpha), x[1]

    def Mmats(self):
        k, b = self.k, self.b
        BA = self.basis(1, 0); BP = self.basis(k - 1, b)
        Ms = []
        for pi in range(2):
            nul, tgt, tix = self.phis[pi]; y = nul[0]
            M = nmod_mat(len(BA), max(len(BP), 1), PR)
            rP = [self.restrict(pi, p) for p in BP]
            for i, a in enumerate(BA):
                ra = self.restrict(pi, a)
                if ra is None: continue
                for j, rp in enumerate(rP):
                    if rp is None: continue
                    mm = tuple(x + z for x, z in zip(ra[0], rp[0]))
                    v = y[tix[mm]]
                    if v: M[i, j] = v * ra[1] * rp[1] % PR
            Ms.append(M)
        return BA, BP, Ms

    def excess(self, lams=(7, 1, PR - 1)):
        BA, BP, (M1, M2) = self.Mmats()
        stack = nmod_mat(M1.nrows(), 2 * M1.ncols(), PR)
        for i in range(M1.nrows()):
            for j in range(M1.ncols()):
                stack[i, j] = M1[i, j]; stack[i, M1.ncols() + j] = M2[i, j]
        cz = stack.rank()
        out = {}
        for lam in lams:
            out[lam] = cz - (M1 + M2 * lam).rank()
        return cz, M1.rank(), M2.rank(), out


CONF = {}
def conf(n, k):
    """standard configurations of two k-planes in Gr(2,n)"""
    c = {}
    J1 = list(range(1, k + 2))                      # sigma plane with vertex 0, span e0..e_{k+1}
    c['ss-same-c1'] = [('s', 0, J1), ('s', 0, list(range(1, k + 1)) + [k + 2])] if k + 2 < n else None
    # same vertex, meeting in P^{k-c}: share k+1-c of the J's
    for cc in range(1, k + 1):
        if k + 1 + cc <= n - 1:
            J2 = list(range(1, k + 2 - cc)) + list(range(k + 2, k + 2 + cc))
            c[f'ss-same-c{cc}'] = [('s', 0, J1), ('s', 0, J2)]
    # different vertices meeting in a point: Pi2 vertex e1, span contains e0
    rest = [t for t in range(k + 2, n)] + [t for t in range(2, k + 2)]
    c['ss-point'] = [('s', 0, J1), ('s', 1, [0] + sorted(rest[:k]))]
    # disjoint: vertex e1? choose Pi2 = vertex e_{k+2}, span inside e1.. avoiding e0
    # Pi1 = {e0 ⊂ U ⊂ <e0..e_{k+1}>}; Pi2 = {e_v ⊂ U ⊂ W} disjoint iff not (e0 in W and e_v in <e0..e_{k+1}>)
    W = [t for t in range(1, n) if t != k + 2][:k + 1]
    if k + 2 < n:
        c['ss-disj'] = [('s', 0, J1), ('s', k + 2, W)]
    if k == 2:
        c['rr-point'] = [('r', (0, 1, 2)), ('r', (0, 1, 3))]
        c['rr-disj'] = [('r', (0, 1, 2)), ('r', (0, 3, 4))]
        c['sr-line'] = [('s', 0, [1, 2, 3]), ('r', (0, 1, 2))]
        c['sr-point'] = [('s', 0, [1, 2, 3]), ('r', (0, 1, 4))]
        c['sr-disj'] = [('s', 0, [1, 2, 3]), ('r', (1, 2, 4))]
    return {a: v for a, v in c.items() if v}


if __name__ == "__main__":
    n = int(sys.argv[1]); degs = [int(t) for t in sys.argv[2].split(",")]
    k = (2 * (n - 2) - len(degs)) // 2
    C = conf(n, k)
    names = sys.argv[3:] or list(C)
    for nm in names:
        T = TwoPlanes(n, degs, C[nm])
        cz, r1, r2, ex = T.excess()
        print(f"Gr(2,{n}) ∩ {tuple(degs)}  {nm:12s} {C[nm]}: rank M1={r1}, M2={r2}, codim TV_Z={cz},"
              f" excess at lambda=7,1,-1: {ex[7]}, {ex[1]}, {ex[PR - 1]}", flush=True)
