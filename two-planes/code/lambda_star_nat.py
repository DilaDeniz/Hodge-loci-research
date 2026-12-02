"""Natural normalisation of lambda_* (Theorem II_Gr) by a chain of codimension-one pairs.
The raw plane functionals phi_j are null vectors with an arbitrary scale c_j (depending on X and the plane).  For
delta = Pi_a + lambda Pi_b the raw parameter is lambda_raw = lambda_nat * c_a/c_b.  For a codimension-one pair the
first-order exceptional value is the quadric class, lambda_nat = 1, so lambda_c^raw(a,b) = c_a/c_b.  On one X that
contains the pair (Pi_1, Pi_2) and calibration planes Pi_3, ... forming a chain of codimension-one pairs from Pi_1 to
Pi_2, c_1/c_2 is the product of the raw lambda_c along the chain, and lambda_*^nat = lambda_*^raw / (c_1/c_2).
usage: python3 lambda_star_nat.py case seed1 seed2 ..."""
import sys, os, copy, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from grci import Gr2CI, PR
from twoplanes_gr import TwoPlanes
from second_full import SecondFull, vec_to_poly, Jet, monos
from sym_gr import pairs_E
from linkage_gr import exceptional_lambdas
from quadzero import mult_matrix, quot_dims, no_common_zero
from decide_full import forms
from exc_full import poly_kernel, interp
from flint import nmod_poly, nmod_mat

CASES = {
    # (n, degs, planes, pair, chain): planes as Gr2CI specs; pair = indices of (Pi_1, Pi_2); chain = list of codim-one pairs
    "sr-pt-22": (5, [2, 2], [('s', 0, [1, 2, 3]), ('r', (0, 1, 4)), ('s', 0, [1, 2, 4])], (0, 1), [(0, 2), (2, 1)]),
    "sr-pt-13": (5, [1, 3], [('s', 0, [1, 2, 3]), ('r', (0, 1, 4)), ('s', 0, [1, 2, 4])], (0, 1), [(0, 2), (2, 1)]),
    "sr-dj1-1112": (6, [1, 1, 1, 2], [('s', 0, [1, 2, 3]), ('r', (1, 4, 5)), ('s', 0, [1, 2, 4]), ('r', (0, 1, 4)), ('s', 1, [0, 4, 5])],
                    (0, 1), [(0, 2), (2, 3), (3, 4), (4, 1)]),
    "rr-dj0-1112": (6, [1, 1, 1, 2], [('r', (0, 1, 2)), ('r', (3, 4, 5)), ('s', 0, [1, 2, 3]), ('r', (0, 1, 3)), ('s', 3, [0, 1, 4]), ('s', 3, [0, 4, 5])],
                    (0, 1), [(0, 2), (2, 3), (3, 4), (4, 5), (5, 1)]),
    "rr-dj1-13": (5, [1, 3], [('r', (0, 1, 2)), ('r', (0, 3, 4)), ('s', 0, [1, 2, 3]), ('s', 0, [1, 3, 4])], (0, 1), [(0, 2), (2, 3), (3, 1)]),
}

def view(X, i, j):
    Y = copy.copy(X); Y.planes = [X.planes[i], X.planes[j]]; Y.gens = [X.gens[i], X.gens[j]]; return Y

def lam_c(X, i, j):
    T = TwoPlanes(X.n, X.degs, None, X=view(X, i, j))
    S = SecondFull(T)
    rg, eig = exceptional_lambdas(S.M1, S.M2)
    return sorted(eig), T

def lam_star(T):
    """second-order exceptional values of delta = Pi_0 + lambda Pi_1 on the full cokernel (as in exc_full.run)"""
    S = SecondFull(T)
    Ps0 = S.cokernel_P(); pairs = pairs_E(S); e = len(pairs)
    rg, eig = exceptional_lambdas(S.M1, S.M2); eig = sorted(eig)
    NB, nbdeg = poly_kernel(S.M1, S.M2, S.M1.ncols() - rg)
    Ev = [vec_to_poly(S.BA, p[0]) for p in pairs] + [vec_to_poly(S.BA, p[1]) for p in pairs]
    jE = [[S.jets(pi, E) for E in Ev] for pi in range(2)]
    groups = [[(P, 0)] for P in Ps0] + [[(vec_to_poly(S.BP, c), m) for m, c in enumerate(cf) if any(c)] for cf in NB]
    cache = {}
    def psi(pi, P, idx, u, v):
        key = (pi, idx, min(u, v), max(u, v))
        if key not in cache:
            H = Jet.mul(Jet.mul(S.jets(pi, P), jE[pi][u]), jE[pi][v]); cache[key] = S.psis[pi].psi_full(H)
        return cache[key]
    L = nmod_poly([0, 1], PR); one = nmod_poly([1], PR); Q = []; idx = 0
    for g in groups:
        q = {}
        for (P, m) in g:
            for i in range(e):
                for j in range(i, e):
                    tot = nmod_poly([0], PR)
                    for pi, w in ((0, one), (1, L)):
                        a = psi(pi, P, idx, i, j); b = (psi(pi, P, idx, i, e + j) + psi(pi, P, idx, e + i, j)) % PR
                        c = psi(pi, P, idx, e + i, e + j)
                        tot = tot + w * nmod_poly([c, (-b) % PR, a], PR)
                    if i != j: tot = tot * 2
                    tot = tot * (L ** m)
                    ex = [0] * e; ex[i] += 1; ex[j] += 1; ex = tuple(ex)
                    q[ex] = q.get(ex, nmod_poly([0], PR)) + tot
            idx += 1
        Q.append(q)
    D = max((p.degree() for q in Q for p in q.values()), default=0)
    def quads_at(l): return [{ex: int(p(l)) for ex, p in q.items() if int(p(l))} for q in Q]
    rng = random.Random(11); t0 = None
    gen = [rng.randrange(2, PR) for _ in range(2)]
    for t in range(2, e + 5):
        if all(quot_dims(quads_at(l), e, t)[-1] == 0 for l in gen): t0 = t; break
    if t0 is None: return e, eig, None
    nr = len(monos(t0, e)); xs = list(range(2, nr * D + 4)); g = None
    for trial in range(3):
        Ms = [mult_matrix(quads_at(x), e, t0) for x in xs]
        ncol = max(M[2] for M in Ms); C = nmod_mat(ncol, nr, PR)
        for i in range(ncol):
            for j in range(nr): C[i, j] = rng.randrange(PR)
        ys = [int((M * C).det()) for (M, a, b) in Ms]
        p = interp(xs, ys); g = p if g is None else g.gcd(p)
    roots = []
    if g.degree() > 0:
        for fac, mult in g.factor()[1]:
            if fac.degree() == 1: roots.append((-int(fac[0]) * pow(int(fac[1]), PR - 2, PR)) % PR)
    out = []
    for l in sorted(set(roots)):
        if l == 0 or l in eig: continue
        comp, K0 = S.excess_basis(l)
        if not comp: continue
        Qd = forms(S, l, comp, Ps0 + S.coker_extra(l))
        ok, dd = no_common_zero(Qd, len(comp), len(comp) + 4)
        if not ok: out.append(l)
    return e, eig, out


def lam_star_gcd(T):
    """values where II(lambda) vanishes identically: roots of the gcd of all coefficients; second-order exceptional values of delta = Pi_0 + lambda Pi_1 on the full cokernel (as in exc_full.run)"""
    S = SecondFull(T)
    Ps0 = S.cokernel_P(); pairs = pairs_E(S); e = len(pairs)
    rg, eig = exceptional_lambdas(S.M1, S.M2); eig = sorted(eig)
    NB, nbdeg = poly_kernel(S.M1, S.M2, S.M1.ncols() - rg)
    Ev = [vec_to_poly(S.BA, p[0]) for p in pairs] + [vec_to_poly(S.BA, p[1]) for p in pairs]
    jE = [[S.jets(pi, E) for E in Ev] for pi in range(2)]
    groups = [[(P, 0)] for P in Ps0] + [[(vec_to_poly(S.BP, c), m) for m, c in enumerate(cf) if any(c)] for cf in NB]
    cache = {}
    def psi(pi, P, idx, u, v):
        key = (pi, idx, min(u, v), max(u, v))
        if key not in cache:
            H = Jet.mul(Jet.mul(S.jets(pi, P), jE[pi][u]), jE[pi][v]); cache[key] = S.psis[pi].psi_full(H)
        return cache[key]
    L = nmod_poly([0, 1], PR); one = nmod_poly([1], PR); Q = []; idx = 0
    for g in groups:
        q = {}
        for (P, m) in g:
            for i in range(e):
                for j in range(i, e):
                    tot = nmod_poly([0], PR)
                    for pi, w in ((0, one), (1, L)):
                        a = psi(pi, P, idx, i, j); b = (psi(pi, P, idx, i, e + j) + psi(pi, P, idx, e + i, j)) % PR
                        c = psi(pi, P, idx, e + i, e + j)
                        tot = tot + w * nmod_poly([c, (-b) % PR, a], PR)
                    if i != j: tot = tot * 2
                    tot = tot * (L ** m)
                    ex = [0] * e; ex[i] += 1; ex[j] += 1; ex = tuple(ex)
                    q[ex] = q.get(ex, nmod_poly([0], PR)) + tot
            idx += 1
        Q.append(q)
    g = None
    for q in Q:
        for p in q.values():
            if p.degree() >= 0 and any(int(c) for c in p.coeffs()):
                g = p if g is None else g.gcd(p)
    roots = []
    if g is not None and g.degree() > 0:
        for fac, mult in g.factor()[1]:
            if fac.degree() == 1: roots.append((-int(fac[0]) * pow(int(fac[1]), PR - 2, PR)) % PR)
    return e, eig, sorted(r for r in set(roots) if r != 0), (g.degree() if g is not None else None)


def signed(x): return x if x < PR // 2 else x - PR

def rational(x):
    """small rational a/b congruent to x mod PR, if any"""
    for b in range(1, 50):
        a = x * b % PR
        if a < 1000 or PR - a < 1000: return f"{signed(a)}/{b}" if b > 1 else f"{signed(a)}"
    return None

if __name__ == "__main__":
    case = sys.argv[1]; n, degs, planes, pair, chain = CASES[case]
    for seed in [int(s) for s in sys.argv[2:]]:
        X = Gr2CI(n, degs, planes, seed)
        ratio = 1; cal = []
        for (i, j) in chain:
            eig, _ = lam_c(X, i, j)
            assert len(eig) == 1, (i, j, eig)
            ratio = ratio * eig[0] % PR; cal.append(signed(eig[0]))
        T = TwoPlanes(n, degs, None, X=view(X, *pair))
        e, eig, stars = lam_star(T)
        nat = [st * pow(ratio, PR - 2, PR) % PR for st in (stars or [])]
        print(f"{case} seed {seed}: calibration lambda_c^raw along the chain {cal}; pair excess {e}, "
              f"first-order exceptional {[signed(x) for x in eig]}; lambda_*^raw {[signed(x) for x in (stars or [])]}; "
              f"lambda_*^nat {[signed(x) for x in nat]} = {[rational(x) for x in nat]}", flush=True)
