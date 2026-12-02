"""Exploration: plane rings and the rank of dPhi for two planes on complete intersections in Gr(2,n)."""
import sys
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from grci import *

CONF5 = {
    'ss-line': [('s', 0, [1, 2, 3]), ('s', 0, [1, 2, 4])],
    'ss-point': [('s', 0, [1, 2, 3]), ('s', 1, [0, 3, 4])],
    'ss-disj': [('s', 0, [1, 2, 3]), ('s', 1, [2, 3, 4])],
    'rr-point': [('r', (0, 1, 2)), ('r', (0, 1, 3))],
    'rr-disj': [('r', (0, 1, 2)), ('r', (0, 3, 4))],
    'sr-line': [('s', 0, [1, 2, 3]), ('r', (0, 1, 2))],
    'sr-point': [('s', 0, [1, 2, 3]), ('r', (0, 1, 4))],
    'sr-disj': [('s', 0, [1, 2, 3]), ('r', (1, 2, 4))],
}


def restriction_matrix(X, pi, q, j):
    """restriction S_(q,j) -> C[P,z]_(q,j) on the standard-monomial basis restricted to monomials supported on the
    union of the planes (others restrict to zero on both).  Returns (list of basis labels, dict label -> {mono: c})"""
    pass


def pairing(X, pi, ring, phi):
    """B(a, p) = phi(a p) for a in C[P,z]_(1,0), p in C[P,z]_(k-1,b) monomials"""
    k, b = X.k, X.b
    nul, tgt, tix = phi
    A1 = bimonos(1, 0, ring.nu, X.degs); Ap = bimonos(k - 1, b, ring.nu, X.degs)
    B = nmod_mat(len(A1), max(len(Ap), 1), PR)
    y = nul[0]
    for i, a in enumerate(A1):
        for j, p in enumerate(Ap):
            m = tuple(x + z for x, z in zip(a, p))
            B[i, j] = y[tix[m]]
    return A1, Ap, B


def run(n, degs, specs, seed=1):
    X = Gr2CI(n, degs, specs, seed)
    k, b = X.k, X.b
    print(f"Gr(2,{n}) ∩ {tuple(degs)}, k={k}, b={b}, planes {specs}")
    for pi, P in enumerate(X.planes):
        R0 = PlaneRing(X, pi)
        Rs = PlaneRing(X, pi, extra=sat_extra(X, pi))
        print(f"  plane {pi} ({P.kind}): #gens {len(X.gens[pi])}, sat extra {len(Rs.gens) - len(R0.gens)};"
              f" dims (1,0): {R0.quot_dim(1, 0)}/{Rs.quot_dim(1, 0)},  (k-1,b): {R0.quot_dim(k - 1, b)}/{Rs.quot_dim(k - 1, b)},"
              f"  (k,b): {R0.quot_dim(k, b)}/{Rs.quot_dim(k, b)},  (k+1,b): {Rs.quot_dim(k + 1, b)}")
        if Rs.quot_dim(k, b) == 1:
            phi = Rs.functional()
            A1, Ap, B = pairing(X, pi, Rs, phi)
            print(f"     pairing rank {B.rank()} (dims {len(A1)} x {len(Ap)})")
    return X


if __name__ == "__main__":
    n = int(sys.argv[1]); degs = [int(t) for t in sys.argv[2].split(",")]
    names = sys.argv[3:] or list(CONF5)
    for nm in names:
        run(n, degs, CONF5[nm])
