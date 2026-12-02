"""lambda_* in natural normalisation by a symmetry swapping the two planes (used where calibration chains force X singular).
Let g be a permutation of the basis of V with g(Pi_1) = Pi_2, and take X with g.f_i = eps_i f_i (f_i + eps_i g.f_i); then
y_i -> eps_i y_i keeps F = sum y_i f_i invariant and (g, eps) acts on the Cox ring.  Natural functionals are canonical, so
phi_2^nat(gP) = chi phi_1^nat(P) with chi = chi(g, eps) = +-1 a character value.  With phi_j^raw = c_j phi_j^nat and
r = phi_2^raw(gP)/phi_1^raw(P) (constant in P, checked), c_2/c_1 = r chi and lambda^nat = lambda^raw r chi.
chi is calibrated on a codimension-one pair (lambda_c^nat = 1) swapped by a permutation of the same parity, same eps.
lambda_* on the symmetric X: common root of all coefficients of II(lambda) (II(lambda_*) = 0 identically), lam_star_gcd.
usage: python3 lambda_star_sym.py seed ..."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from grci import Gr2CI, PR
from twoplanes_gr import TwoPlanes, restrict_pmono
from lambda_star_nat import lam_star_gcd, lam_c, signed, rational

def perm_pair(g, i, j):
    a, b = g[i], g[j]
    return ((a, b), 1) if a < b else ((b, a), -1)

def act(g, T):
    out = []; s = 1
    for (i, j) in T:
        p, e = perm_pair(g, i, j); out.append(p); s *= e
    return tuple(sorted(out)), s

def symmetrize(X, g, eps):
    """f -> sum_k eps^k g^k.f over the cyclic group <g> (g of order 2 or 4), so that g.f = eps f"""
    order, h_ = 1, list(g)
    while h_ != list(range(len(g))): h_ = [g[x] for x in h_]; order += 1
    for idx, f in enumerate(X.fs):
        h = dict(f); cur = dict(f)
        for k in range(1, order):
            nxt = {}
            for T, c in cur.items():
                T2, s = act(g, T); nxt[T2] = (nxt.get(T2, 0) + eps[idx] * s * c) % PR
            cur = nxt
            for T, c in cur.items(): h[T] = (h.get(T, 0) + c) % PR
        X.fs[idx] = {T: v for T, v in h.items() if v}
    X.gens = [X.jac_on_plane(P) for P in X.planes]
    return X

def ratio(T, g, eps):
    """set of values r with phi_2(g.P) = r phi_1(P) on spanning elements of S_(k,b); a single value = consistent"""
    rs = set(); cnt = 0
    def phi(pi, alpha, Tm, sgn=1):
        x = restrict_pmono(T.X.planes[pi], Tm)
        if x is None: return 0
        nul, tgt, tix = T.phis[pi]; y = nul[0]
        m = x[0] + tuple(alpha)
        return (sgn * x[1] * y[tix[m]]) % PR if m in tix else 0
    for (alpha, Tm) in T.basis(T.k, T.b):
        v1 = phi(0, alpha, Tm)
        if not v1: continue
        T2, s = act(g, Tm)
        for a, e in zip(alpha, eps):
            if e < 0 and a % 2: s = -s
        rs.add(phi(1, alpha, T2, s) * pow(v1, PR - 2, PR) % PR); cnt += 1
        if len(rs) > 1 or cnt > 60: break
    return rs

def sign_of(g):
    s, seen = 1, set()
    for i in range(len(g)):
        if i in seen: continue
        j, L = i, 0
        while j not in seen: seen.add(j); j = g[j]; L += 1
        if L % 2 == 0: s = -s
    return s

def chi_of(n, degs, eps, planes, g, seed):
    X = symmetrize(Gr2CI(n, degs, planes, seed), g, eps)
    eig, T = lam_c(X, 0, 1)
    rc = ratio(T, g, eps); assert len(rc) == 1 and len(eig) == 1, (rc, eig)
    return pow(eig[0] * rc.pop() % PR, PR - 2, PR)

def star_of(n, degs, eps, planes, g, seed, chi):
    X = symmetrize(Gr2CI(n, degs, planes, seed), g, eps)
    T = TwoPlanes(n, degs, None, X=X)
    r = ratio(T, g, eps); assert len(r) == 1, r; r = r.pop()
    e, eig, stars, gdeg = lam_star_gcd(T)
    return e, r, stars, [st * r % PR * chi % PR for st in stars]

# (name, n, degs, eps, target planes, [(g_target, calibration planes, g_calibration)])
CASES = [
    ("Gr(2,5)n(1,3) rho rho disjoint (dim V3 cap V3' = 1); chains give lambda_*^nat = 1 (lambda_star_nat.py)", 5, [1, 3], (1, -1),
     [('r', (0, 1, 2)), ('r', (0, 3, 4))],
     [([0, 3, 4, 1, 2], [('s', 0, [1, 2, 3]), ('s', 0, [1, 2, 4])], [0, 2, 1, 4, 3])]),       # even involutions
    ("Gr(2,6)n(1,1,1,2) rho rho disjoint (V3 cap V3' = 0)", 6, [1, 1, 1, 2], (1, 1, -1, 1),
     [('r', (0, 1, 2)), ('r', (3, 4, 5))],
     [([3, 4, 5, 0, 1, 2], [('s', 0, [1, 2, 3]), ('s', 0, [1, 2, 4])], [0, 1, 2, 4, 3, 5]),    # odd involutions,
      ([3, 4, 5, 0, 1, 2], [('s', 0, [1, 2, 3]), ('s', 0, [1, 2, 5])], [0, 1, 2, 5, 4, 3])]),   # two calibrations
]

if __name__ == "__main__":
    seeds = [int(s) for s in sys.argv[1:]] or [1]
    for (name, n, degs, eps, planes, swaps) in CASES:
        print(f"{name}, eps = {eps}", flush=True)
        for seed in seeds:
            for (g, cplanes, gc) in swaps:
                assert sign_of(g) == sign_of(gc)
                try:
                    chi = chi_of(n, degs, eps, cplanes, gc, seed)
                    e, r, raw, nat = star_of(n, degs, eps, planes, g, seed, chi)
                    print(f"  seed {seed}, swap {'even' if sign_of(g) > 0 else 'odd '} {g}: chi = {signed(chi)}; excess {e}, "
                          f"ratio r = {signed(r)}, lambda_*^raw {[signed(x) for x in raw]} -> lambda_*^nat {[rational(x) for x in nat]}", flush=True)
                except AssertionError as ex:
                    print(f"  seed {seed}, swap {g}: degenerate symmetric X ({str(ex)[:80]})", flush=True)
