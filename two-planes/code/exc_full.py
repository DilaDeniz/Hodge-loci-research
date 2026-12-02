"""Exceptional set of the second-order obstruction on the FULL cokernel of dPhi_lambda, as a polynomial problem in lambda.

For lambda not an eigenvalue of the pencil M1 + lambda M2 the cokernel is (I(Pi1) ∩ I(Pi2))_(k-1,b) plus N(lambda),
where N is a polynomial basis of the right kernel of the pencil on BP (block-Toeplitz solve, minimal degrees first).
The excess is spanned by A_s = sum_i s_i (lambda E1_i - E2_i) (pairs of sym_gr.pairs_E), and
    II_P(A) = psi_1(P A^2) + lambda psi_2(P A^2)
has coefficients that are polynomials in lambda.  The family of quadrics is Artinian in degree t0 for generic lambda;
the exceptional lambda are among the common roots of the maximal minors of the degree-t0 multiplication matrix
(random Cauchy-Binet combinations, interpolation, gcd).  Each candidate in F_p is re-checked directly with the
nullspace at that lambda (decide_full.forms), and a random lambda is checked both ways.
usage: python3 exc_full.py n d1,.. name"""
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from second_full import *
from twoplanes_gr import TwoPlanes
from scan_gr import orbits
from sym_gr import pairs_E
from linkage_gr import exceptional_lambdas
from quadzero import mult_matrix, quot_dims, no_common_zero
from decide_full import forms
from flint import nmod_poly


def poly_kernel(M1, M2, target, dmax=8, seed=7):
    """polynomial vectors P(l) = sum_m l^m P_m with (M1 + l M2) P(l) = 0, independent at a random l"""
    rng = random.Random(seed)
    nr, nc = M1.nrows(), M1.ncols()
    lam0 = rng.randrange(2, PR)
    basis, degs = [], []

    def ev(coeffs, l):
        return [sum(c[j] * pow(l, m, PR) for m, c in enumerate(coeffs)) % PR for j in range(nc)]
    E1 = [(i, j, int(M1[i, j])) for i in range(nr) for j in range(nc) if int(M1[i, j])]
    E2 = [(i, j, int(M2[i, j])) for i in range(nr) for j in range(nc) if int(M2[i, j])]
    for d in range(dmax + 1):
        if len(basis) == target: break
        B = nmod_mat((d + 2) * nr, (d + 1) * nc, PR)
        for m in range(d + 1):
            for i, j, a in E1: B[m * nr + i, m * nc + j] = a
            for i, j, a in E2: B[(m + 1) * nr + i, m * nc + j] = a
        X, nk = B.nullspace()
        for c in range(nk):
            if len(basis) == target: break
            vec = [int(X[r, c]) for r in range((d + 1) * nc)]
            coeffs = [vec[m * nc:(m + 1) * nc] for m in range(d + 1)]
            cand = basis + [coeffs]
            Mx = nmod_mat(len(cand), nc, PR)
            for a, cf in enumerate(cand):
                for j, v in enumerate(ev(cf, lam0)): Mx[a, j] = v
            if Mx.rank() == len(cand):
                basis.append(coeffs); degs.append(d)
    return basis, degs


def interp(xs, ys):
    poly = nmod_poly([0], PR)
    for i, xi in enumerate(xs):
        num = nmod_poly([1], PR); den = 1
        for j, xj in enumerate(xs):
            if j != i:
                num = num * nmod_poly([(-xj) % PR, 1], PR); den = den * (xi - xj) % PR
        poly = poly + num * (ys[i] * pow(den, PR - 2, PR) % PR)
    return poly


def run(n, degs, name, seed=1):
    k = (2 * (n - 2) - len(degs)) // 2
    T = TwoPlanes(n, degs, orbits(n, k)[name], seed)
    S = SecondFull(T)
    Ps0 = S.cokernel_P()
    pairs = pairs_E(S); e = len(pairs)
    rg, eig = exceptional_lambdas(S.M1, S.M2)
    nc = S.M1.ncols()
    NB, nbdeg = poly_kernel(S.M1, S.M2, nc - rg)
    print(f"Gr(2,{n})∩{tuple(degs)} {name}: excess {e}; cokernel = {len(Ps0)} (I∩I) + {len(NB)} extra directions,"
          f" polynomial basis of degrees {nbdeg}; first-order exceptional {[l if l < PR // 2 else l - PR for l in eig]}",
          flush=True)
    # polys E1_0..E1_{e-1}, E2_0..E2_{e-1}
    Ev = [vec_to_poly(S.BA, p[0]) for p in pairs] + [vec_to_poly(S.BA, p[1]) for p in pairs]
    jE = [[S.jets(pi, E) for E in Ev] for pi in range(2)]
    groups = [[(P, 0)] for P in Ps0] + [[(vec_to_poly(S.BP, c), m) for m, c in enumerate(cf) if any(c)] for cf in NB]
    cache = {}

    def psi(pi, P, idx, u, v):
        key = (pi, idx, min(u, v), max(u, v))
        if key not in cache:
            jP = S.jets(pi, P)
            H = Jet.mul(Jet.mul(jP, jE[pi][u]), jE[pi][v])
            cache[key] = S.psis[pi].psi_full(H)
        return cache[key]
    L = nmod_poly([0, 1], PR)
    one = nmod_poly([1], PR)
    Q = []   # list of {exponent tuple: nmod_poly}
    idx = 0
    for g in groups:
        q = {}
        for (P, m) in g:
            for i in range(e):
                for j in range(i, e):
                    tot = nmod_poly([0], PR)
                    for pi, w in ((0, one), (1, L)):
                        a = psi(pi, P, idx, i, j)                                   # E1_i E1_j
                        b = (psi(pi, P, idx, i, e + j) + psi(pi, P, idx, e + i, j)) % PR
                        c = psi(pi, P, idx, e + i, e + j)                           # E2_i E2_j
                        tot = tot + w * nmod_poly([c, (-b) % PR, a], PR)
                    if i != j: tot = tot * 2
                    tot = tot * (L ** m)
                    ex = [0] * e; ex[i] += 1; ex[j] += 1; ex = tuple(ex)
                    q[ex] = q.get(ex, nmod_poly([0], PR)) + tot
            idx += 1
        Q.append(q)
    D = max((p.degree() for q in Q for p in q.values()), default=0)

    def quads_at(l):
        # all directions are kept (an identically vanishing one gives a zero column), so that the columns of the
        # multiplication matrix are the same for every lambda
        return [{ex: int(p(l)) for ex, p in q.items() if int(p(l))} for q in Q]
    rng = random.Random(11)
    # generic degree t0 and a consistency check against decide_full at random lambdas
    tmax = e + 4
    gen = [rng.randrange(2, PR) for _ in range(int(os.environ.get('NCHECK', 2)))]
    t0 = None
    for t in range(2, tmax + 1):
        if all(quot_dims(quads_at(l), e, t)[-1] == 0 for l in gen):
            t0 = t; break
    for l in gen:
        comp, K0 = S.excess_basis(l)
        Qd = forms(S, l, comp, Ps0 + S.coker_extra(l))
        print(f"  check lambda={l}: quotient dims polynomial model {quot_dims(quads_at(l), e, tmax)},"
              f" direct {quot_dims(Qd, e, tmax)}", flush=True)
    if t0 is None:
        print("  generic lambda: common zero", flush=True); return
    nr = len(monos(t0, e))
    deg_bound = nr * D
    xs = list(range(2, deg_bound + 4))
    g = None
    for trial in range(3):
        Ms = [mult_matrix(quads_at(x), e, t0) for x in xs]
        ncol = max(M[2] for M in Ms)
        C = nmod_mat(ncol, nr, PR)
        for i in range(ncol):
            for j in range(nr): C[i, j] = rng.randrange(PR)
        ys = [int((M * C).det()) for (M, a, b) in Ms]
        p = interp(xs, ys)
        g = p if g is None else g.gcd(p)
    print(f"  Artinian in degree {t0} for generic lambda; entries of degree <= {D};"
          f" gcd of three random maximal-minor combinations: degree {g.degree()}", flush=True)
    roots, others = [], []
    if g.degree() > 0:
        for fac, mult in g.factor()[1]:
            if fac.degree() == 1:
                roots.append(((-int(fac[0]) * pow(int(fac[1]), PR - 2, PR)) % PR, mult))
            else:
                others.append((fac.degree(), mult))
    print(f"  candidate roots in F_p: {[(r if r < PR // 2 else r - PR, m) for r, m in roots]};"
          f" irreducible factors of higher degree: {others}", flush=True)
    for l in sorted(set([r for r, _ in roots] + list(eig))):
        if l == 0: continue
        comp, K0 = S.excess_basis(l)
        ext = S.coker_extra(l)
        if not comp:
            print(f"  lambda={l if l < PR // 2 else l - PR}: excess 0", flush=True); continue
        Qd = forms(S, l, comp, Ps0 + ext)
        ok, dd = no_common_zero(Qd, len(comp), len(comp) + 4)
        print(f"  lambda={l if l < PR // 2 else l - PR}: excess {len(comp)}, cokernel {len(Ps0)}+{len(ext)},"
              f" quotient dims {dd} -> no nonzero zero: {ok}", flush=True)


if __name__ == "__main__":
    n = int(sys.argv[1]); degs = [int(t) for t in sys.argv[2].split(",")]
    for nm in sys.argv[3:]:
        run(n, degs, nm)
