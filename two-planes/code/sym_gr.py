"""Natural normalisation through a symmetry, and the lambda-structure of II (exact mod p).

If a permutation sigma of the basis swaps Pi1 and Pi2 and X is sigma-invariant, then phi_2(H) = phi_1(sigma^* H): the
Pluecker volume form has weight det^{-2}, so sigma^* Omega = Omega.  In this normalisation:
  * first order: the exceptional value lambda_c = -kappa (kappa-proportionality of the linkage form);
  * second order: II(lambda) = lambda (lambda U + V) with U = a - 2 b_2, V = c - 2 b_1 (paper, Lemma lambda-structure),
    computed from E_1 in T V_2, E_2 in T V_1 with M_1 E_1 = M_2 E_2 (lambda-independent); we report the lambda where
    lambda U + V acquires a nonzero zero.
usage: python3 sym_gr.py n d1,..,dr name"""
import sys, random
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import grci
from grci import *
from twoplanes_gr import TwoPlanes
from linkage_gr import Linkage, exceptional_lambdas
from second_gr import Second, vec_to_poly
from scan_gr import orbits
from obstr_gr import decide

SYM = {'ss-cv-c1': None, 'rr-pt': None, 'ss-pt-t1': None}


def find_swap(specs, n):
    """a permutation of {0..n-1} mapping plane 1 onto plane 2 and plane 2 onto plane 1 (search over transpositions
    and products of two transpositions)"""
    import itertools
    def img(spec, s):
        if spec[0] == 's': return ('s', s[spec[1]], sorted(s[j] for j in spec[2]))
        return ('r', tuple(sorted(s[j] for j in spec[1])))
    def norm(spec):
        return ('s', spec[1], sorted(spec[2])) if spec[0] == 's' else ('r', tuple(sorted(spec[1])))
    cands = []
    for a, b in itertools.combinations(range(n), 2):
        s = list(range(n)); s[a], s[b] = b, a; cands.append(s)
    for (a, b), (c, d) in itertools.combinations(list(itertools.combinations(range(n), 2)), 2):
        if len({a, b, c, d}) < 4: continue
        s = list(range(n)); s[a], s[b] = b, a; s[c], s[d] = d, c; cands.append(s)
    out = []
    for s in cands:
        if norm(img(specs[0], s)) == norm(specs[1]) and norm(img(specs[1], s)) == norm(specs[0]):
            out.append(s)
    return out


def act_pair(s, i, j):
    a, b = s[i], s[j]
    return ((a, b), 1) if a < b else ((b, a), -1)


def act_poly(f, s):
    out = {}
    for T, c in f.items():
        sg = 1; new = []
        for (i, j) in T:
            pq, e = act_pair(s, i, j); new.append(pq); sg *= e
        key = tuple(sorted(new))
        out[key] = (out.get(key, 0) + c * sg) % PR
    return {k: v for k, v in out.items() if v}


class SymGr2CI(Gr2CI):
    def __init__(self, n, degs, specs, s, seed=1):
        self.swap = s
        super().__init__(n, degs, specs, seed)

    def random_in_ideal(self, d):
        f = super().random_in_ideal(d)
        return padd(f, act_poly(f, self.swap))


def transported_phi(T, s):
    """phi_2 := phi_1 o sigma^*: on monomials of C[Pi2, z]_(k,b)"""
    X = T.X; P1, P2 = X.planes
    nul1, tgt1, tix1 = T.phis[0]; y1 = nul1[0]
    nul2, tgt2, tix2 = T.phis[1]
    # variable map: P1 var t (pair p) -> P2 var t' (pair sigma(p)) with sign
    vm = {}
    for pq, (t, s1) in P1.rmap.items():
        (pq2, e) = act_pair(s, *pq)
        t2, s2 = P2.rmap[pq2]
        vm[t] = (t2, s1 * e * s2)          # v1_t = s1 p ; sigma(p) = e pq2 ; v2_t2 = s2 pq2
    y2 = [0] * len(tgt2)
    for m1, i1 in tix1.items():
        e2 = [0] * P2.nv; sg = 1
        for t in range(P1.nv):
            if m1[t]:
                t2, sgn = vm[t]; e2[t2] += m1[t]; sg *= sgn ** m1[t]
        m2 = tuple(e2) + m1[P1.nv:]
        y2[tix2[m2]] = y1[i1] * sg % PR
    # sanity: proportional to the computed annihilator
    old = nul2[0]
    i0 = next(i for i in range(len(old)) if old[i])
    ratio = y2[i0] * pow(old[i0], PR - 2, PR) % PR
    prop = all((y2[i] - ratio * old[i]) % PR == 0 for i in range(len(old)))
    T.phis[1] = ([y2], tgt2, tix2)
    return prop


def pairs_E(S):
    """E_1 in ker M_2, E_2 in ker M_1 with E_1^T M_1 = E_2^T M_2 != 0: list of (E_1, E_2) (vectors over BA)"""
    K1 = left_null(S.M1); K2 = left_null(S.M2)
    nP = S.M1.ncols()
    rows = []
    for w in K2:
        rows.append([sum(w[i] * int(S.M1[i, j]) for i in range(len(w))) % PR for j in range(nP)])
    for w in K1:
        rows.append([(-sum(w[i] * int(S.M2[i, j]) for i in range(len(w)))) % PR for j in range(nP)])
    B = nmod_mat(len(rows), nP, PR)
    for i, r in enumerate(rows):
        for j, x in enumerate(r): B[i, j] = x
    sols = left_null(B)
    out = []; chis = []
    for sol in sols:
        x, y = sol[:len(K2)], sol[len(K2):]
        E1 = [sum(x[t] * K2[t][i] for t in range(len(K2))) % PR for i in range(len(S.BA))]
        E2 = [sum(y[t] * K1[t][i] for t in range(len(K1))) % PR for i in range(len(S.BA))]
        chi = [sum(E1[i] * int(S.M1[i, j]) for i in range(len(E1))) % PR for j in range(nP)]
        if not any(chi): continue
        # keep independent chi's
        Mx = nmod_mat(len(chis) + 1, nP, PR)
        for a, c in enumerate(chis + [chi]):
            for j, v in enumerate(c): Mx[a, j] = v
        if Mx.rank() == len(chis) + 1:
            chis.append(chi); out.append((E1, E2))
    return out


def UV(S, pairs, Ps):
    """quadratic maps U, V on span(pairs): II(lambda)(s) = lambda (lambda U(s) + V(s)); returns dict of
    coefficient vectors {(i,j): (U_ij, V_ij)} with (i,j) the monomial s_i s_j (off-diagonal = full coefficient)"""
    psi1, psi2 = S.psis
    def comb(coeffs):
        E1 = [sum(c * p[0][i] for c, p in zip(coeffs, pairs)) % PR for i in range(len(S.BA))]
        E2 = [sum(c * p[1][i] for c, p in zip(coeffs, pairs)) % PR for i in range(len(S.BA))]
        return vec_to_poly(S.BA, E1), vec_to_poly(S.BA, E2)
    def uv(coeffs):
        E1, E2 = comb(coeffs)
        U, V, chk = [], [], []
        for P in Ps:
            a = psi1.psi(P, [E1, E1]); b1 = psi1.psi(P, [E1, E2])
            b2 = psi2.psi(P, [E1, E2]); c = psi2.psi(P, [E2, E2])
            z1 = psi1.psi(P, [E2, E2]); z2 = psi2.psi(P, [E1, E1])
            U.append((a - 2 * b2) % PR); V.append((c - 2 * b1) % PR); chk.append(z1 == 0 and z2 == 0)
        return U, V, all(chk)
    e = len(pairs); out = {}; ok = True
    for i in range(e):
        co = [1 if t == i else 0 for t in range(e)]
        out[(i, i)] = uv(co)[:2]; ok &= uv(co)[2]
    for i in range(e):
        for j in range(i + 1, e):
            co = [1 if t in (i, j) else 0 for t in range(e)]
            U, V, c = uv(co); ok &= c
            out[(i, j)] = ([(x - out[(i, i)][0][t] - out[(j, j)][0][t]) % PR for t, x in enumerate(U)],
                           [(x - out[(i, i)][1][t] - out[(j, j)][1][t]) % PR for t, x in enumerate(V)])
    return out, ok


def exceptional_second(uvd, e, nP):
    """lambda values (nonzero) where lambda U + V has a nonzero zero on C^e (e = 1 or 2)"""
    from flint import nmod_poly
    if e == 1:
        U, V = uvd[(0, 0)]
        # lambda U + V = 0 for one lambda iff U, V proportional
        i0 = next((t for t in range(nP) if U[t]), None)
        if i0 is None:
            return ('U=V=0' if not any(V[t] for t in range(nP)) else 'U=0'), None
        lam = (-V[i0] * pow(U[i0], PR - 2, PR)) % PR
        prop = all((lam * U[t] + V[t]) % PR == 0 for t in range(nP))
        return ('proportional' if prop else 'independent'), (lam if prop else None)
    # e = 2: rows (a, b, c) of lambda U + V; rank < 3 where all 3x3 minors vanish
    import itertools, random
    rng = random.Random(3)
    def row(lam, t):
        return [(lam * uvd[kk][0][t] + uvd[kk][1][t]) % PR for kk in ((0, 0), (0, 1), (1, 1))]
    roots = None
    for _ in range(3):
        Rm = [[rng.randrange(PR) for _ in range(nP)] for _ in range(3)]
        def projdet(lam):
            M = nmod_mat(3, 3, PR)
            for a in range(3):
                for c in range(3):
                    M[a, c] = sum(Rm[a][t] * row(lam, t)[c] for t in range(nP)) % PR
            return int(M.det())
        xs = [1, 2, 3, 4]; ys = [projdet(x) for x in xs]
        poly = nmod_poly([0], PR)
        for i, xi in enumerate(xs):
            num = nmod_poly([1], PR); den = 1
            for j, xj in enumerate(xs):
                if j != i: num = num * nmod_poly([(-xj) % PR, 1], PR); den = den * (xi - xj) % PR
            poly = poly + num * (ys[i] * pow(den, PR - 2, PR) % PR)
        rs = set()
        if poly.degree() < 0: rs = None
        else:
            for fac, ee in poly.factor()[1]:
                if fac.degree() == 1:
                    rs.add((-int(fac[0]) * pow(int(fac[1]), PR - 2, PR)) % PR)
        if rs is None: continue
        roots = rs if roots is None else roots & rs
    res = {}
    for lam in sorted(roots or []):
        if lam == 0: continue
        vals = {(0, 0): [row(lam, t)[0] for t in range(nP)], (0, 1): [row(lam, t)[1] for t in range(nP)],
                (1, 1): [row(lam, t)[2] for t in range(nP)]}
        ok, info = decide(2, vals, nP)
        res[lam] = (ok, info)
    return 'e2', res


def show(lam):
    if lam is None: return None
    return lam if lam < PR // 2 else lam - PR


def run(n, degs, name, seed=1):
    k = (2 * (n - 2) - len(degs)) // 2
    specs = orbits(n, k)[name]
    T = None
    for s in find_swap(specs, n)[::-1]:
        try:
            Xs = SymGr2CI(n, degs, specs, s, seed)
            T = TwoPlanes(n, degs, specs, seed, X=Xs)
            break
        except AssertionError:
            continue
    assert T is not None, "no non-degenerate symmetric configuration found"
    prop = transported_phi(T, s)
    cz, r1, r2, ex = T.excess()
    BA, BP, (M1, M2) = T.Mmats()
    rg, exc = exceptional_lambdas(M1, M2)
    Lk = Linkage(T); th, N = Lk.thetas()
    kappa = Lk.proportional(th) if th and th[0] else None
    print(f"Gr(2,{n})∩{tuple(degs)} {name}, swap {s}: transported phi_2 proportional to annihilator: {prop}")
    print(f"  first order: codim TV_Z={cz}, rank={rg}, excess={cz - rg}, jumps at lambda={[show(l) for l in exc]},"
          f" lambda_c=-kappa={show((-kappa) % PR) if kappa else None}")
    S = Second(T)
    Ps = S.cokernel_P(12)
    pairs = pairs_E(S)
    print(f"  lambda-independent excess pairs (E1 in TV_2, E2 in TV_1): {len(pairs)}")
    if not pairs: return
    uvd, ok = UV(S, pairs, Ps)
    print(f"  checks psi_1(P E2^2) = psi_2(P E1^2) = 0: {ok}")
    kind, data = exceptional_second(uvd, len(pairs), len(Ps))
    if kind == 'e2':
        print(f"  second order: lambda U + V has a nonzero zero only at lambda in "
              f"{ {show(l): v for l, v in data.items()} } (others: none)")
    else:
        print(f"  second order (e=1): U, V {kind}; II(lambda) = lambda (lambda - {show(data)}) U" if data else
              f"  second order (e=1): U, V {kind}")


if __name__ == "__main__":
    n = int(sys.argv[1]); degs = [int(t) for t in sys.argv[2].split(",")]
    for nm in sys.argv[3:]:
        run(n, degs, nm)
