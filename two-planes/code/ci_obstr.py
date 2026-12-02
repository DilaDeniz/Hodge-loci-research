"""Second-order obstruction II(lambda) for two k-planes on a complete intersection (Cayley trick; exact mod p).
usage: python3 ci_obstr.py degs k c seed      e.g.  python3 ci_obstr.py 2,3 2 2 1
ker dPhi_lambda / T V_Z is spanned by lambda E1^a - E2^a (E1^a in T V_2, E2^a in T V_1, M1 E1^a = M2 E2^a).
II(lambda)(sum c_a v_a)_P = sum_{a,b} c_a c_b [theta1_1 + lambda theta1_2](P v_a v_b);  printed: for each cokernel P and
pair (a, b) the cubic polynomial in lambda, its value divided by lambda(lambda - l0) for the l0 found, and an invariance check."""
import sys, random, time
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from ci_planes import *

def kernel(M):
    X, nul = M.nullspace()
    return [[int(X[i, j]) for i in range(M.ncols())] for j in range(nul)]

def matvec(M, v):
    return [sum(int(M[i, j]) * v[j] for j in range(M.ncols())) % PR for i in range(M.nrows())]

def vec_to_poly(v, mons_):
    return {m: c % PR for m, c in zip(mons_, v) if c % PR}

def interp_cubic(vals):
    """vals at lambda = 0,1,2,3 -> coefficients [c0, c1, c2, c3]"""
    xs = [0, 1, 2, 3]
    A = nmod_mat(4, 4, [pow(x, j, PR) for x in xs for j in range(4)], PR)
    b = nmod_mat(4, 1, vals, PR)
    sol = A.solve(b)
    return [int(sol[j, 0]) for j in range(4)]

def sgn(v): return v if v < PR // 2 else v - PR

def run(degs, k, c, seed):
    t0 = time.time()
    X = TwoPlanesCI(degs, k, c, seed)
    Ps, As, M1, M2 = X.dphi()
    nA, nP = len(As), len(Ps)
    K1, K2 = kernel(M1), kernel(M2)
    KZ = kernel(vstack(M1, M2))
    codimZ = nA - len(KZ)
    ranks = {}
    for lam in (7, 11):
        Ml = nmod_mat(nP, nA, PR)
        for i in range(nP):
            for j in range(nA): Ml[i, j] = (int(M1[i, j]) + lam * int(M2[i, j])) % PR
        ranks[lam] = Ml.rank()
        if lam == 7: cok = kernel(Ml.transpose())
    st2 = nmod_mat(2 * nA, nP, PR)
    for i in range(nP):
        for j in range(nA): st2[j, i] = M1[i, j]; st2[nA + j, i] = M2[i, j]
    common = kernel(st2)
    print(f"degs={tuple(degs)} k={k} c={c} seed={seed}: codim TV_Z={codimZ}, rank dPhi={ranks}, coker {len(cok)} (common {len(common)})", flush=True)
    # lambda-structure: pairs (E1, E2)
    n1, n2 = len(K2), len(K1)
    Cm = nmod_mat(nP, n1 + n2, PR)
    MK2 = [matvec(M1, v) for v in K2]; MK1 = [matvec(M2, v) for v in K1]
    for i in range(nP):
        for a in range(n1): Cm[i, a] = MK2[a][i]
        for bb in range(n2): Cm[i, n1 + bb] = (-MK1[bb][i]) % PR
    sols = kernel(Cm)
    pairs = []
    imgs = []
    for s_ in sols:
        e1 = [sum(s_[a] * K2[a][j] for a in range(n1)) % PR for j in range(nA)]
        img = matvec(M1, e1)
        if not any(img): continue
        trial = imgs + [img]
        if nmod_mat(len(trial), nP, [x for r in trial for x in r], PR).rank() == len(trial):
            e2 = [sum(s_[n1 + bb] * K1[bb][j] for bb in range(n2)) % PR for j in range(nA)]
            imgs.append(img); pairs.append((vec_to_poly(e1, As), vec_to_poly(e2, As)))
    print(f"   ker dPhi / TV_Z: {len(pairs)} directions lambda E1^a - E2^a", flush=True)
    use = common if len(common) == len(cok) else cok
    import os
    lim = int(os.environ.get('CI_MAXCOK', '0'))
    if lim and len(use) > lim:
        rngc = random.Random(seed + 9)
        if os.environ.get('CI_COKSEL') == 'y1':
            # prefer cokernel vectors supported on monomials with a high power of y_1 (the quadric direction)
            y1 = X.nv - len(X.degs) if hasattr(X, 'degs') else None
            score = lambda v: max((Ps[j][y1] for j in range(nP) if v[j]), default=0)
            idx = sorted(range(len(use)), key=lambda i: -score(use[i]))[:lim]
        else:
            idx = sorted(rngc.sample(range(len(use)), lim))
        use = [use[i] for i in idx]
        print(f"   using {lim} of the {len(cok)} cokernel basis vectors", flush=True)
    if not use:
        print("   cokernel 0: dPhi has full rank h^(k+1,k-1), the Hodge locus is typical", flush=True)
        return X, pairs, {}
    one = {tuple([0] * X.nv): 1}
    def II(lam, P, va, vb):
        E = pmul(P, pmul(va, vb))
        return (X.P1.theta1(E) + lam * X.P2.theta1(E)) % PR
    results = {}
    prods = {}
    for a in range(len(pairs)):
        for bb in range(a, len(pairs)):
            E1a, E2a = pairs[a]; E1b, E2b = pairs[bb]
            # v_a v_b = l^2 E1a E1b - l (E1a E2b + E2a E1b) + E2a E2b
            prods[(a, bb)] = (pmul(E1a, E1b), padd(pmul(E1a, E2b), pmul(E2a, E1b)), pmul(E2a, E2b))
    for ip, pv in enumerate(use):
        Pp = vec_to_poly(pv, Ps)
        for (a, bb), (Q2, Q1, Q0) in prods.items():
            t = {}
            for nm, Qx in (("2", Q2), ("1", Q1), ("0", Q0)):
                PQ = pmul(Pp, Qx)
                t[nm] = (X.P1.theta1(PQ), X.P2.theta1(PQ))
            # II = theta^(1)(P v^2) + l theta^(2)(P v^2),  P v^2 = l^2 PQ2 - l PQ1 + PQ0
            c0 = t["0"][0]
            c1 = (-t["1"][0] + t["0"][1]) % PR
            c2 = (t["2"][0] - t["1"][1]) % PR
            c3 = t["2"][1]
            results[(ip, a, bb)] = [c0, c1, c2, c3]
    for key, co in results.items():
        print(f"   P{key[0]} (a,b)=({key[1]},{key[2]}): II = {sgn(co[0])} + {sgn(co[1])} l + {sgn(co[2])} l^2 + {sgn(co[3])} l^3", flush=True)
    # root structure: c0 = 0 and the common other root
    roots = set()
    for co in results.values():
        if any(co):
            if co[0] or co[3]: roots.add(('not of the form l(l-l0)Q', tuple(co)))
            elif co[2]: roots.add(sgn((-co[1]) * pow(co[2], PR - 2, PR) % PR))
    print(f"   II(lambda) = lambda (lambda - l0) Q with l0 in {roots}", flush=True)
    # invariance check at a random lambda: move E's by TV_Z
    rng = random.Random(seed + 5)
    l0 = rng.randrange(2, PR)
    Pp = vec_to_poly(use[0], Ps)
    def val(e1, e2):
        v = padd(pmul({tuple([0] * X.nv): l0}, e1), e2, -1)
        return II(l0, Pp, v, v)
    base = val(*pairs[0])
    c1 = [rng.randrange(PR) for _ in KZ]; c2 = [rng.randrange(PR) for _ in KZ]
    u1 = vec_to_poly([sum(cc * v[j] for cc, v in zip(c1, KZ)) % PR for j in range(nA)], As)
    u2 = vec_to_poly([sum(cc * v[j] for cc, v in zip(c2, KZ)) % PR for j in range(nA)], As)
    pert = val(padd(pairs[0][0], u1), padd(pairs[0][1], u2))
    print(f"   invariance under TV_Z: {base == pert}  ({time.time() - t0:.0f}s)", flush=True)
    return X, pairs, results

if __name__ == "__main__":
    degs = [int(t) for t in sys.argv[1].split(",")]
    k, c, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    run(degs, k, c, seed)
