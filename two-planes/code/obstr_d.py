"""Second-order obstruction II(lambda) for two k-planes meeting in a point on a degree-d hypersurface (exact mod p).
usage: python3 obstr_d.py d k seed [nlam]
Prints rank dPhi_lambda, codim TV_Z, the cokernel, and II(lambda) = f l^3 + (a-2b2) l^2 + (c-2b1) l + e for each cokernel P,
checks invariance under TV_Z, and the ratio II / (lambda(lambda - lambda0) det M_p)."""
import sys, random, time
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from twoplanes_d import *

def vec_to_poly(v, mons_):
    return {m: int(c) % PR for m, c in zip(mons_, v) if int(c) % PR}

def kernel(M):
    X, nul = M.nullspace()
    return [[int(X[i, j]) for i in range(M.ncols())] for j in range(nul)]

def left_kernel(M):
    return kernel(M.transpose())

def matvec(M, v):
    return [sum(int(M[i, j]) * v[j] for j in range(M.ncols())) % PR for i in range(M.nrows())]

def run(d, k, seed, verbose=True, M_override=None, c=None):
    t0 = time.time()
    X = TwoPlanesD(d, k, seed, M_override, c)
    Ps, As, M1, M2 = X.dphi_matrices()
    K1, K2 = kernel(M1), kernel(M2)          # T V_1, T V_2
    nA = len(As)
    # T V_Z
    stack = nmod_mat(M1.nrows() * 2, nA, PR)
    for i in range(M1.nrows()):
        for j in range(nA):
            stack[i, j] = M1[i, j]; stack[M1.nrows() + i, j] = M2[i, j]
    KZ = kernel(stack)
    codimZ = nA - len(KZ)
    lam = 7
    Ml = nmod_mat(M1.nrows(), nA, PR)
    for i in range(M1.nrows()):
        for j in range(nA): Ml[i, j] = (int(M1[i, j]) + lam * int(M2[i, j])) % PR
    rk = Ml.rank()
    cok = left_kernel(Ml)
    # common left kernel
    st2 = nmod_mat(nA * 2, M1.nrows(), PR)
    for i in range(M1.nrows()):
        for j in range(nA):
            st2[j, i] = M1[i, j]; st2[nA + j, i] = M2[i, j]
    common = kernel(st2)
    if verbose:
        print(f"d={d} k={k} c={X.c} seed={seed}: rank M1={M1.rank()} M2={M2.rank()}  codim TV_Z={codimZ}  rank dPhi_lam={rk}  "
              f"dim coker={len(cok)} (common {len(common)})  M_p={X.Mp}", flush=True)
    # E1 in TV_2, E2 in TV_1 with M1 E1 = M2 E2
    n1, n2 = len(K2), len(K1)
    C = nmod_mat(M1.nrows(), n1 + n2, PR)
    MK2 = [matvec(M1, v) for v in K2]
    MK1 = [matvec(M2, v) for v in K1]
    for i in range(M1.nrows()):
        for a in range(n1): C[i, a] = MK2[a][i]
        for b in range(n2): C[i, n1 + b] = (-MK1[b][i]) % PR
    sols = kernel(C)
    E1 = E2 = None
    for s_ in sols:
        e1 = [sum(s_[a] * K2[a][j] for a in range(n1)) % PR for j in range(nA)]
        if any(matvec(M1, e1)):
            e2 = [sum(s_[n1 + b] * K1[b][j] for b in range(n2)) % PR for j in range(nA)]
            E1, E2 = e1, e2; break
    assert E1 is not None
    # dimension of the lambda-family mod TV_Z
    imgs = [matvec(M1, [sum(s_[a] * K2[a][j] for a in range(n1)) % PR for j in range(nA)]) for s_ in sols]
    fam = nmod_mat(len(imgs), M1.nrows(), [x for r in imgs for x in r], PR).rank() if imgs else 0
    P1p, P2p = X.P1, X.P2
    E1p, E2p = vec_to_poly(E1, As), vec_to_poly(E2, As)
    res = []
    rng = random.Random(seed + 99)
    for pv in cok:
        Pp = vec_to_poly(pv, Ps)
        def th(pl, a, b): return pl.theta1(pmul(Pp, pmul(a, b)))
        a = th(P1p, E1p, E1p); b1 = th(P1p, E1p, E2p); e = th(P1p, E2p, E2p)
        f_ = th(P2p, E1p, E1p); b2 = th(P2p, E1p, E2p); c = th(P2p, E2p, E2p)
        coeffs = (f_, (a - 2 * b2) % PR, (c - 2 * b1) % PR, e)
        res.append(coeffs)
    if verbose:
        print(f"   lambda-family mod TV_Z: dim {fam};  II(lambda) = [l^3, l^2, l, 1] coefficients per cokernel P:", flush=True)
        for r in res: print("     ", r)
    # invariance check: E_i -> E_i + u_i, u_i in TV_Z, at a random lambda
    l0 = rng.randrange(2, PR)
    def II_at(l, e1, e2):
        E = padd(pmul({tuple([0]*X.nvar): l}, e1), e2, -1)
        out = []
        for pv in cok[:3]:
            Pp = vec_to_poly(pv, Ps)
            out.append((P1p.theta1(pmul(Pp, pmul(E, E))) + l * P2p.theta1(pmul(Pp, pmul(E, E)))) % PR)
        return out
    base = II_at(l0, E1p, E2p)
    c1 = [rng.randrange(PR) for _ in KZ]; c2 = [rng.randrange(PR) for _ in KZ]
    u1 = vec_to_poly([sum(c * v[j] for c, v in zip(c1, KZ)) % PR for j in range(nA)], As)
    u2 = vec_to_poly([sum(c * v[j] for c, v in zip(c2, KZ)) % PR for j in range(nA)], As)
    pert = II_at(l0, padd(E1p, u1), padd(E2p, u2))
    if verbose:
        print(f"   invariance under TV_Z at lambda={l0}: {base == pert}  ({time.time()-t0:.0f}s)", flush=True)
    return X, res

if __name__ == "__main__":
    d, k, seed = map(int, sys.argv[1:4])
    c = int(sys.argv[4]) if len(sys.argv) > 4 else None
    run(d, k, seed, c=c)
