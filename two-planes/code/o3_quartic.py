"""Third-order obstruction for quartic fourfolds at points of {M_p = 0}, where the second-order obstruction vanishes.
Arc g = eps A1 + eps^2 A2 + ...,  A1 = lam E1 - E2 (+ u, u in TV_Z).  Order r:  k phi_delta(P A_r) = sum_{m>=2} (-1)^m binom(k+m-1,m) theta_{m-1}(P [g^m]_r).
o3(P) for P in the cokernel I(Pi1 u Pi2)_2.   usage: python3 o3_quartic.py seed lam [Mzero=1]"""
import sys, random
from math import comb
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from obstr_d import *

def setup(seed, Mzero=True):
    M = {(0, 2): 0, (0, 3): 0, (1, 2): 0, (1, 3): 0} if Mzero else None
    X = TwoPlanesD(4, 2, seed, M)
    Ps, As, M1, M2 = X.dphi_matrices()
    K1, K2 = kernel(M1), kernel(M2)
    nA = len(As); n1, n2 = len(K2), len(K1)
    C = nmod_mat(M1.nrows(), n1 + n2, PR)
    MK2 = [matvec(M1, v) for v in K2]; MK1 = [matvec(M2, v) for v in K1]
    for i in range(M1.nrows()):
        for a in range(n1): C[i, a] = MK2[a][i]
        for b in range(n2): C[i, n1 + b] = (-MK1[b][i]) % PR
    for s_ in kernel(C):
        e1 = [sum(s_[a] * K2[a][j] for a in range(n1)) % PR for j in range(nA)]
        if any(matvec(M1, e1)):
            e2 = [sum(s_[n1 + b] * K1[b][j] for b in range(n2)) % PR for j in range(nA)]; break
    st = nmod_mat(2 * M1.nrows(), nA, PR)
    for i in range(M1.nrows()):
        for j in range(nA): st[i, j] = M1[i, j]; st[M1.nrows() + i, j] = M2[i, j]
    KZ = kernel(st)
    return X, Ps, As, M1, M2, vec_to_poly(e1, As), vec_to_poly(e2, As), KZ

def thd(X, L, G, lam):
    return (X.P1.theta(L, G) + lam * X.P2.theta(L, G)) % PR

def o3(X, Ps, As, M1, M2, A1, lam, k=2):
    nA = len(As)
    Ml = nmod_mat(M1.nrows(), nA, PR)
    for i in range(M1.nrows()):
        for j in range(nA): Ml[i, j] = (int(M1[i, j]) + lam * int(M2[i, j])) % PR
    invk = pow(k, PR - 2, PR)
    A1sq = pmul(A1, A1)
    rhs2 = [comb(k + 1, 2) * thd(X, 1, pmul({m: 1}, A1sq), lam) * invk % PR for m in Ps]
    a2 = solve_rect(Ml, nmod_mat(len(Ps), 1, rhs2, PR))   # raises if not solvable
    A2 = vec_to_poly([int(a2[j, 0]) for j in range(nA)], As)
    A1A2 = pmul(A1, A2); A1cube = pmul(A1sq, A1)
    x = lambda *idx: tuple(sum(1 for t in idx if t == v) for v in range(6))
    names = [(5, 0), (5, 1), (5, 2), (5, 3), (5, 4), (5, 5), (0, 2), (0, 3), (1, 2), (1, 3)]
    out = {}
    for (i, j) in names:
        P = {x(i, j): 1}
        val = (comb(k + 1, 2) * thd(X, 1, pmul(P, pmul({x(): 2}, A1A2)), lam)
               - comb(k + 2, 3) * thd(X, 2, pmul(P, A1cube), lam)) % PR
        out[f"x{i}x{j}"] = val
    return out

if __name__ == "__main__":
    seed = int(sys.argv[1]); lam = int(sys.argv[2]) % PR
    Mzero = (sys.argv[3] != "0") if len(sys.argv) > 3 else True
    X, Ps, As, M1, M2, E1, E2, KZ = setup(seed, Mzero)
    A1 = padd(pmul({tuple([0] * 6): lam}, E1), E2, -1)
    r = o3(X, Ps, As, M1, M2, A1, lam)
    print(f"seed {seed} lam {lam if lam < PR//2 else lam - PR} M_p={X.Mp}:  o3 =", {a: (v if v < PR//2 else v - PR) for a, v in r.items()}, flush=True)
    rng = random.Random(seed)
    for t in range(2):
        cf = [rng.randrange(PR) for _ in KZ]
        u = vec_to_poly([sum(c * v[j] for c, v in zip(cf, KZ)) % PR for j in range(len(As))], As)
        r2 = o3(X, Ps, As, M1, M2, padd(A1, u), lam)
        print(f"   with A1 + u (u in TV_Z):", {a: (v if v < PR//2 else v - PR) for a, v in r2.items()}, flush=True)
