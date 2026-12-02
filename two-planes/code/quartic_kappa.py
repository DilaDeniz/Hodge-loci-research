"""kappa_P for the canonical cokernel basis P in I(Pi1 u Pi2)_2, with E normalised by phi_1(x4^2 E1) = 1."""
import sys
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from obstr_d import *

def kappas(seed, M):
    X = TwoPlanesD(4, 2, seed, M)
    Ps, As, M1, M2 = X.dphi_matrices()
    K1, K2 = kernel(M1), kernel(M2)
    n1, n2 = len(K2), len(K1); nA = len(As)
    C = nmod_mat(M1.nrows(), n1 + n2, PR)
    MK2 = [matvec(M1, v) for v in K2]; MK1 = [matvec(M2, v) for v in K1]
    for i in range(M1.nrows()):
        for a in range(n1): C[i, a] = MK2[a][i]
        for b in range(n2): C[i, n1 + b] = (-MK1[b][i]) % PR
    for s_ in kernel(C):
        e1 = [sum(s_[a] * K2[a][j] for a in range(n1)) % PR for j in range(nA)]
        if any(matvec(M1, e1)):
            e2 = [sum(s_[n1 + b] * K1[b][j] for b in range(n2)) % PR for j in range(nA)]; break
    E1, E2 = vec_to_poly(e1, As), vec_to_poly(e2, As)
    x = lambda *idx: tuple(sum(1 for t in idx if t == v) for v in range(6))
    norm = X.P1.phi(pmul({x(4, 4): 1}, E1))
    assert norm
    inv = pow(norm, PR - 2, PR)
    E1 = {m: v * inv % PR for m, v in E1.items()}; E2 = {m: v * inv % PR for m, v in E2.items()}
    out = {}
    names = [(5, 0), (5, 1), (5, 2), (5, 3), (5, 4), (5, 5), (0, 2), (0, 3), (1, 2), (1, 3)]
    for (i, j) in names:
        Pp = {x(i, j): 1}
        a = X.P1.theta1(pmul(Pp, pmul(E1, E1))); b2 = X.P2.theta1(pmul(Pp, pmul(E1, E2)))
        out[f"x{i}x{j}"] = (a - 2 * b2) % PR
    return out

if __name__ == "__main__":
    seed = 21
    base = {(0, 2): 0, (0, 3): 0, (1, 2): 0, (1, 3): 0}
    tests = {"E02": {**base, (0, 2): 1}, "2E02": {**base, (0, 2): 2}, "E03": {**base, (0, 3): 1},
             "E02+E03": {**base, (0, 2): 1, (0, 3): 1}, "E13": {**base, (1, 3): 1}, "I": {**base, (0, 2): 1, (1, 3): 1}}
    for name, M in tests.items():
        k = kappas(seed, M)
        print(name, {a: (v if v < PR // 2 else v - PR) for a, v in k.items() if v}, flush=True)
