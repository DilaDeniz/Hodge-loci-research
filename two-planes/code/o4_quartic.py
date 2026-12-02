"""Fourth-order obstruction for quartic fourfolds at a point of {M_p = 0}.
A1 = lam E1 - E2 + u, with u in TV_Z chosen so that the third-order obstruction vanishes (it is affine in u);
then A2, A3 solve orders 2, 3, and o4(P) for P in the cokernel.  Dependence on the free choices is tested.
usage: python3 o4_quartic.py seed lam"""
import sys, random
from math import comb
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from o3_quartic import *

x = lambda *idx: tuple(sum(1 for t in idx if t == v) for v in range(6))
NAMES = [(5, 0), (5, 1), (5, 2), (5, 3), (5, 4), (5, 5), (0, 2), (0, 3), (1, 2), (1, 3)]
ADJ = ['x0x2', 'x0x3', 'x1x2', 'x1x3']

def Mlam(M1, M2, lam):
    Ml = nmod_mat(M1.nrows(), M1.ncols(), PR)
    for i in range(M1.nrows()):
        for j in range(M1.ncols()): Ml[i, j] = (int(M1[i, j]) + lam * int(M2[i, j])) % PR
    return Ml

def solve_order(X, Ps, As, Ml, rhs_fun, lam, k=2):
    invk = pow(k, PR - 2, PR)
    rhs = [rhs_fun({m: 1}) * invk % PR for m in Ps]
    a = solve_rect(Ml, nmod_mat(len(Ps), 1, rhs, PR))
    return vec_to_poly([int(a[j, 0]) for j in range(len(As))], As)

def run(seed, lam, trials=2, useed=0):
    X, Ps, As, M1, M2, E1, E2, KZ = setup(seed, True)
    Ml = Mlam(M1, M2, lam)
    one = tuple([0] * 6)
    E = padd(pmul({one: lam}, E1), E2, -1)
    rng = random.Random(seed + 7 + 1000 * useed)
    # solve for u killing the adj part of o3
    base = o3(X, Ps, As, M1, M2, E, lam)
    us, cols = [], []
    for t in range(8):
        cf = [rng.randrange(PR) for _ in KZ]
        u = vec_to_poly([sum(c * v[j] for c, v in zip(cf, KZ)) % PR for j in range(len(As))], As)
        r = o3(X, Ps, As, M1, M2, padd(E, u), lam)
        us.append(u); cols.append([(r[a] - base[a]) % PR for a in ADJ])
    A = nmod_mat(4, len(us), [cols[j][i] for i in range(4) for j in range(len(us))], PR)
    b = nmod_mat(4, 1, [(-base[a]) % PR for a in ADJ], PR)
    sol = solve_rect(A, b)
    u = {}
    for j in range(len(us)):
        c = int(sol[j, 0])
        if c: u = padd(u, pmul({one: c}, us[j]))
    A1 = padd(E, u)
    chk = o3(X, Ps, As, M1, M2, A1, lam)
    print(f"seed {seed} lam {lam if lam < PR//2 else lam-PR}: rank of u -> adj(o3) = {A.rank()}; o3 after choosing u is zero: {not any(chk.values())}", flush=True)
    th = lambda L, G: thd(X, L, G, lam)
    A1sq = pmul(A1, A1)
    A2 = solve_order(X, Ps, As, Ml, lambda P: comb(3, 2) * th(1, pmul(P, A1sq)), lam)
    def o4_for(A2, A3):
        A1A3 = pmul(A1, A3); A2sq = pmul(A2, A2); A1sqA2 = pmul(A1sq, A2); A1q = pmul(A1sq, A1sq)
        g2 = padd(pmul({one: 2}, A1A3), A2sq)
        out = {}
        for (i, j) in NAMES:
            P = {x(i, j): 1}
            v = (3 * th(1, pmul(P, g2)) - 4 * th(2, pmul(P, pmul({one: 3}, A1sqA2))) + 5 * th(3, pmul(P, A1q))) % PR
            out[f"x{i}x{j}"] = v
        return out
    def A3_for(A2):
        return solve_order(X, Ps, As, Ml, lambda P: (comb(3, 2) * th(1, pmul(P, pmul({one: 2}, pmul(A1, A2))))
                                                       - comb(4, 3) * th(2, pmul(P, pmul(A1sq, A1)))) % PR, lam)
    A3 = A3_for(A2)
    r = o4_for(A2, A3)
    show = lambda r: {a: (v if v < PR//2 else v - PR) for a, v in r.items()}
    print("   o4 =", show(r), flush=True)
    for t in range(trials):
        cf = [rng.randrange(PR) for _ in KZ]
        v = vec_to_poly([sum(c * w[j] for c, w in zip(cf, KZ)) % PR for j in range(len(As))], As)
        A2b = padd(padd(A2, v), pmul({one: rng.randrange(PR)}, E))
        A3b = A3_for(A2b)
        cf = [rng.randrange(PR) for _ in KZ]
        w = vec_to_poly([sum(c * z[j] for c, z in zip(cf, KZ)) % PR for j in range(len(As))], As)
        A3b = padd(padd(A3b, w), pmul({one: rng.randrange(PR)}, E))
        print("   o4 with other A2, A3:", show(o4_for(A2b, A3b)), flush=True)

if __name__ == "__main__":
    seed = int(sys.argv[1]); lam = sys.argv[2]
    num, den = (lam.split("/") + ["1"])[:2]
    lamp = int(num) * pow(int(den), PR - 2, PR) % PR
    useed = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    run(seed, lamp, trials=1, useed=useed)
