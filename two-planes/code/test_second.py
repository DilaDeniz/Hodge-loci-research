import sys, random
sys.path.insert(0, '.')
from second_gr import *
from scan_gr import orbits

def run(n, degs, name, seed=1, lams=(2, 3, 5)):
    k = (2*(n-2) - len(degs))//2
    T = TwoPlanes(n, degs, orbits(n, k)[name], seed)
    S = Second(T)
    Ps = S.cokernel_P(10)
    print(f"Gr(2,{n})∩{tuple(degs)} {name}: #coker samples {len(Ps)}")
    # (2) psi_j(P E v) = 0 for E, v in T V_j, P in I(Pi_j) (we use P in I1∩I2)
    for j, M in ((0, S.M1), (1, S.M2)):
        K = left_null(M)
        rng = random.Random(7)
        c1 = [rng.randrange(PR) for _ in K]; c2 = [rng.randrange(PR) for _ in K]
        E = [sum(c1[t] * K[t][i] for t in range(len(K))) % PR for i in range(len(S.BA))]
        v = [sum(c2[t] * K[t][i] for t in range(len(K))) % PR for i in range(len(S.BA))]
        Ep, vp = vec_to_poly(S.BA, E), vec_to_poly(S.BA, v)
        vals = [S.psis[j].psi(P, [Ep, vp], check=True) for P in Ps[:8]]
        print(f"  check psi_{j+1}(P E v)=0 for E,v in TV_{j+1}: {all(x == 0 for x in vals)}  {vals[:4]}")
    for lam in lams:
        comp, K0 = S.excess_basis(lam)
        print(f"  lambda={lam}: excess dim {len(comp)}")
        if not comp: continue
        # II on random combinations; well-definedness: add random element of K0 (T V_Z)
        rng = random.Random(11)
        cs = [rng.randrange(PR) for _ in comp]
        A = [sum(c * w[i] for c, w in zip(cs, comp)) % PR for i in range(len(S.BA))]
        c0 = [rng.randrange(PR) for _ in K0]
        t0 = [sum(c * w[i] for c, w in zip(c0, K0)) % PR for i in range(len(S.BA))]
        A2 = [(a + t) % PR for a, t in zip(A, t0)]
        v1 = S.II(lam, A, Ps[:12]); v2 = S.II(lam, A2, Ps[:12])
        print(f"    II(A) nonzero: {any(v1)};  II(A + T) == II(A): {v1 == v2}")

if __name__ == "__main__":
    n = int(sys.argv[1]); degs = [int(t) for t in sys.argv[2].split(",")]
    for nm in sys.argv[3:]:
        run(n, degs, nm)
