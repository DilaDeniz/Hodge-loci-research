import sys, random
sys.path.insert(0, '.')
from second_full import *
from twoplanes_gr import TwoPlanes
from scan_gr import orbits

def run(n, degs, name, lam=7, seed=1):
    k = (2*(n-2) - len(degs))//2
    T = TwoPlanes(n, degs, orbits(n, k)[name], seed)
    S = SecondFull(T)
    Ps = S.cokernel_P()
    ext = S.coker_extra(lam)
    comp, K0 = S.excess_basis(lam)
    print(f"Gr(2,{n})∩{tuple(degs)} {name}: I∩I directions {len(Ps)}, extra coker {len(ext)}, excess {len(comp)}")
    rng = random.Random(4)
    cs = [rng.randrange(PR) for _ in comp]
    A = [sum(c * w[i] for c, w in zip(cs, comp)) % PR for i in range(len(S.BA))]
    # (a) full psi agrees with the I(Pi)-formula on I∩I directions
    v_old = S.II(lam, A, Ps[:6]); v_new = S.II_full(lam, A, Ps[:6])
    print("  psi_full == psi on I∩I:", v_old == v_new)
    # (b) well-definedness with the extra directions
    c0 = [rng.randrange(PR) for _ in K0]
    t0 = [sum(c * w[i] for c, w in zip(c0, K0)) % PR for i in range(len(S.BA))]
    A2 = [(a + t) % PR for a, t in zip(A, t0)]
    w1 = S.II_full(lam, A, ext); w2 = S.II_full(lam, A2, ext)
    print("  extra directions: II(A) =", w1[:4], " II(A+T) == II(A):", w1 == w2)

if __name__ == "__main__":
    n = int(sys.argv[1]); degs = [int(t) for t in sys.argv[2].split(",")]
    for nm in sys.argv[3:]:
        run(n, degs, nm)
