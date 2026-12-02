"""lambda-structure of the second-order obstruction at a general X in V_Z (exact mod p).

E_1 in T V_2, E_2 in T V_1 with M_1 E_1 = M_2 E_2 (lambda-independent); A_lambda = lambda E_1 - E_2 spans the excess
for lambda != lambda_c, and (paper, Lemma lambda-structure) II(lambda) = lambda (lambda U + V), U = a - 2 b_2,
V = c - 2 b_1.  We report:
  * the first-order exceptional value lambda_c = -kappa (if any) in the normalisation of the computed functionals;
  * the values lambda != 0 where lambda U + V has a nonzero zero (second-order exceptional set);
  * for codimension-one pairs, lambda_c is the quadric class lambda = 1: rescaling phi_2 so that lambda_c = 1
    calibrates the normalisation, and the second-order exceptional set is then compared with {1}.
usage: python3 lamstruct_gr.py n d1,..,dr name ..."""
import sys
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from grci import *
from twoplanes_gr import TwoPlanes
from linkage_gr import Linkage, exceptional_lambdas
from second_gr import Second
from scan_gr import orbits
from sym_gr import pairs_E, UV, exceptional_second, show


def run(n, degs, name, seed=1, nsamp=None):
    k = (2 * (n - 2) - len(degs)) // 2
    T = TwoPlanes(n, degs, orbits(n, k)[name], seed)
    cz, r1, r2, ex = T.excess()
    BA, BP, (M1, M2) = T.Mmats()
    rg, exc = exceptional_lambdas(M1, M2)
    Lk = Linkage(T); th, N = Lk.thetas()
    kappa = Lk.proportional(th) if th and th[0] else None
    lamc = (-kappa) % PR if kappa else None
    S = Second(T)
    Ps = S.cokernel_P(nsamp)
    pairs = pairs_E(S)
    e = len(pairs)
    print(f"Gr(2,{n})∩{tuple(degs)} {name}: excess {cz - rg} (pairs found {e}), first-order lambda_c "
          f"{show(lamc)}", flush=True)
    if not e: return
    uvd, ok = UV(S, pairs, Ps)
    if e >= 2:
        from quadzero import exceptional
        t0, data = exceptional(uvd, e, len(Ps))
        if t0 is None:
            print(f"  checks: {ok};  e={e}: {data}", flush=True); return
        bad = [l for l, v in data.items() if not v[0]]
        print(f"  checks psi_1(P E2^2)=psi_2(P E1^2)=0: {ok};  e={e}: Artinian in degree {t0} for generic lambda;"
              f" lambda U + V has a common zero only for lambda in {[show(l) for l in bad]}"
              + (f";  calibrated (lambda_c -> 1): {[show(l * pow(lamc, PR - 2, PR) % PR) for l in bad]}" if lamc else ""),
              flush=True)
        return
    kind, data = exceptional_second(uvd, e, len(Ps))
    if kind == 'e2':
        ex2 = {l: v for l, v in data.items() if not v[0]}
        print(f"  checks psi_1(P E2^2)=psi_2(P E1^2)=0: {ok};  lambda U + V has a nonzero zero only for lambda in"
              f" {[show(l) for l in ex2]}  (rank drops without zeros at {[show(l) for l in data if data[l][0]]})",
              flush=True)
        if lamc:
            print(f"  calibrated (lambda_c -> 1): second-order exceptional set = "
                  f"{[show(l * pow(lamc, PR - 2, PR) % PR) for l in ex2]}", flush=True)
    else:
        if data is None and kind == 'U=V=0':
            print(f"  checks: {ok};  e=1: U = V = 0 on (I(Pi1) ∩ I(Pi2))_(k-1,b): II(lambda) vanishes there for every"
                  f" lambda (the extra cokernel directions decide: exc_full.py)", flush=True)
        elif data is None:
            print(f"  checks: {ok};  e=1: U = 0, V != 0: II(lambda) = lambda V != 0 for every lambda != 0", flush=True)
        else:
            cal = data * pow(lamc, PR - 2, PR) % PR if lamc else None
            print(f"  checks: {ok};  e=1: II(lambda) = lambda (lambda - {show(data)}) U;  equals first-order"
                  f" lambda_c: {data == lamc};  calibrated root {show(cal)}", flush=True)


if __name__ == "__main__":
    n = int(sys.argv[1]); degs = [int(t) for t in sys.argv[2].split(",")]
    for nm in sys.argv[3:]:
        run(n, degs, nm)
