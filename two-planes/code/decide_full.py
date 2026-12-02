"""Second-order decision on the FULL cokernel of dPhi_lambda (I(Pi1)∩I(Pi2) part + the extra directions), per lambda.
usage: python3 decide_full.py n d1,.. name lam1,lam2,...  (lambda as residues mod p; 'g' = three random values)"""
import sys, random
sys.path.insert(0, '.')
from second_full import *
from twoplanes_gr import TwoPlanes
from scan_gr import orbits
from quadzero import no_common_zero

def forms(S, lam, comp, Ps):
    e = len(comp); vals = {}
    for i in range(e): vals[(i, i)] = S.II_full(lam, comp[i], Ps)
    for i in range(e):
        for j in range(i + 1, e):
            s = [(a + b) % PR for a, b in zip(comp[i], comp[j])]
            v = S.II_full(lam, s, Ps)
            vals[(i, j)] = [(x - vals[(i, i)][t] - vals[(j, j)][t]) % PR for t, x in enumerate(v)]
    Qs = []
    for t in range(len(Ps)):
        q = {}
        for (i, j), vv in vals.items():
            if vv[t]:
                m = [0] * e; m[i] += 1; m[j] += 1; q[tuple(m)] = vv[t]
        if q: Qs.append(q)
    return Qs

def run(n, degs, name, lams, seed=1):
    k = (2*(n-2) - len(degs))//2
    T = TwoPlanes(n, degs, orbits(n, k)[name], seed)
    S = SecondFull(T)
    Ps0 = S.cokernel_P()
    for lam in lams:
        comp, K0 = S.excess_basis(lam)
        ext = S.coker_extra(lam)
        Ps = Ps0 + ext
        e = len(comp)
        if e == 0:
            print(f"  lambda={lam}: excess 0", flush=True); continue
        Qs = forms(S, lam, comp, Ps)
        ok, d = no_common_zero(Qs, e, e + 4)
        lam_s = lam if lam < PR // 2 else lam - PR
        print(f"Gr(2,{n})∩{tuple(degs)} {name} lambda={lam_s}: excess {e}, coker {len(Ps0)}+{len(ext)};"
              f" quotient dims {d} -> no nonzero zero: {ok}", flush=True)

if __name__ == "__main__":
    n = int(sys.argv[1]); degs = [int(t) for t in sys.argv[2].split(",")]
    name = sys.argv[3]
    lams = []
    for t in sys.argv[4].split(","):
        if t == 'g': lams += [random.Random(9).randrange(2, PR) for _ in range(1)] + [5, 11]
        else: lams.append(int(t) % PR)
    run(n, degs, name, lams)
