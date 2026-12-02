"""Calibrate the residue functional against the explicit Fermat period formula (cubic sixfold, k=3).
For several linear cycles P(a) of the Fermat cubic, ratio period/residue must be ONE universal constant."""
import numpy as np, itertools
from ag_locus import AG, Poly, lin
from hodge_locus import Fermat

n, d = 6, 3; N = n + 2; k = n // 2
F = Fermat(n, d); z = F.z
ag = AG(N, F.sigma)
roots = [z ** (1 + 2*a) for a in range(d)]          # alpha with alpha^3 = -1

def cycle_presentation(a):
    gs, hs = [], []
    for e in range(k + 1):
        al = roots[a[e]]
        g = lin(N, [0]*(2*e) + [1, -al] + [0]*(N-2*e-2))
        others = [r for r in roots if abs(r - al) > 1e-9]
        h = Poly.mul(lin(N, [0]*(2*e) + [1, -others[0]] + [0]*(N-2*e-2)),
                     lin(N, [0]*(2*e) + [1, -others[1]] + [0]*(N-2*e-2)))
        gs.append(g); hs.append(h)
    return gs, hs

mm, idx = ag.B(F.sigma)
ratios = {}
for a in [(0,0,0,0), (1,1,1,0), (2,0,1,0), (0,2,2,1), (1,0,0,2)]:
    gs, hs = cycle_presentation(a)
    phi = ag.functional(gs, hs)
    # compare on all monomials with nonzero period
    rs = []
    for beta in F.R_basis(F.sigma):
        p = F.period(a, beta)
        if abs(p) > 1e-12:
            rs.append(p / phi[idx[beta]])
    rs = np.array(rs)
    ratios[a] = rs
    print(a, "period/residue ratio: mean", np.round(rs.mean(), 6), " spread", float(np.abs(rs - rs.mean()).max()))
