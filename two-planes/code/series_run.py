"""Compute and cache Taylor coefficients of the pole-4 (on S_4) and pole-5 (on S_7) period functionals of Π1, Π2
along X_eps = F + eps*g.   usage: python3 series_run.py SEED M [generic|split]"""
import numpy as np, sys, time
from second_order import CYC, random_g, FERMAT
from fermat_series import series_functionals

seed, M = int(sys.argv[1]), int(sys.argv[2])
mode = sys.argv[3] if len(sys.argv) > 3 else "generic"
rng = np.random.default_rng(seed)
if mode == "split":     # g in (l_e l'_e') with linear factors in x0..x5 only: X_eps stays split F6(x0..x5) + G(x6,x7)
    from second_order import L1, L2, SPoly, Basis
    from fermat_series import code
    g = None
    for e in range(3):
        for e2 in range(3):
            c = (rng.integers(-3, 4, 6) + 1j * rng.integers(-3, 4, 6)).astype(complex)
            lin6 = SPoly(1, code([[int(i == j) for j in range(8)] for i in range(6)]), c)
            t = (L1[e] * L2[e2]) * lin6
            g = t if g is None else g + t
else:
    g = random_g(rng)
print(f"seed {seed}: g has {len(g.codes)} monomials", flush=True)
t = time.time()
phis = series_functionals(CYC, g, 4, 4, M, verbose=True)
print(f"pole-4 done {time.time()-t:.1f}s", flush=True)
psis = series_functionals(CYC, g, 5, 7, M, verbose=True)
print(f"pole-5 done {time.time()-t:.1f}s", flush=True)
np.savez(f"series_{mode}_s{seed}_M{M}.npz", phis=phis, psis=psis, gcodes=g.codes, gcoefs=g.coefs)
