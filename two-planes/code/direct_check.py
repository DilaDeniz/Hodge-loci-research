"""Direct (non-contour) check at a real point X_eps: ranks, T V_Z ⊂ ker dΦ, and II with SVD-normalised A."""
import numpy as np
from second_order import analyse_point, ideal_two_planes_deg3, FERMAT, SPoly
dat = np.load("series_generic_s0_M5.npz")
g = SPoly(3, dat["gcodes"], dat["gcoefs"])
I3 = ideal_two_planes_deg3()
at = lambda arr, e: sum(e ** k * arr[k] for k in range(arr.shape[0]))
for eps in [0.0, 0.002, 0.004, 0.008]:
    print(f"--- eps = {eps}")
    for lam in [1, -1, 2]:
        ph, ps = at(dat["phis"], eps), at(dat["psis"], eps)
        analyse_point(ph[0], ph[1], ps[0], ps[1], FERMAT + g.scale(eps), lam, I3)
