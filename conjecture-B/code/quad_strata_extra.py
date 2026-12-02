# Exact general-position incidence count (as quad_strata.py) for the remaining exceptional cases (d,m)=(8,2),(9,2).
from quad_strata import run
for (m, d) in [(2, 8), (2, 9)]:
    c_quad, c_e, res, out = run(m, d)
    gen = [x for x in out if x[0] == m + 2 and x[1] == m + 2][0][2]
    fake = [x for x in out if x[0] < m + 2]
    worst = min(fake, key=lambda t: t[2])
    print(f"d={d} m={m}: c_quad={c_quad}  genuine count={gen}  min fake bound={worst[2]} at (k={worst[0]},kappa={worst[1]})  -> {'fake strata too small' if worst[2] > c_quad else 'NOT separated'}")
    print("     strata with kappa=m+2 (k, bound):", sorted((k, b) for (k, kap, b) in out if kap == m + 2))
