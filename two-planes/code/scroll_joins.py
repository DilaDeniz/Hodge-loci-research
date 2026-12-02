"""Joins of the scroll S_m with a point of a binary form (cones): Z = cone over S_m with vertex a point, inside a
hyperplane of P^{2m+3}; and joins of S_m with linear pieces.  Cycle criterion via cyc_sing.py.
Prediction: B - A gains Q*y, Q'*y in degree d (y the vertex coordinate), so T NL([Z]) is bigger than T V_Z."""
import sys; sys.path.insert(0, '.')
from cyc_sing import run, scroll_ideal
def cone(av, extra_linear):
    base = scroll_ideal(av)
    def g(R):
        z = R.gens(); I = base(R)
        return I + [z[len(z) - 1 - i] for i in range(extra_linear)]
    return g
d, m = int(sys.argv[1]), int(sys.argv[2])
# cone over S(1^{m-3},2,2) (dim m-1) with vertex point: S(0,1^{m-3},2,2) spans P^{2m}; one more coordinate is cut by a linear form
av = [0] + [1] * (m - 3) + [2, 2]
if len(sys.argv) == 3: run(d, m, cone(av, 1), f"cone over S({','.join(map(str, av[1:]))})", full=True)
# balanced scroll in a hyperplane (same degree and dimension as the cone): S(1^{k-1},2) with one linear form
if len(sys.argv) > 3:
    k = m
    av2 = [1] * (k - 2) + [1, 2] if False else [1] * (m - 1) + [2]
    run(d, m, cone(av2, 1), f"balanced S({','.join(map(str, av2))}) in a hyperplane", full=True)
