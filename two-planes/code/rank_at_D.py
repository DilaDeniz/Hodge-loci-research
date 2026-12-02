"""rank dΦ (= codim T NL(Π1+λΠ2)) at points of D = {det M_p = 0} ⊂ V_Z, exact mod p.  usage: python3 rank_at_D.py SEED"""
import numpy as np, sys
src = open("disjoint_planes.py").read().split("# random linear change")[0]
sys.argv = ["x", "0", sys.argv[1]]
g = {}; exec(src, g)
p, rng, B, IDX, add, U, N = g["p"], g["rng"], g["B"], g["IDX"], g["add"], g["U"], g["N"]
f = g["f"]
# force rank M_p = 2:  coefficient of x_i x_{3+j} x_6  =  (a b^T + c d^T)_{ij}
a, b, c, d = (rng.integers(1, p, size=3) for _ in range(4))
for i in range(3):
    for j in range(3):
        f[add(add(U(i), U(3 + j)), U(6))] = int((a[i] * b[j] + c[i] * d[j]) % p)
g["f"] = f
rest = open("disjoint_planes.py").read().split("# random linear change of coordinates to make X general in V_Z is not needed: f is general in I(Π1∪Π2)_3")[1]
exec(rest, g)
