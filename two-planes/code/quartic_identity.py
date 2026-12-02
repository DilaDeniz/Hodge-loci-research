"""Randomized identity test for the quartic second-order obstruction (d=4, k=2):
   kappa_{x_i x_j} = -c * adj(M_p)_{ji}  (i in {0,1}, j in {2,3}),  kappa_{x5 x_i} = 0 (i != 4),  kappa_{x4 x5} = c' det M_p,
with E normalised by phi_1(x4^2 E1) = 1."""
import sys, random
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from quartic_kappa import kappas
from twoplanes_d import PR, TwoPlanesD
inv = lambda a: pow(a % PR, PR - 2, PR)
npts = int(sys.argv[1]) if len(sys.argv) > 1 else 6
good = 0
for seed in range(100, 100 + npts):
    X = TwoPlanesD(4, 2, seed)
    (m02, m03), (m12, m13) = X.Mp
    adj = {(2, 0): m13, (3, 0): (-m12) % PR, (2, 1): (-m03) % PR, (3, 1): m02}   # adj_{j i}
    # note adj of [[m02,m03],[m12,m13]] is [[m13,-m03],[-m12,m02]]; rows j=2,3, cols i=0,1
    adj = {(2, 0): m13, (2, 1): (-m03) % PR, (3, 0): (-m12) % PR, (3, 1): m02}
    det = (m02 * m13 - m03 * m12) % PR
    k = kappas(seed, None)
    ratios = {(i, j): (-k[f"x{i}x{j}"] * inv(adj[(j, i)])) % PR for i in (0, 1) for j in (2, 3)}
    zero = all(k[f"x5x{i}"] == 0 for i in (0, 1, 2, 3, 5))
    same = len(set(ratios.values())) == 1
    c = ratios[(0, 2)]
    s = k["x5x4"] * inv(det) % PR
    print(f"seed {seed}: x5*x_i parts zero: {zero}; one constant c for the four adj entries: {same}; c = {c}; c'/c = {s * inv(c) % PR}", flush=True)
    good += zero and same
print(f"identity holds at {good}/{npts} random points")
