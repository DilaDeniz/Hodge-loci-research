"""Third-plane test.  For (1,3)-type equations two sigma-planes with a common vertex span a sigma-space on which the
linear equations vanish, and the cubic restricts to l1*l2*m: X contains a third sigma-plane Pi3 with
[Pi1]+[Pi2]+[Pi3] ambient.  A consistent ring model must have phi1, phi2, phi3 linearly dependent on S_(k,b), and
ker M3 = T V_Pi3 inside ker(M1 + lambda_c M2).  Up to GL_n, Pi3 can be taken as a coordinate plane.
usage: python3 third_plane.py n d1,..  (sigma-planes e0 < V^1, V^2, V^3 inside V_{k+3})"""
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from grci import *
from twoplanes_gr import restrict_pmono
from twoplanes_gr import sat_extra, TwoPlanes
from linkage_gr import exceptional_lambdas

n = int(sys.argv[1]); degs = [int(t) for t in sys.argv[2].split(',')]
k = (2 * (n - 2) - len(degs)) // 2
W = list(range(1, k + 3))                     # V_{k+3} = <e0, e1, ..., e_{k+2}>
specs = [('s', 0, [w for w in W if w != W[-1]]), ('s', 0, [w for w in W if w != W[-2]]),
         ('s', 0, [w for w in W if w != W[-3]])]
X = Gr2CI(n, degs, specs, 1)
rings = [PlaneRing(X, pi, extra=sat_extra(X, pi)) for pi in range(3)]
print(f"Gr(2,{n})∩{tuple(degs)}: planes {specs}; dim Lambda_(1,0) = {[R.quot_dim(1, 0) for R in rings]},"
      f" critical pieces {[R.quot_dim(k, X.b) for R in rings]}", flush=True)
phis = [R.functional() for R in rings]
rng = random.Random(5)
cols = []
for alpha in monos(k, X.r):
    m = X.b + sum(a * d for a, d in zip(alpha, degs))
    if m < 0: continue
    sm = std_monomials(n, m)
    for T in rng.sample(sm, min(len(sm), 150)): cols.append((alpha, T))
M = nmod_mat(3, len(cols), PR)
for pi in range(3):
    nul, tgt, tix = phis[pi]; y = nul[0]
    for c, (alpha, T) in enumerate(cols):
        x = restrict_pmono(X.planes[pi], T)
        if x is None: continue
        key = x[0] + tuple(alpha)
        if key in tix: M[pi, c] = y[tix[key]] * x[1] % PR
print(f"  rank of (phi1, phi2, phi3) on {len(cols)} sample elements of S_(k,b): {M.rank()}", flush=True)
L = M.transpose().nullspace()
if L[1]:
    c = [int(L[0][i, 0]) for i in range(3)]
    mu = c[1] * pow(c[0], PR - 2, PR) % PR
    print(f"  relation c = {c}: phi3 ~ phi1 + mu phi2 with mu = {mu if mu < PR // 2 else mu - PR}", flush=True)
T2 = TwoPlanes(n, degs, specs[:2], 1, X=X)
BA, BP, (M1, M2) = T2.Mmats()
rg, eig = exceptional_lambdas(M1, M2)
print(f"  two-plane pencil: generic rank {rg}, exceptional {[(l if l < PR // 2 else l - PR) for l in eig]}"
      f" with ranks {[(M1 + M2 * l).rank() for l in eig]}", flush=True)
