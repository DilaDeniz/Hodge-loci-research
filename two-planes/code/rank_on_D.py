"""Rank of dPhi at points of D (kappa = 0): cubic sixfolds (det M_p = 0) and (2,3) fourfolds with disjoint planes (det N = 0).
The rank stays codim V_Z - 1 = 7 and the cokernel is 1-dimensional, the hypotheses of Theorem H.  usage: python3 rank_on_D.py"""
import sys, random, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ci_planes import TwoPlanesCI, vstack, stack_rank, PR
import twoplanes_d as T
from flint import nmod_mat
rng = random.Random(4)
# (2,3) fourfold, disjoint planes, N of rank 2 (a point of D)
for trial in range(2):
    u = [rng.randrange(PR) for _ in range(3)]; v = [rng.randrange(PR) for _ in range(3)]; w = [rng.randrange(PR) for _ in range(3)]
    N = [[(u[i] * v[j] + w[i] * u[j]) % PR for j in range(3)] for i in range(3)]
    X = TwoPlanesCI([2, 3], 2, 3, 20 + trial, None, N)
    Ps, As, M1, M2 = X.dphi()
    print("(2,3) fourfold on D: codim TV_Z =", vstack(M1, M2).rank(), " rank dPhi (lambda=7) =", stack_rank([M1, M2], [1, 7]), " #P =", len(Ps))
import twoplanes_d as T
rng = random.Random(7)
if True:
    for trial in range(2):
        u = [rng.randrange(PR) for _ in range(3)]; v = [rng.randrange(PR) for _ in range(3)]; w = [rng.randrange(PR) for _ in range(3)]
        Mp = [[(u[i] * v[j] + w[i] * u[j]) % PR for j in range(3)] for i in range(3)]
        X0 = T.TwoPlanesD(3, 3, 30 + trial, None, 3)
        Mo = {(a, b): Mp[ia][ib] for ia, a in enumerate(X0.A) for ib, b in enumerate(X0.B)}
        X = T.TwoPlanesD(3, 3, 30 + trial, Mo, 3)
        Ps, As, M1, M2 = X.dphi_matrices()
        print("cubic sixfold on D (det M_p = 0): codim TV_Z =", vstack(M1, M2).rank(), " rank dPhi =", stack_rank([M1, M2], [1, 7]), " #P =", M1.nrows())
