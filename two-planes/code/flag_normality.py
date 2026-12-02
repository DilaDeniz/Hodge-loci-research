"""Open conditions behind Proposition L (certified mod p: a dimension that equals its a priori lower bound mod p equals it over Q).
W = flag threefold in general coordinates x = A y, projected from c = e7 (in y-coordinates) to W' ⊂ P^6.
  2-normality of W'  <=>  dim (I_W(2) ∩ C[y0..y6]_2) = 28 - h^0(O_W(2)) = 28 - 27 = 1   (always >= 1)
  3-normality of W'  <=>  dim (I_W(3) ∩ C[y0..y6]_3) = 84 - h^0(O_W(3)) = 84 - 64 = 20  (always >= 20)
dim(I ∩ V) = dim I + dim V - dim(I + V), and dim(I + V) can only drop mod p, so the mod-p value is an upper bound."""
import sys, numpy as np
from cg import *
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 0
rng = np.random.default_rng(seed); R = lambda: int(rng.integers(1, p))
gW, _ = flag_gens()
A = [[R() for _ in range(N)] for _ in range(N)]
def lin_subst(P, A):
    out = {}
    lins = [{U(j): A[i][j] % p for j in range(N)} for i in range(N)]
    for e, c in P.items():
        term = {tuple([0] * N): c}
        for i, k in enumerate(e):
            for _ in range(k): term = pmul(term, lins[i])
        out = padd(out, term)
    return out
gens = [lin_subst(g, A) for g in gW]
for d, hW in ((2, 27), (3, 64)):
    Irows = ideal_rows(gens, d)
    dimI = mat(Irows, len(B[d])).rank()
    Vrows = [[int(m == mm) for mm in B[d]] for m in B[d] if m[7] == 0]
    dimV = len(Vrows)
    dimSum = mat(Irows + Vrows, len(B[d])).rank()
    inter = dimI + dimV - dimSum
    print(f"d = {d}: dim I_W(d) = {dimI}, dim C[y0..y6]_d = {dimV}, dim(I ∩ V) = {inter}  (lower bound {dimV - hW})"
          f"  ->  W' is {d}-normal: {inter == dimV - hW}")
