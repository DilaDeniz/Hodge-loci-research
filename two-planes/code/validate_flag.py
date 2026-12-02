"""X ⊃ W ∪ P with P a 3-plane meeting W in k given points (k = 0,1,2,3). Expect R(W,P) = (k-2)^2/64."""
import sys, numpy as np, time
from cg import *
k = int(sys.argv[1]); seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
rng = np.random.default_rng(seed); R = lambda: int(rng.integers(1, p))
gW, M = flag_gens()
def wpoint():   # x ⊗ ξ with ξ(x) = 0, in the 8 coordinates (M00, M11, M01, M02, M10, M12, M20, M21)
    x = [R() for _ in range(3)]; xi = [R(), R(), 0]
    xi[2] = (-(x[0] * xi[0] + x[1] * xi[1]) * pow(x[2], p - 2, p)) % p
    Mm = [[x[i] * xi[j] % p for j in range(3)] for i in range(3)]
    return [Mm[0][0], Mm[1][1], Mm[0][1], Mm[0][2], Mm[1][0], Mm[1][2], Mm[2][0], Mm[2][1]]
pts = [wpoint() for _ in range(k)] + [[R() for _ in range(8)] for _ in range(4 - k)]
P = linear_space(pts)
t0 = time.time()
f, dimspace = random_cubic_in([gW, P], rng)
C = Cubic(f)
phW, phP = C.phi(gW), C.phi(P)
bWW, bPP, bWP = C.Bform(phW, phW), C.Bform(phP, phP), C.Bform(phW, phP)
Rv = bWP * bWP % p * pow(bWW * bPP % p, p - 2, p) % p
print(f"k = {k}: cubics ⊃ W ∪ P: {dimspace}-dim;  R(W,P) = {ratrec(Rv)}   expected {(Fraction((k-2)**2, 64))}   ({time.time()-t0:.0f}s)")
