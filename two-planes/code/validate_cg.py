import sys, numpy as np, itertools, time
from cg import *
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
R = lambda: int(rng.integers(1, p))
X = lambda i: {U(i): 1}
t0 = time.time()
# (a) two 3-planes meeting at p = e6:  Π1 = V(x0,x1,x2,x7), Π2 = V(x3,x4,x5,x7)
f = {}
for i in range(3):
    for j in range(3): f = padd(f, pmul(pmul(X(i), X(3 + j)), {U(k): R() for k in range(7)}))
f = padd(f, pmul(X(7), {m: R() for m in B[2]}))
C = Cubic(f); print(f"smooth cubic, Res_0 found  ({time.time()-t0:.1f}s)")
P1 = [X(0), X(1), X(2), X(7)]; P2 = [X(3), X(4), X(5), X(7)]
ph1, ph2 = C.phi(P1), C.phi(P2)
b11, b22, b12 = C.Bform(ph1, ph1), C.Bform(ph2, ph2), C.Bform(ph1, ph2)
Rv = b12 * b12 % p * pow(b11 * b22 % p, p - 2, p) % p
print("R(Π1,Π2) =", ratrec(Rv), "  expected (2/3)^2/(16/3)^2 = 1/64", f"({time.time()-t0:.1f}s)")
print("symmetry B12 == B21:", b12 == C.Bform(ph2, ph1))
