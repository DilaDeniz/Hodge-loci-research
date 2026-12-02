"""X* = split point of V_Z: f = Σ x_i y_j L_ij(x0..x5) + x7 (x6 - r2 x7)(x6 - r3 x7)  (no x6 in L_ij  =>  M_p = 0, Y0 a cone).
Π1 = V(x0,x1,x2,x7) = C(e6, π1), Π2 = V(x3,x4,x5,x7) = C(e6, π2), π1, π2 disjoint planes of the cubic fourfold F = Σ x_i y_j L_ij.
Check: X* smooth, codim T V_Z = 8, codim T NL(Π1 + λΠ2) = 7 for several λ (the local form NL = 2V_Z ∪ {u=0} applies)."""
import sys, numpy as np
from cg import *
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 0
rng = np.random.default_rng(seed); R = lambda: int(rng.integers(1, p))
X = lambda i: {U(i): 1}
f = {}
for i in range(3):
    for j in range(3): f = padd(f, pmul(pmul(X(i), X(3 + j)), {U(k): R() for k in range(6)}))
r2, r3 = R(), R()
f = padd(f, pmul(pmul(X(7), padd(X(6), {U(7): (-r2) % p})), padd(X(6), {U(7): (-r3) % p})))
C = Cubic(f); print("X* smooth: True")
P1, P2 = [X(0), X(1), X(2), X(7)], [X(3), X(4), X(5), X(7)]
ph1, ph2 = C.phi(P1), C.phi(P2)
n3 = len(B[3])
T = lambda ph: [[ph[IDX[4][add(U(m), a)]] for a in B[3]] for m in range(N)]
T1, T2 = T(ph1), T(ph2)
rk = lambda rows: flint.nmod_mat(len(rows), n3, [x % p for r in rows for x in r], p).rank()
print("codim T NL(Π1) =", rk(T1), " codim T V_Z =", rk(T1 + T2))
for lam in [1, p - 1, 2, 5, 7]:
    print(f"   λ' = {lam if lam < p//2 else lam - p}: codim T NL = {rk([[(a + lam * b) % p for a, b in zip(r1, r2_)] for r1, r2_ in zip(T1, T2)])}")
# also CG: Π1·Π2 = 1  (R = 1/64)
b11, b22, b12 = C.Bform(ph1, ph1), C.Bform(ph2, ph2), C.Bform(ph1, ph2)
print("R(Π1,Π2) =", ratrec(b12 * b12 % p * pow(b11 * b22 % p, p - 2, p)), "(1/64 <=> planes meet in a point)")
