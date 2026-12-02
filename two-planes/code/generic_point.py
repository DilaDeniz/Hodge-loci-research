"""Generic cubic sixfold X ⊃ Π1 ∪ Π2 (meeting in a point), Kloosterman coordinates:
   f = sum_{i=0..2, j=3..5} x_i x_j L_ij + x7*Q7,  Π1 = V(x0,x1,x2,x7), Π2 = V(x3,x4,x5,x7), Π1∩Π2 = e6.
Compute tangent spaces of NL(Π1), NL(Π1)∩NL(Π2), NL(Π1+λΠ2) via residues, and test λ=1 direction det(L)."""
import numpy as np, sys
from ag_locus import AG, Poly, lin, det_poly, rank, monos

rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
N, sigma, d = 8, 4, 3
ag = AG(N, sigma)
def rlin(vars_):
    c = np.zeros(N, complex); c[vars_] = rng.normal(size=len(vars_)) + 1j*rng.normal(size=len(vars_)); return lin(N, c)
def rquad():
    return {m: complex(rng.normal(), rng.normal()) for m in monos(N, 2)}
X = lambda i: lin(N, [1 if j == i else 0 for j in range(N)])

L = [[rlin(list(range(7))) for j in range(3)] for i in range(3)]      # L_ij in x0..x6
Q7 = rquad()
f = {}
for i in range(3):
    for j in range(3):
        f = Poly.add(f, Poly.mul(Poly.mul(X(i), X(3+j)), L[i][j]))
f = Poly.add(f, Poly.mul(X(7), Q7))

h1 = [ {} for _ in range(3)]
for i in range(3):
    for j in range(3): h1[i] = Poly.add(h1[i], Poly.mul(X(3+j), L[i][j]))
h2 = [ {} for _ in range(3)]
for j in range(3):
    for i in range(3): h2[j] = Poly.add(h2[j], Poly.mul(X(i), L[i][j]))
phi1 = ag.functional([X(0), X(1), X(2), X(7)], h1 + [Q7])
phi2 = ag.functional([X(3), X(4), X(5), X(7)], h2 + [Q7])

C1 = ag.tangent_conditions(phi1, d); C2 = ag.tangent_conditions(phi2, d)
both = np.vstack([C1, C2])
print("codim T NL(Π1) =", rank(C1), " (expected 4)")
print("codim T NL(Π1)∩T NL(Π2) =", rank(both), " (expected 8)")
for lam in [1, -1, 2, 0.5, -3, 7]:
    print(f"  λ={lam}: codim T NL(Π1+λΠ2) =", rank(ag.tangent_conditions(phi1 + lam*phi2, d)))

# λ = 1 test: det(L) ∈ T NL(Π1+Π2) ?   and not in T NL(Π1)∩T NL(Π2)?
D = det_poly(L); Dv = ag.vec(D, 3)
for lam in [1, -1, 2]:
    C = ag.tangent_conditions(phi1 + lam*phi2, d)
    print(f"  det(L): |conditions of NL(Π1+{lam}Π2) applied| = {np.linalg.norm(C @ Dv):.2e}   |both| = {np.linalg.norm(both @ Dv):.2e}")
