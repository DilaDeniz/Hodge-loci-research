"""Root cause of the +1 at k=3: conditions phi_γ(A·x_m)=0 decouple:
   m in {x0,x1,x2}: only phi_2 sees it;  m in {x3,x4,x5}: only phi_1;  m = x6 (the intersection point): BOTH.
=> extra direction A_λ = λ·E1 − E2, with
   E1: phi_2(E1·x_m)=0 ∀m (E1 ∈ T NL(Π2)),  phi_1(E1·x_m)=δ_{m,6}   ('point-dual' of p in the AG algebra of Π1)
   E2: symmetric.  Check numerically at several generic points, and compare with det(L) at λ=1."""
import numpy as np, sys
from ag_locus import rank
for seed in range(4):
    src = open("generic_point.py").read().split("C1 = ag.tangent_conditions")[0].replace("int(sys.argv[1]) if len(sys.argv) > 1 else 0", str(seed))
    ns = {}; exec(src, ns)
    ag, phi1, phi2, L, d = ns["ag"], ns["phi1"], ns["phi2"], ns["L"], ns["d"]
    C1 = ag.tangent_conditions(phi1, d); C2 = ag.tangent_conditions(phi2, d)    # rows: m = x0..x7 (monomial order)
    mons1 = ag.B(1)[0]; m6 = mons1.index(tuple(int(j == 6) for j in range(8)))
    def solve(Ca, Cb):
        target = np.zeros(2*len(Ca), complex); target[m6] = 1
        A = np.vstack([Ca, Cb]); x, *_ = np.linalg.lstsq(A, target, rcond=None)
        return x, np.linalg.norm(A @ x - target)
    E1, r1 = solve(C1, C2); E2, r2 = solve(C2, C1)
    ok = []
    for lam in [-1, 2, 0.5, -3, 7, 2+1j]:
        A = lam*E1 - E2
        C = ag.tangent_conditions(phi1 + lam*phi2, d)
        ok.append(np.linalg.norm(C @ A) / np.linalg.norm(A))
    Dv = ag.vec(ns["det_poly"](L), 3)
    c = (C1 @ Dv)[m6]
    resid = np.linalg.norm(np.vstack([C1, C2]) @ (Dv - c*(E1 - E2)))
    print(f"seed {seed}: E1,E2 solvable (residuals {r1:.1e},{r2:.1e});  max |cond(λE1−E2)| = {max(ok):.1e};  det(L) − c(E1−E2) ∈ T_both residual = {resid:.1e}")
