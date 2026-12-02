"""Geometry at the divisor D = {det M_p = 0} ⊂ V_Z (n = 6), where the second component H_λ meets V_Z.
Y0 = X ∩ {x7=0}.  At D: singularity type at p (Hessian corank, Milnor number), the other nodes on Π1, Π2,
defect of Y0 (Dimca: Σ τ − rank(S_2 → ⊕ Tjurina algebras)), and the first-order node profile of A_λ = λE1 − E2
(mod hyperplane moves x_m·Q7).  usage: python3 d_analysis.py SEED"""
import numpy as np, sympy as sp, sys, itertools
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
src = open("nodes.py").read()
src = src.replace("Lint = rng.integers(-4, 5, size=(3, 3, 7))",
                  "Lint = rng.integers(-4, 5, size=(3, 3, 7)); Lint[2, :, 6] = Lint[0, :, 6] + Lint[1, :, 6]")
src = src.split("Dv = ag.vec(det_poly(L), 3)")[0]
src = src.replace("others1 = [q for q in n1 if np.linalg.norm(q - p) > 1e-8]", "others1 = [q for q in n1 if np.linalg.norm(q - p) > 1e-4]")
src = src.replace("others2 = [q for q in n2 if np.linalg.norm(q - p) > 1e-8]", "others2 = [q for q in n2 if np.linalg.norm(q - p) > 1e-4]")
sys.argv = ["nodes.py", str(seed)]
g = {"__name__": "nodes"}
exec(src, g)
Lint, xs, p = g["Lint"], g["xs"], g["p"]
o1, o2 = g["others1"], g["others2"]
print(f"seed {seed}: det M = {round(np.linalg.det(Lint[:, :, 6].astype(float)), 6)}; nodes on Π1 besides p: {len(o1)}, on Π2: {len(o2)}")

# ---- local singularity at p (affine chart x6 = 1, x7 = 0; local coords z = x0..x5)
z = xs[:6]
F = sp.expand(sum(xs[i] * xs[3 + j] * sum(int(Lint[i, j, k]) * xs[k] for k in range(7)) for i in range(3) for j in range(3)).subs(xs[6], 1))
H = sp.hessian(F, z).subs({v: 0 for v in z})
print("   Hessian rank at p:", H.rank(), "(6 = node, 4 = corank 2)")
def mons_upto(k):
    return [m for d in range(k) for m in itertools.product(range(d + 1), repeat=6) if sum(m) == d]
def quot_dim(gens, k):
    """dim C[z]/(gens + m^k), computed in the truncation of degree < k."""
    ms = mons_upto(k); idx = {m: i for i, m in enumerate(ms)}
    rows = []
    for gg in gens:
        P = sp.Poly(gg, *z)
        for mm in ms:
            r = np.zeros(len(ms))
            for e, c in P.terms():
                e2 = tuple(a + b for a, b in zip(e, mm))
                if sum(e2) < k: r[idx[e2]] += float(c)
            if r.any(): rows.append(r)
    rk = np.linalg.matrix_rank(np.array(rows), tol=1e-9) if rows else 0
    return len(ms) - rk, rows, ms
dF = [sp.diff(F, v) for v in z]
mu3, _, _ = quot_dim(dF, 3); mu4, _, _ = quot_dim(dF, 4)
tau3, Jrows, ms3 = quot_dim(dF + [F], 3); tau4, _, _ = quot_dim(dF + [F], 4)
print(f"   Milnor number (trunc deg<3, <4): {mu3}, {mu4};  Tjurina: {tau3}, {tau4}   (D4: 4)")

# ---- defect via Dimca: conditions of the singularities on quadrics of P^6
nodes = o1 + o2
quads = [m for m in itertools.product(range(3), repeat=7) if sum(m) == 2]
ev_rows = np.array([[np.prod(q[:7] ** np.array(m)) for m in quads] for q in nodes])      # node conditions
# D4 conditions at p: class of Q(z,1) in C[z]/(J + m^3)
Jmat = np.array(Jrows)
u_, s_, vh_ = np.linalg.svd(Jmat); rkJ = int((s_ > 1e-9 * s_[0]).sum()); comp = vh_[rkJ:]     # complement of J in trunc
idx3 = {m: i for i, m in enumerate(ms3)}
def local_class(m):
    v = np.zeros(len(ms3)); e = tuple(m[:6])
    if sum(e) < 3: v[idx3[e]] = 1.0                       # x6 = 1
    return comp @ v
loc_rows = np.array([local_class(m) for m in quads]).T     # (τ, 28)
A = np.vstack([ev_rows, loc_rows])
rk = np.linalg.matrix_rank(A, tol=1e-7)
tot_tau = len(nodes) + comp.shape[0]
print(f"   Σ τ = {len(nodes)}·1 + {comp.shape[0]} = {tot_tau};  rank on quadrics = {rk};  defect = {tot_tau - rk}"
      f"   -> rank H_6(Y0) = {1 + tot_tau - rk}, dim ker i_* = {tot_tau - rk - 2}")

# ---- first-order node profile of A_λ at the nodes other than p (mod hyperplane moves)
E1, E2, ev, Q7v = g["E1"], g["E2"], g["ev"], g["Q7v"]
Amb = np.array([[q[m] * Q7v(q) for q in nodes] for m in range(7)])
Pamb = Amb.T @ np.linalg.pinv(Amb.T)
for lam in [-1, 2, 0.5]:
    v = np.array([ev(lam * E1 - E2, q) for q in nodes]); r = v - Pamb @ v
    print(f"   λ={lam}: |A_λ(nodes)| = {np.abs(v).max():.2e}, after removing hyperplane moves {np.abs(r).max():.2e}"
          f"  -> nodes forced to smooth: {int((np.abs(r) > 1e-6 * max(1, np.abs(v).max())).sum())} of {len(nodes)}")

# ---- what does A_λ do to the D4 at p?  compare with V_Z-type deformations (x_i y_j x6 and hyperplane moves)
m3 = g["ag"].B(3)[0]
Q7 = g["Q7"]
def sing_vec(coef):          # coef: dict {8-exponent: c} of a cubic -> (values at 12 nodes, Tjurina coords at p)
    vals = [sum(c * np.prod(q ** np.array(e)) for e, c in coef.items()) for q in nodes]
    loc = np.zeros(len(ms3))
    for e, c in coef.items():
        if e[7] == 0 and sum(e[:6]) < 3: loc[idx3[tuple(e[:6])]] += c
    return np.concatenate([np.array(vals), comp @ loc])
vecA = lambda A: {e: c for e, c in zip(m3, A) if abs(c) > 0}
U = lambda i: tuple(int(j == i) for j in range(8))
add = lambda a, b: tuple(x + y for x, y in zip(a, b))
VZ = [sing_vec({add(add(U(i), U(3 + j)), U(6)): 1.0}) for i in range(3) for j in range(3)]
AMB = [sing_vec({add(e, U(m)): c for e, c in Q7.items()}) for m in range(7)]
base = np.array(VZ + AMB)
r1 = np.linalg.matrix_rank(base, tol=1e-7)
print(f"   V_Z-type + hyperplane moves span {r1} dims in (12 nodes ⊕ T_p = 16)")
for lam in [-1, 2, 0.5]:
    a = sing_vec(vecA(lam * E1 - E2))
    r2 = np.linalg.matrix_rank(np.vstack([base, a]), tol=1e-7)
    sol, *_ = np.linalg.lstsq(base.T, a, rcond=None)
    print(f"   λ={lam}: adding A_λ -> rank {r2};  residual of A_λ outside V_Z-type span: {np.linalg.norm(base.T @ sol - a) / np.linalg.norm(a):.2e}")
# independence of the singularities on cubics of P^6 (S_3 -> ⊕ T_q)
cub = [m for m in itertools.product(range(4), repeat=7) if sum(m) == 3]
S3img = np.array([sing_vec({tuple(m) + (0,): 1.0}) for m in cub])
print(f"   rank of cubics of P^6 on the singularities: {np.linalg.matrix_rank(S3img, tol=1e-7)} (16 = independent)")
