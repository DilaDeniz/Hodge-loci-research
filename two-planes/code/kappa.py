"""Canonical form of the second-order obstruction.
E1: φ1(ℓ E1) = ℓ(p), φ2(ℓ E1) = 0 for all linear ℓ   (dual of p in Π1's AG algebra; tangent to 'contains Π2')
E2: symmetric.   A_λ = λE1 - E2  spans ker dΦ_λ mod T V_Z.
Expanding ψ_δ(ℓ3 A_λ²) with ψ1(ℓ3 E2 ·)|_{T V_1} = 0, ψ2(ℓ3 E1 ·)|_{T V_2} = 0 gives
      II(λ) = λ [ (a - 2 b2) λ + (c - 2 b1) ],   a = ψ1(ℓ3E1²), b1 = ψ1(ℓ3E1E2), b2 = ψ2(ℓ3E1E2), c = ψ2(ℓ3E2²).
If II(1) = 0 identically (Kloosterman, λ=1) then  II(λ) = κ λ(λ-1),  κ = a - 2 b2 = -(c - 2 b1).
usage: python3 kappa.py MODE SEED M [rho]"""
import numpy as np, sys
from second_order import (FERMAT, ell3, dPhi, B3, B7, SPoly, N, Z6)
from fermat_series import Basis

mode, seed, M = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
rho = float(sys.argv[4]) if len(sys.argv) > 4 else 0.01
dat = np.load(f"series_{mode}_s{seed}_M{M}.npz")
phis, psis = dat["phis"], dat["psis"]
g = SPoly(3, dat["gcodes"], dat["gcoefs"])
npts = 64
eps_pts = rho * np.exp(2j * np.pi * np.arange(npts) / npts)
pvec = np.zeros(N, complex); pvec[6], pvec[7] = Z6, 1.0          # p = (0,...,0, z6, 1)


def taylor(vals):
    vals = np.asarray(vals)
    w = lambda k: (eps_pts ** (-k)).reshape((-1,) + (1,) * (vals.ndim - 1))
    return np.array([np.mean(vals * w(k), axis=0) for k in range(M + 1)])


def at(arr, eps):
    return sum(eps ** k * arr[k] for k in range(arr.shape[0]))


def bil(psi, A, B):
    """ψ(ℓ3 A B)"""
    Q = ell3 * SPoly.from_dense(3, A) * SPoly.from_dense(3, B)
    return psi[B7.index(Q.codes)] @ Q.coefs


# fixed analytic selection of 8 rows / 8-dim column space, chosen at eps = 0
S0 = np.vstack([dPhi(phis[0, 0]), dPhi(phis[0, 1])])
rows = []
for r in range(16):
    if np.linalg.matrix_rank(S0[rows + [r]], tol=1e-9 * np.abs(S0).max()) > len(rows):
        rows.append(r)
assert len(rows) == 8, rows
rs = np.random.default_rng(99)
U8 = rs.standard_normal((120, 8)) + 1j * rs.standard_normal((120, 8))

out = {k: [] for k in ["a", "b1", "b2", "c", "a2", "c1", "res", "II-1", "II2", "II05", "II-3"]}
for eps in eps_pts:
    p1, p2 = at(phis[:, 0], eps), at(phis[:, 1], eps)
    s1, s2 = at(psis[:, 0], eps), at(psis[:, 1], eps)
    S = np.vstack([dPhi(p1), dPhi(p2)])
    sol = []
    for rhs in [np.concatenate([pvec, np.zeros(N)]), np.concatenate([np.zeros(N), pvec])]:
        y = np.linalg.solve(S[rows] @ U8, rhs[rows])
        E = U8 @ y
        out["res"].append(np.abs(S @ E - rhs).max())
        sol.append(E)
    E1, E2 = sol
    out["a"].append(bil(s1, E1, E1)); out["b1"].append(bil(s1, E1, E2))
    out["b2"].append(bil(s2, E1, E2)); out["c"].append(bil(s2, E2, E2))
    out["a2"].append(bil(s2, E1, E1)); out["c1"].append(bil(s1, E2, E2))     # must vanish
    for lam, key in [(-1, "II-1"), (2, "II2"), (0.5, "II05"), (-3, "II-3")]:
        A = lam * E1 - E2
        out[key].append(bil(s1 + lam * s2, A, A))

T = {k: taylor(v) for k, v in out.items() if k != "res"}
print(f"{mode} g (seed {seed}), M={M}, rho={rho}: max residual of E1/E2 systems on contour {max(out['res']):.1e}")
kap = T["a"] - 2 * T["b2"]
kap2 = T["c"] - 2 * T["b1"]
print(" k |   κ_k = a-2b2          |  (c-2b1)_k  (should be -κ_k) |  ψ2(ℓ3E1²), ψ1(ℓ3E2²) (should be 0) | II(λ)/(λ(λ-1)κ), λ=-1,2,1/2,-3")
for k in range(M + 1):
    rat = [T[key][k] / (lam * (lam - 1) * kap[k]) if abs(kap[k]) > 1e-6 * rho ** (-k) else np.nan
           for lam, key in [(-1, "II-1"), (2, "II2"), (0.5, "II05"), (-3, "II-3")]]
    print(f" {k} | {kap[k].real:+.6e}{kap[k].imag:+.6e}i | {abs(kap2[k] + kap[k]):.1e} (|κ_k|={abs(kap[k]):.1e}) |"
          f"  {abs(T['a2'][k]):.1e}, {abs(T['c1'][k]):.1e}  |  " + ", ".join(f"{r.real:.6f}" if r == r else "  -  " for r in rat))
