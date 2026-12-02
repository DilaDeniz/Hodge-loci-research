"""Taylor coefficients of the second-order obstruction II(eps) = ψ_δ(ℓ3·A(eps)²) along X_eps = F + eps g.
A(eps) ∈ ker dΦ(eps) is chosen analytically (A_ref + U y), so the Taylor coefficients (via a Cauchy/FFT contour)
are exact up to order M.  Also checks, order by order:
  (a) Griffiths reduction ψ(Σ C_j ∂_j f) = 1/4 φ(Σ ∂_j C_j)
  (b) ψ(ℓ3 · u · A) = 0 for u ∈ T V_Z(eps)  (II well defined mod T V_Z)
usage: python3 main_II.py SEED M [rho]"""
import numpy as np, sys
from second_order import (CYC, random_g_parts, FERMAT, ell3, ideal_two_planes_deg3, jacobian_deg3, dPhi, diff,
                          B3, B7, SPoly, N, Z6, nullspace, rowspace)
from fermat_series import Basis

seed, M = int(sys.argv[1]), int(sys.argv[2])
rho = float(sys.argv[3]) if len(sys.argv) > 3 else 0.01
dat = np.load(f"series_generic_s{seed}_M{M}.npz")
phis, psis = dat["phis"], dat["psis"]
rng = np.random.default_rng(seed)
g, q, m = random_g_parts(rng)
B4 = Basis(4)
I3 = ideal_two_planes_deg3()
I3v = np.array([p.dense() for p in I3])

npts = 64
eps_pts = rho * np.exp(2j * np.pi * np.arange(npts) / npts)


def taylor(vals):
    """vals[j] = F(eps_j) -> Taylor coefficients c_0..c_M."""
    vals = np.asarray(vals)
    w = lambda k: (eps_pts ** (-k)).reshape((-1,) + (1,) * (vals.ndim - 1))
    return np.array([np.mean(vals * w(k), axis=0) for k in range(M + 1)])


def at(arr, eps):
    return sum(eps ** k * arr[k] for k in range(arr.shape[0]))


def ev(func, P):
    return func[Basis(P.D).index(P.codes)] @ P.coefs


rs = np.random.default_rng(1000 + seed)
A_ref = rs.standard_normal(120) + 1j * rs.standard_normal(120)
U = rs.standard_normal((120, 7)) + 1j * rs.standard_normal((120, 7))
Cs = [SPoly.from_dense(5, rs.standard_normal(len(Basis(5)))) for _ in range(N)]
Ptest = diff(Cs[0], 0)
for j in range(1, N):
    Ptest = Ptest + diff(Cs[j], j)


def A_of(D):
    Dr = D[:7]                                   # row 7 is dependent (ℓ3 = x6 - z6 x7 in the cokernel)
    y = np.linalg.solve(Dr @ U, -Dr @ A_ref)
    return A_ref + U @ y


print(f"seed {seed}, truncation M={M}, contour radius {rho}")
for lam in [1, -1, 2, 0.5, -2, 3, 0.37]:
    II, red_l, red_r, wd_I, wd_J, Anorm, kres, scale = [], [], [], [], [], [], [], []
    for eps in eps_pts:
        phi = at(phis[:, 0], eps) + lam * at(phis[:, 1], eps)
        psi = at(psis[:, 0], eps) + lam * at(psis[:, 1], eps)
        f = FERMAT + g.scale(eps)
        D = dPhi(phi)
        A = A_of(D)
        kres.append(np.abs(D @ A).max())
        Ap = SPoly.from_dense(3, A)
        LA = ell3 * Ap                            # degree 4;  L_A(R) = ψ(LA * R)
        # functional R -> ψ(ℓ3 A R) as a vector on S_3
        idx = B7.index(LA.codes[:, None] + B3.codes[None, :])
        LAvec = (psi[idx] * LA.coefs[:, None]).sum(0)
        II.append(LAvec @ A)
        scale.append(LAvec @ A_ref)
        wd_I.append(I3v @ LAvec)
        J = np.array([p.dense() for p in jacobian_deg3(f)])
        wd_J.append(J @ LAvec)
        # Griffiths reduction, cycle-combined
        Q = Cs[0] * diff(f, 0)
        for j in range(1, N):
            Q = Q + Cs[j] * diff(f, j)
        red_l.append(ev(psi, Q)); red_r.append(0.25 * ev(phi, Ptest))
    II, scale = taylor(II), taylor(scale)
    rl, rr = taylor(red_l), taylor(red_r)
    wI, wJ = taylor(wd_I), taylor(wd_J)
    print(f"\nλ = {lam}:  max|dΦ·A| on contour {max(kres):.1e}")
    print("  k   |II_k|          |scale_k|       |red.err_k|/|red_k|   max|ψ(ℓ3·I3·A)|_k  max|ψ(ℓ3·J·A)|_k")
    for k in range(M + 1):
        print(f"  {k}   {abs(II[k]):.4e}     {abs(scale[k]):.4e}     {abs(rl[k]-rr[k])/max(abs(rr[k]),1e-300):.1e}"
              f"              {np.abs(wI[k]).max():.2e}           {np.abs(wJ[k]).max():.2e}")
