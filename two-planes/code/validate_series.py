"""Independent checks of the Fermat-series period functionals at X_eps = F + eps g.
 (1) pole 4: series φ1(eps) vs Artin–Gorenstein residue functional of Π1 at X_eps (different method entirely)
 (2) pole 5: Griffiths reduction ψ(Σ C_j ∂_j f) = (1/4) φ(Σ ∂_j C_j) at X_eps (couples orders, all cycles)
usage: python3 validate_series.py SEED M"""
import numpy as np, sys
from second_order import (CYC, random_g_parts, FERMAT, plane1_decomposition, to_dict, diff, B7, Basis, SPoly, N)
from fermat_series import Basis
from ag_locus import AG

seed, M = int(sys.argv[1]), int(sys.argv[2])
dat = np.load(f"series_generic_s{seed}_M{M}.npz")
phis, psis = dat["phis"], dat["psis"]
rng = np.random.default_rng(seed)
g, q, m = random_g_parts(rng)
assert np.allclose(np.sort(g.codes), np.sort(dat["gcodes"]))

def at(arr, eps, upto=None):
    upto = arr.shape[0] - 1 if upto is None else upto
    return sum(eps ** k * arr[k] for k in range(upto + 1))

B4 = Basis(4)
ag = AG(N, 4)
mons4 = ag.B(4)[0]
perm = B4.index(np.array([sum(int(e) << (6 * i) for i, e in enumerate(mm)) for mm in mons4]))
print("(1) pole-4 functional of Π1: series vs Artin–Gorenstein")
for eps in [0.0, 0.01, 0.02, 0.05, 0.1]:
    f = FERMAT + g.scale(eps)
    gs, hs = plane1_decomposition(eps, q, m)
    tot = gs[0] * hs[0] + gs[1] * hs[1] + gs[2] * hs[2] + gs[3] * hs[3]
    dec_err = np.abs((tot + f.scale(-1)).coefs).max() if len((tot + f.scale(-1)).coefs) else 0.0
    phiAG = ag.functional([to_dict(x) for x in gs], [to_dict(x) for x in hs])
    for upto in ([0] if eps == 0 else range(M + 1)):
        ser = at(phis[:, 0, :], eps, upto)[perm]
        k = np.argmax(np.abs(ser))
        ratio = phiAG[k] / ser[k]
        err = np.abs(phiAG - ratio * ser).max() / np.abs(phiAG).max()
        print(f"   eps={eps:<5} order≤{upto}: decomposition err {dec_err:.0e}, ratio {ratio.real:+.6f}{ratio.imag:+.6f}i, "
              f"rel. mismatch {err:.2e}")

print("(2) pole-5 Griffiths reduction ψ(Σ C_j ∂_j f) = 1/4 φ(Σ ∂_j C_j)")
B5 = Basis(5)
for eps in [0.01, 0.05]:
    f = FERMAT + g.scale(eps)
    for trial in range(3):
        Cs = [SPoly.from_dense(5, rng.standard_normal(len(B5)) + 1j * rng.standard_normal(len(B5))) for _ in range(N)]
        Q = Cs[0] * diff(f, 0)
        for j in range(1, N):
            Q = Q + Cs[j] * diff(f, j)
        P = diff(Cs[0], 0)
        for j in range(1, N):
            P = P + diff(Cs[j], j)
        for c in range(2):
            lhs = at(psis[:, c, :], eps)[B7.index(Q.codes)] @ Q.coefs
            rhs = 0.25 * (at(phis[:, c, :], eps)[B4.index(P.codes)] @ P.coefs)
            print(f"   eps={eps}, trial {trial}, cycle {c+1}: ψ-side {lhs:.6e}  φ-side {rhs:.6e}  rel.diff {abs(lhs-rhs)/abs(rhs):.1e}")
