"""
Second-order obstruction of the Hodge locus of δ = Π1 + λΠ2 (two 3-planes meeting in a point, cubic sixfold).

Φ_i(f) = ∫_δ Res(x_i Ω / f^3)  (i=0..7) cut out V_[δ].  dΦ(A)_i ∝ φ(x_i A) (pole 4),  d²Φ(A,A)_i ∝ ψ(x_i A²) (pole 5).
rank dΦ = 7, coker spanned by the common linear form ℓ3 (ℓ3 ∈ I(Π1)∩I(Π2) kills φ1 and φ2 on ℓ3·S_3).
Obstruction to extending the extra tangent direction A_λ to second order:
        II(λ) = ψ_δ(ℓ3 · A_λ²)          (well defined modulo T V_Z when the rank is constant)
II ≠ 0 at a point of V_Z  ⇒  no component of V_[δ] strictly containing V_Z  ⇒  locus nonreduced (Kloosterman's 2nd option).

Points: X_eps = F + eps*g, g ∈ I(Π1 ∪ Π2)_3, so X_eps ⊃ Π1 ∪ Π2 for all eps.
"""
import numpy as np, sys, time
from math import comb
from fermat_series import (Basis, SPoly, Psi, code, series_functionals, Z6, N)

a1 = (0, 0, 0, 0)
a2 = (1, 1, 1, 0)
CYC = [a1, a2]


def unit(i):
    e = [0] * N; e[i] = 1
    return tuple(e)


def linform(coeffs):
    return SPoly.from_dict({unit(i): c for i, c in enumerate(coeffs) if c != 0})


def lforms(a):
    out = []
    for e in range(4):
        c = [0] * N; c[2 * e] = 1; c[2 * e + 1] = -Z6 ** (1 + 2 * a[e])
        out.append(linform(c))
    return out


L1, L2 = lforms(a1), lforms(a2)
ell3 = L1[3]                      # common form x6 - z6 x7
FERMAT = SPoly.from_dict({tuple(3 * int(j == i) for j in range(N)): 1.0 for i in range(N)})


def rand_poly(D, rng, density=1.0):
    B = Basis(D)
    v = (rng.integers(-3, 4, len(B)) + 1j * rng.integers(-3, 4, len(B))).astype(complex)
    v[rng.random(len(B)) > density] = 0
    return SPoly.from_dense(D, v)


def ideal_two_planes_deg3():
    """Spanning set of I(Π1 ∪ Π2)_3 = ℓ3·S_2 + Σ ℓ_e ℓ'_e' · S_1 (e,e' = 0..2)."""
    gens = []
    for m in Basis(2).E:
        gens.append(ell3 * SPoly(2, [code(m)], [1.0]))
    for e in range(3):
        for e2 in range(3):
            q = L1[e] * L2[e2]
            for m in Basis(1).E:
                gens.append(q * SPoly(1, [code(m)], [1.0]))
    return gens


def random_g_parts(rng):
    q = rand_poly(2, rng)
    g = ell3 * q
    m = {}
    for e in range(3):
        for e2 in range(3):
            m[e, e2] = rand_poly(1, rng)
            g = g + (L1[e] * L2[e2]) * m[e, e2]
    return g, q, m


def random_g(rng):
    return random_g_parts(rng)[0]


def to_dict(p):
    E = Basis(p.D).E[Basis(p.D).index(p.codes)]
    return {tuple(int(x) for x in e): complex(c) for e, c in zip(E, p.coefs)}


def plane1_decomposition(eps, q, m):
    """F + eps g = Σ_e L1[e] * h_e  (h_e quadrics) — for the Artin–Gorenstein cross-check."""
    hs = []
    for e in range(4):
        al = Z6 ** (1 + 2 * a1[e])
        x, y = 2 * e, 2 * e + 1
        h = SPoly.from_dict({unit(x): 1.0}) * SPoly.from_dict({unit(x): 1.0}) + \
            SPoly.from_dict({unit(x): al}) * SPoly.from_dict({unit(y): 1.0}) + \
            SPoly.from_dict({unit(y): al ** 2}) * SPoly.from_dict({unit(y): 1.0})
        hs.append(h)
    hs[3] = hs[3] + q.scale(eps)
    for e in range(3):
        for e2 in range(3):
            hs[e] = hs[e] + (L2[e2] * m[e, e2]).scale(eps)
    return L1, hs


def diff(p, k):
    E = Basis(p.D).E[Basis(p.D).index(p.codes)].astype(np.int64)
    keep = E[:, k] > 0
    E2 = E[keep].copy(); E2[:, k] -= 1
    return SPoly(p.D - 1, code(E2), p.coefs[keep] * E[keep, k]).compress()


def jacobian_deg3(f):
    out = []
    for k in range(N):
        dk = diff(f, k)
        for j in range(N):
            out.append(SPoly(1, [code(unit(j))], [1.0]) * dk)
    return out


B3, B4, B7 = Basis(3), Basis(4), Basis(7)
IDX_D = np.array([B4.index(code(unit(i)) + B3.codes) for i in range(N)])     # (8,120)


def dPhi(phi):
    """phi: functional on S_4 (dense). Returns 8x120 matrix A -> (phi(x_i A))_i."""
    return phi[IDX_D]


def rowspace(M, tol=1e-9):
    u, s, vh = np.linalg.svd(M, full_matrices=False)
    r = int((s > tol * s[0]).sum())
    return vh[:r], s


def nullspace(M, tol=1e-9):
    u, s, vh = np.linalg.svd(M)
    r = int((s > tol * s[0]).sum())
    return vh[r:].conj(), s


def II_value(psi, A):
    """psi: functional on S_7 (dense), A: dense S_3 vector."""
    Ap = SPoly.from_dense(3, A)
    Q = ell3 * (Ap * Ap)
    return psi[B7.index(Q.codes)] @ Q.coefs


def analyse_point(phi1, phi2, psi1, psi2, f, lam, I3, verbose=True):
    phi = phi1 + lam * phi2
    psi = psi1 + lam * psi2
    D = dPhi(phi)
    K, s = nullspace(D)
    TVZ = np.array([p.dense() for p in I3 + jacobian_deg3(f)])
    TV, sT = rowspace(TVZ)
    inker = np.abs(D @ TV.T).max() / np.abs(D).max()
    # A = element of ker orthogonal to TVZ
    P = TV.T @ TV.conj()                 # projector-ish on rowspace (orthonormal rows)
    Kperp = K - (K @ P.T)
    u, sv, vh = np.linalg.svd(Kperp)
    A = vh[0]                            # the one direction of ker orthogonal to TVZ
    gap = sv[1] / sv[0] if len(sv) > 1 else 0.0
    # sanity: A really in ker
    res = np.abs(D @ A).max() / np.abs(D).max()
    # coker check: ℓ3 annihilates
    w = np.zeros(N, complex)
    w[6], w[7] = 1.0, -Z6               # ℓ3 = x6 - z6 x7
    cok = np.abs(w @ D).max() / np.abs(D).max()
    ii = II_value(psi, A)
    # scale: typical size of psi(ℓ3 A R) for random R
    rng = np.random.default_rng(7)
    R = rng.standard_normal(120); R /= np.linalg.norm(R)
    Q = ell3 * SPoly.from_dense(3, A) * SPoly.from_dense(3, R)
    scale = abs(psi[B7.index(Q.codes)] @ Q.coefs)
    # well-definedness: psi(ℓ3 * u * a) for u in I3, a in ker   (must vanish)
    worst = 0.0
    for u in I3[::7]:
        for a in K[::19]:
            Q = ell3 * u * SPoly.from_dense(3, a)
            worst = max(worst, abs(psi[B7.index(Q.codes)] @ Q.coefs))
    out = dict(rankD=120 - K.shape[0], dimTVZ=TV.shape[0], TVZ_in_ker=inker, coker_l3=cok,
               A_res=res, kerperp_gap=gap, II=ii, scale=scale, welldef=worst / max(scale, 1e-300))
    if verbose:
        print(f"λ={lam:>6}: rank dΦ={out['rankD']}, dim TVZ={out['dimTVZ']}, |D·TVZ|={inker:.1e}, "
              f"|ℓ3·D|={cok:.1e}, gap={gap:.1e}, |II|={abs(ii):.3e}, scale={scale:.3e}, |ψ(ℓ3·I·ker)|/scale={out['welldef']:.1e}")
    return out


if __name__ == "__main__":
    # Fermat point only
    I3 = ideal_two_planes_deg3()
    phis = series_functionals(CYC, FERMAT, 4, 4, 0)[0]
    psis = series_functionals(CYC, FERMAT, 5, 7, 0)[0]
    for lam in [1, -1, 2, 0.5, -2, 3, 0.37]:
        analyse_point(phis[0], phis[1], psis[0], psis[1], FERMAT, lam, I3)
