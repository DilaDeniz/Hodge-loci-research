"""
Infinitesimal Hodge loci at the Fermat hypersurface for combinations of linear cycles.

Fermat X: x_0^d + ... + x_{n+1}^d = 0, n even, N = n+2 variables.
Linear cycle P(alpha): x_{2e} = alpha_e * x_{2e+1}  (e = 0..n/2), alpha_e^d = -1.
Period formula (Movasati–Villaflor, "Periods of linear algebraic cycles", Thm 1), up to a
global constant common to all linear cycles with the same pairing:
    per(P, x^beta) = prod_e  zeta_{2d}^{(beta_{2e}+1)(1+2a_e)}   if beta_{2e}+beta_{2e+1} = d-2 for all e
                   = 0 otherwise,           where alpha_e = zeta_{2d}^{1+2a_e}.
Jacobian ring R = C[x]/(x_i^{d-1}), sigma = (n/2+1)(d-2), socle degree 2*sigma.
P_delta = sum_beta per(delta, x^beta) * x^{(d-2)-beta}  in R_sigma.
Zariski tangent space of the Hodge locus:  T V_[delta] = { A in C[x]_d : A * P_delta = 0 in R_{sigma+d} }.
Tangent space of the locus of hypersurfaces containing the cycle configuration Z:
    T V_Z = I(Z)_d + J_d.
Everything is computed modulo J_d (i.e. in R_d).
"""
import itertools, numpy as np
from math import comb

class Fermat:
    def __init__(self, n, d):
        self.n, self.d, self.N = n, d, n + 2
        self.k = n // 2
        self.sigma = (self.k + 1) * (d - 2)
        self.z = np.exp(1j * np.pi / d)          # zeta_{2d}
        # monomial bases of R_deg: exponents 0..d-2
        self._Rbasis = {}

    def R_basis(self, deg):
        if deg not in self._Rbasis:
            self._Rbasis[deg] = [b for b in itertools.product(range(self.d - 1), repeat=self.N) if sum(b) == deg]
        return self._Rbasis[deg]

    def all_monos(self, deg):
        return [b for b in itertools.product(range(deg + 1), repeat=self.N) if sum(b) == deg]

    # ---------------- periods
    def period(self, a, beta):
        """a = (a_0..a_k): linear cycle x_{2e} = zeta_{2d}^{1+2a_e} x_{2e+1}."""
        d = self.d; tot = 0
        for e in range(self.k + 1):
            if beta[2 * e] + beta[2 * e + 1] != d - 2:
                return 0
            tot += (beta[2 * e] + 1) * (1 + 2 * a[e])
        return self.z ** tot

    def P_delta(self, cycles):
        """cycles: list of (coefficient, a). Returns dict {R_sigma exponent: value}."""
        out = {}
        for beta in self.R_basis(self.sigma):
            v = sum(c * self.period(a, beta) for c, a in cycles)
            if abs(v) > 1e-12:
                dual = tuple(self.d - 2 - b for b in beta)
                out[dual] = out.get(dual, 0) + v
        return out

    # ---------------- tangent space of Hodge locus (modulo J)
    def hodge_tangent_matrix(self, cycles):
        P = self.P_delta(cycles)
        rows = self.R_basis(self.d)                    # A ranges over R_d (C[x]_d / J_d)
        cols = self.R_basis(self.sigma + self.d)
        cidx = {c: i for i, c in enumerate(cols)}
        M = np.zeros((len(rows), len(cols)), complex)
        for i, g in enumerate(rows):
            for mono, v in P.items():
                prod = tuple(x + y for x, y in zip(g, mono))
                if max(prod) <= self.d - 2:
                    M[i, cidx[prod]] += v
        return rows, M

    # ---------------- tangent space of V_Z (modulo J)
    def linear_forms(self, a):
        forms = []
        for e in range(self.k + 1):
            v = np.zeros(self.N, complex)
            v[2 * e] = 1; v[2 * e + 1] = -self.z ** (1 + 2 * a[e])
            forms.append(v)
        return forms

    def ideal_degree_d(self, a):
        """I(P(a))_d as a matrix whose rows are polynomials in the full monomial basis of C[x]_d."""
        d = self.d
        mons_d = self.all_monos(d); idx = {m: i for i, m in enumerate(mons_d)}
        mons_dm1 = self.all_monos(d - 1)
        rows = []
        for l in self.linear_forms(a):
            for m in mons_dm1:
                v = np.zeros(len(mons_d), complex)
                for j in range(self.N):
                    if abs(l[j]) > 0:
                        mm = list(m); mm[j] += 1
                        v[idx[tuple(mm)]] += l[j]
                rows.append(v)
        return mons_d, np.array(rows)

    def reduce_mod_J(self, mons_d, vecs):
        """Project polynomials (rows, full basis) to R_d = span of monomials with all exponents <= d-2."""
        keep = [i for i, m in enumerate(mons_d) if max(m) <= self.d - 2]
        return vecs[:, keep], [mons_d[i] for i in keep]


def rowspace(M, tol=1e-8):
    if M.shape[0] == 0:
        return np.zeros((0, M.shape[1]))
    u, s, vh = np.linalg.svd(M, full_matrices=False)
    r = int((s > tol * max(1, s[0])).sum())
    return vh[:r]


def intersect(A, B, tol=1e-8):
    """Intersection of row spaces of A and B."""
    A = rowspace(A); B = rowspace(B)
    M = np.vstack([A, -B]).T
    u, s, vh = np.linalg.svd(M)
    r = int((s > tol * max(1, s[0])).sum())
    null = vh[r:].conj()
    return rowspace(null[:, :A.shape[0]] @ A)


def rank(M, tol=1e-8):
    if M.size == 0:
        return 0
    s = np.linalg.svd(M, compute_uv=False)
    return int((s > tol * max(1, s[0])).sum())
