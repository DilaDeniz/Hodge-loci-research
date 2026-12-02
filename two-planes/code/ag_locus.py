"""
Tangent spaces of Hodge loci at ARBITRARY smooth hypersurfaces containing complete-intersection cycles,
via Artinian Gorenstein algebras (Voisin/Otwinowska/Movasati–Villaflor/Kloosterman):

  Z = V(g_0..g_k) ⊂ X = V(f),  f = sum g_i h_i.  The functional phi_Z(P) = ∫_Z res(P Ω / f^{k+1}) on S_sigma
  vanishes exactly on I_Z = (g_0..g_k, h_0..h_k) in degree sigma, and (Grothendieck residue)
      phi_Z(P) = c_k * Res[P ; g_0..g_k, h_0..h_k],   Res[Jac(g,h)] = prod deg = dim S/(g,h).
  T NL(gamma) = { A in S_d : phi_gamma(A * B) = 0 for all B in S_{sigma-d} }.
The universal constant c_k is calibrated against the explicit period formula at the Fermat point.
"""
import itertools, numpy as np
from math import comb

def monos(N, deg):
    return [m for m in itertools.product(range(deg + 1), repeat=N) if sum(m) == deg]

class Poly:
    """Dense polynomial dict {exponent tuple: complex}."""
    @staticmethod
    def mul(a, b):
        out = {}
        for ea, ca in a.items():
            for eb, cb in b.items():
                e = tuple(x + y for x, y in zip(ea, eb))
                out[e] = out.get(e, 0) + ca * cb
        return out
    @staticmethod
    def add(a, b, s=1):
        out = dict(a)
        for e, c in b.items():
            out[e] = out.get(e, 0) + s * c
        return out
    @staticmethod
    def diff(a, i):
        out = {}
        for e, c in a.items():
            if e[i]:
                ee = list(e); ee[i] -= 1
                out[tuple(ee)] = out.get(tuple(ee), 0) + c * e[i]
        return out

def lin(N, coeffs):
    return {tuple(int(j == i) for j in range(N)): c for i, c in enumerate(coeffs) if c != 0}

def det_poly(M):
    """Determinant of a square matrix of polynomials (Laplace, small n)."""
    n = len(M)
    if n == 1:
        return M[0][0]
    out = {}
    for j in range(n):
        minor = [row[:j] + row[j+1:] for row in M[1:]]
        term = Poly.mul(M[0][j], det_poly(minor))
        out = Poly.add(out, term, (-1) ** j)
    return out

class AG:
    def __init__(self, N, sigma):
        self.N, self.sigma = N, sigma
        self.basis = {}
    def B(self, deg):
        if deg not in self.basis:
            mm = monos(self.N, deg); self.basis[deg] = (mm, {m: i for i, m in enumerate(mm)})
        return self.basis[deg]
    def vec(self, p, deg):
        mm, idx = self.B(deg); v = np.zeros(len(mm), complex)
        for e, c in p.items():
            if sum(e) == deg:
                v[idx[e]] += c
        return v
    def multiples(self, p, deg):
        """Vectors of p * (all monomials) in degree deg."""
        dp = sum(next(iter(p)))
        mm, _ = self.B(deg - dp)
        return [self.vec(Poly.mul(p, {m: 1}), deg) for m in mm] if deg >= dp else []

    def functional(self, gs, hs):
        """phi on S_sigma (as vector) normalised by Res[Jac]=prod(deg g)*prod(deg h)."""
        rows = []
        for p in gs + hs:
            rows += self.multiples(p, self.sigma)
        A = np.array(rows)
        u, s, vh = np.linalg.svd(A)
        r = int((s > 1e-9 * s[0]).sum())
        null = vh[r:].conj()          # functionals killing I_sigma
        assert null.shape[0] == 1, f"socle dimension {null.shape[0]} != 1"
        phi = null[0]
        # Jacobian of (g_0..g_k, h_0..h_k)
        Jm = [[Poly.diff(p, i) for i in range(self.N)] for p in gs + hs]
        J = det_poly(Jm)
        degprod = np.prod([sum(next(iter(p))) for p in gs + hs])
        val = phi @ self.vec(J, self.sigma)
        return phi * (degprod / val)

    def tangent_conditions(self, phi, d):
        """Matrix whose rows are the conditions on A in S_d: phi(A * x^m) = 0, m in S_{sigma-d}."""
        mmd, _ = self.B(d); mms, idx = self.B(self.sigma)
        rows = []
        for b in self.B(self.sigma - d)[0]:
            row = np.zeros(len(mmd), complex)
            for i, a in enumerate(mmd):
                e = tuple(x + y for x, y in zip(a, b))
                row[i] = phi[idx[e]]
            rows.append(row)
        return np.array(rows)

def rank(M, tol=1e-8):
    s = np.linalg.svd(M, compute_uv=False)
    return int((s > tol * max(1, s[0])).sum())
