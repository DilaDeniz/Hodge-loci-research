"""
Periods of Fermat linear cycles at ANY pole order, and their Taylor expansion to nearby cubics.

Fermat F = sum x_i^3 (N=8).  Linear cycle P(a): x_{2e} = z6^{1+2a_e} x_{2e+1}.
Griffiths reduction at Fermat:  x_i^2 G Ω/F^K == (1/(3(K-1))) ∂_i G Ω/F^{K-1}  (mod exact), so
  Ψ_K(x^β) = 0                      if some β_i ≡ 2 (mod 3) or the pair condition fails,
           = Π_i Π_{l=1}^{q_i}(3l + r_i - 2) / (3^{K-4} (K-1)!/6) · per_a(x^r),   r = β mod 3, q = β div 3,
  per_a(x^r) = Π_e z6^{(r_{2e}+1)(1+2a_e)}  (Movasati–Villaflor, pole order 4, common constant dropped).
Nearby cubic f = F + eps*g (g vanishing on the cycle, so the cycle persists):
  ∫ Res(P Ω / f^K) = Σ_m (-1)^m C(K-1+m, m) eps^m Ψ_{K+m}(P g^m).
Functionals are stored as dense arrays over the monomial basis of a degree (sorted by an additive code).
"""
import numpy as np
from math import comb, factorial
from functools import lru_cache

N = 8
SH = 6
Z6 = np.exp(1j * np.pi / 3)
SHIFT = (np.int64(1) << (SH * np.arange(N, dtype=np.int64)))


@lru_cache(maxsize=None)
def _monos(D, n):
    if n == 1:
        return np.array([[D]], dtype=np.int16)
    parts = []
    for e in range(D, -1, -1):
        sub = _monos(D - e, n - 1)
        parts.append(np.hstack([np.full((len(sub), 1), e, dtype=np.int16), sub]))
    return np.vstack(parts)


def code(E):
    return (np.asarray(E, dtype=np.int64) * SHIFT).sum(-1)


class Basis:
    _cache = {}

    def __new__(cls, D):
        if D not in cls._cache:
            ob = super().__new__(cls)
            E = _monos(D, N)
            c = code(E)
            o = np.argsort(c)
            ob.D, ob.E, ob.codes = D, E[o], c[o]
            cls._cache[D] = ob
        return cls._cache[D]

    def __len__(self):
        return len(self.codes)

    def index(self, codes):
        idx = np.searchsorted(self.codes, codes)
        return idx


# H[r][q] = prod_{l=1}^q (3l + r - 2)
_H = np.zeros((3, 20))
for r in range(3):
    for q in range(20):
        _H[r, q] = np.prod([3 * l + r - 2 for l in range(1, q + 1)]) if q else 1.0
_H[2, :] = 0.0


def Psi(K, E, a):
    """Period of P(a) against x^β Ω/F^K (rows of E, |β| = 3K-8)."""
    E = np.asarray(E)
    r = E % 3
    q = E // 3
    ok = ~(r == 2).any(1)
    for e in range(4):
        ok &= (r[:, 2 * e] + r[:, 2 * e + 1] == 1)
    coef = np.ones(len(E))
    for i in range(N):
        coef *= _H[r[:, i], q[:, i]]
    denom = 3.0 ** (K - 4) * factorial(K - 1) / 6.0
    ph = np.zeros(len(E), dtype=np.int64)
    for e in range(4):
        ph += (r[:, 2 * e] + 1) * (1 + 2 * a[e])
    return np.where(ok, coef / denom * Z6 ** (ph % 6), 0.0)


class SPoly:
    """Sparse polynomial: codes + coefs (single degree)."""

    def __init__(self, D, codes, coefs):
        self.D, self.codes, self.coefs = D, np.asarray(codes, np.int64), np.asarray(coefs, complex)

    @staticmethod
    def from_dict(dct):
        D = sum(next(iter(dct)))
        ks = list(dct)
        return SPoly(D, code(np.array(ks)), [dct[k] for k in ks]).compress()

    @staticmethod
    def from_dense(D, vec):
        B = Basis(D)
        nz = np.abs(vec) > 0
        return SPoly(D, B.codes[nz], vec[nz])

    def dense(self):
        B = Basis(self.D)
        out = np.zeros(len(B), complex)
        np.add.at(out, B.index(self.codes), self.coefs)
        return out

    def compress(self):
        return SPoly.from_dense(self.D, self.dense())

    def __mul__(self, other):
        c = (self.codes[:, None] + other.codes[None, :]).ravel()
        v = (self.coefs[:, None] * other.coefs[None, :]).ravel()
        D = self.D + other.D
        B = Basis(D)
        out = np.zeros(len(B), complex)
        np.add.at(out, B.index(c), v)
        return SPoly.from_dense(D, out)

    def __add__(self, other):
        assert self.D == other.D
        return SPoly(self.D, np.concatenate([self.codes, other.codes]),
                     np.concatenate([self.coefs, other.coefs])).compress()

    def scale(self, s):
        return SPoly(self.D, self.codes, self.coefs * s)


def transfer(T_hi, D_lo, g):
    """T_lo(x^α) = Σ_β g_β T_hi(x^{α+β}),  T_hi on degree D_lo + g.D.  T_hi: (c, n_hi)."""
    Bh, Bl = Basis(D_lo + g.D), Basis(D_lo)
    out = np.zeros((T_hi.shape[0], len(Bl)), complex)
    for cb, gb in zip(g.codes, g.coefs):
        idx = np.searchsorted(Bh.codes, Bl.codes + cb)
        out += gb * T_hi[:, idx]
    return out


def series_functionals(cycles, g, K0, D0, M, verbose=False):
    """Coefficients φ^{[m]} (m=0..M) of  P -> ∫_{cycle} Res(P Ω / (F+eps g)^{K0}),  P in degree D0 = 3K0-8.
    Returns array (M+1, len(cycles), dim S_D0)."""
    assert D0 == 3 * K0 - 8
    out = []
    for m in range(M + 1):
        K = K0 + m
        B = Basis(D0 + 3 * m)
        T = np.array([Psi(K, B.E, a) for a in cycles])
        for j in range(m):
            T = transfer(T, D0 + 3 * (m - j - 1), g)
        out.append((-1) ** m * comb(K0 - 1 + m, m) * T)
        if verbose:
            print(f"  order {m}: degree {D0+3*m}, dim {len(B)}", flush=True)
    return np.array(out)
