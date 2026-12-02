"""Atoms of the degree-d block rule (exact).
 product block: a points among the d points of a binary form; tau^2 = a(d-a)/d.
 determinant block: smooth determinantal surface det A = 0 of degree d in P^3, curve C = maximal minors of the first d-1 columns
   (Hilbert-Burch: 0 -> O(-d)^(d-1) -> O(-(d-1))^d -> I_C -> 0).  genus, C^2 = 2g-2-(d-4) deg C, tau^2 = C^2 - deg^2/d.
 m-planes in a degree-d hypersurface meeting in P^r: intersection number (1-(1-d)^(r+1))/d; join constant kappa = -d."""
from fractions import Fraction as Fr
from math import comb
def chi_P3(t): return comb(t + 3, 3) if t >= -3 else -comb(-t - 1, 3)   # chi(O_P3(t)) = C(t+3,3) as a polynomial
def chi(t): return Fr((t + 3) * (t + 2) * (t + 1), 6)
for d in range(3, 11):
    # chi(O_C(t)) = chi(O(t)) - d chi(O(t-d+1)) + (d-1) chi(O(t-d))
    P = lambda t: chi(t) - d * chi(t - d + 1) + (d - 1) * chi(t - d)
    deg = P(1) - P(0); g = 1 - (P(0))
    C2 = 2 * g - 2 - (d - 4) * deg
    t2 = C2 - Fr(deg * deg, d)
    print(f"d = {d}: deg C = {deg}, genus {g}, C^2 = {C2}, tau_D^2 = {t2}   (nonzero: {t2 != 0})")
sq = lambda m, d: Fr(-(1 - d) ** (m + 1), d)
print("join constants:", sorted({sq(a + b + 1, d) / (sq(a, d) * sq(b, d)) / d for d in range(3, 8) for a in range(4) for b in range(4)}), "(times d; -1 means kappa = -d)")
