"""Primitive squares [Z]^2 - deg(Z)^2/d for the cycles of Proposition primd (Chern classes of N_{Z/X}).
Veronese surface: [Z]^2 = 4d^2 - 18d + 30.  P^1 x Q^k (k = 2: P^1 x P^1 x P^1): c(N) = (1+h)^{2k+4}/(c(T_{P^1 x Q^k})(1+dh)).
Balanced scrolls in a hyperplane H: N_{Z/X} = N_{Z/H} restricted plus O(1) minus O(d)."""
import sympy as sp
from fractions import Fraction
def p1_times_quadric(k, d):
    a, b = sp.symbols('a b')    # a: point class on P^1 pulled back (a^2=0), b: hyperplane of Q^k (int b^k = 2)
    h = a + b
    def tr(e):
        P = sp.Poly(sp.expand(e), a, b); return sum(c * a**i * b**j for (i, j), c in zip(P.monoms(), P.coeffs()) if i <= 1 and j <= k)
    def inv(e, order):
        x = sp.expand(e - 1); return tr(sum((-x) ** i for i in range(order + 1)))
    cT = tr((1 + 2 * a) * (1 + b) ** (k + 2) * inv(1 + 2 * b, k + 2))     # T_Q = (1+b)^{k+2}/(1+2b)
    cN = tr((1 + h) ** (2 * k + 4) * inv(cT, k + 2) * inv(1 + d * h, k + 2))
    P = sp.Poly(sp.expand(cN), a, b); top = P.coeff_monomial(a * b ** k)
    sq = 2 * top                                                             # int a b^k = 2
    deg = sp.Poly(sp.expand(h ** (k + 1)), a, b).coeff_monomial(a * b ** k) * 2
    return sq, deg
def veronese(d): return 4 * d * d - 18 * d + 30, 4
for nm, (sq, deg), d in [("v2(P2)", veronese(8), 8), ("v2(P2)", veronese(6), 6), ("P1xP1xP1", p1_times_quadric(2, 4), 4),
                         ("P1xP1xP1", p1_times_quadric(2, 5), 5), ("P1xQ3", p1_times_quadric(3, 4), 4), ("P1xQ4", p1_times_quadric(4, 3), 3)]:
    print(f"{nm} on degree {d}: deg Z = {deg}, [Z]^2 = {sq}, primitive square = {Fraction(int(sq)) - Fraction(int(deg)**2, d)}")
