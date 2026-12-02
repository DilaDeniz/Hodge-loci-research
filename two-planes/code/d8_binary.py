# n = 8: conditions κ = 0 in coordinates where the pencil <q8,q9> = <s^2, u^2>, so J = e·su.
import sympy as sp
from math import comb
s, u = sp.symbols("s u")
c = sp.symbols("c0:4"); C = c[0]*s**3 + c[1]*s**2*u + c[2]*s*u**2 + c[3]*u**3
J = s * u
tv = lambda F, G, k: sp.expand(sum((-1)**i * comb(k, i) * sp.diff(F, s, k-i, u, i) * sp.diff(G, s, i, u, k-i) for i in range(k+1)))
W = lambda q: sp.expand(sp.Rational(1, 96) * tv(J, J, 2) * tv(C, q, 2) + sp.Rational(1, 240) * tv(tv(C, J, 1), tv(J, q, 1), 2))
for q in (s**2, u**2):
    w = sp.Poly(W(q), s, u)
    print("W0(", q, ") =", sp.factor(W(q)), "  coefficients:", [sp.factor(w.coeff_monomial(m)) for m in (s, u)])
# mixed adjugate T(A,B) = su-coefficient of adj(sA + uB)
A = sp.Matrix(3, 3, sp.symbols("a0:9")); Bm = sp.Matrix(3, 3, sp.symbols("b0:9"))
Mt = s*A + u*Bm
adjM = Mt.adjugate()
T = adjM.applyfunc(lambda e: sp.Poly(sp.expand(e), s, u).coeff_monomial(s*u))
print("T(A,B) entry (0,0):", T[0, 0])
