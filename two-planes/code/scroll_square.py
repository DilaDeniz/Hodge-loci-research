"""Self-intersection [S]^2 = int_S c_m(N_{S/X}) for S = P(E), E = O(1)^{m-2} + O(2)^2, on a cubic 2m-fold X.
Chow ring of S: Z[xi, F]/(F^2, xi^m - (m+2) xi^{m-1} F); int xi^{m-1} F = 1, int xi^m = m+2.
c(N_{S/X}) = (1+xi)^{2m+2} / ((1+xi-F)^{m-2} (1+xi-2F)^2 (1+2F) (1+3xi))."""
import sympy as sp
x, F = sp.symbols('x F')
def trunc(e, m):
    e = sp.expand(e); out = 0
    for (a, b), c in sp.Poly(e, x, F).terms():
        if b <= 1 and a + b <= m: out += c * x**a * F**b
    return out
def inv(e, m):
    # 1/e for e = 1 + nilpotent, truncated
    u = sp.expand(e - 1); s = 1; p = 1
    for _ in range(m + 1):
        p = trunc(p * (-u), m); s += p
    return trunc(s, m)
for m in range(2, 8):
    num = trunc((1 + x)**(2*m + 2), m)
    den = trunc((1 + x - F)**(m - 2) * (1 + x - 2*F)**2 * (1 + 2*F) * (1 + 3*x), m)
    c = trunc(num * inv(den, m), m)
    top = sp.Poly(c, x, F)
    a = top.coeff_monomial(x**m); b = top.coeff_monomial(x**(m - 1) * F)
    sq = a * (m + 2) + b
    print(f"m={m}: [S]^2 = {sq}, deg S = {m+2}, primitive square [S]^2 - (m+2)^2/3 = {sp.Rational(sq) - sp.Rational((m+2)**2, 3)}")
