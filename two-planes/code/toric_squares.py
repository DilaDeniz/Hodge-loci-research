"""[Z]^2 = int_Z c_5(N_{Z/X}) and the primitive square [Z]^2 - deg^2/3 for toric fivefolds on a cubic tenfold."""
import sympy as sp
def inv(e, tr, order=6):
    x = sp.expand(e - 1); return tr(sp.expand(sum((-x) ** k for k in range(order + 1))))
def segre(a, b):
    h1, h2 = sp.symbols('h1 h2'); H = h1 + h2
    tr = lambda e: sum(c * h1**i * h2**j for (i, j), c in zip(sp.Poly(sp.expand(e), h1, h2).monoms(), sp.Poly(sp.expand(e), h1, h2).coeffs()) if i <= a and j <= b)
    cN = tr((1 + H)**12 * inv((1 + h1)**(a + 1), tr) * inv((1 + h2)**(b + 1), tr) * inv(1 + 3 * H, tr))
    top = h1**a * h2**b
    return sp.Poly(sp.expand(cN), h1, h2).coeff_monomial(top), sp.Poly(sp.expand(H**5), h1, h2).coeff_monomial(top)
def scroll(av):
    h, f = sp.symbols('h f'); A = sum(av)
    tr = lambda e: sum(c * h**i * f**j for (i, j), c in zip(sp.Poly(sp.expand(e), h, f).monoms(), sp.Poly(sp.expand(e), h, f).coeffs()) if j <= 1 and i + j <= 5)
    cT = tr((1 + 2 * f) * sp.prod([1 + h - a * f for a in av]))
    cN = tr((1 + h)**12 * inv(cT, tr) * inv(1 + 3 * h, tr))
    tot = 0
    for (i, j), c in zip(sp.Poly(sp.expand(cN), h, f).monoms(), sp.Poly(sp.expand(cN), h, f).coeffs()):
        if i + j == 5: tot += c if j == 1 else c * A
    return tot, A
for nm, (sq, deg) in [("Seg(P2xP3)", segre(2, 3)), ("Seg(P1xP4)", segre(1, 4)), ("S(1,1,1,1,2)", scroll([1, 1, 1, 1, 2])),
                      ("S(1,1,1,2,2)", scroll([1, 1, 1, 2, 2])), ("S(1,1,1,1,3)", scroll([1, 1, 1, 1, 3]))]:
    print(f"{nm}: deg {deg}, [Z]^2 = {sq}, primitive square = {sp.Rational(sq) - sp.Rational(deg * deg, 3)}")
