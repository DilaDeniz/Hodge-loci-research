"""Self-intersections for the Pfaffian block, by Chern roots on G(2,5) (exact).
 (P,   m=2): quintic del Pezzo surface G(2,5) cap P^5 in a cubic fourfold -> expect (25 + 14)/3 = 13
 (LP,  m=3): V_5 = G(2,5) cap P^6 in a cubic sixfold                     -> expect (25 - 28)/3 = -1
 (LLP, m=4): G(2,5) cap P^7 in a cubic eightfold                         -> expect (25 + 56)/3 = 27
 (DP,  m=4): Z~ = {x in G(2,5), A'(x)(s,t) = 0} in G(2,5) x P^1, map to a cubic eightfold; the image has 5 cone points,
             each contracted line contributes 2 to the self-intersection   -> expect (225 + 84)/3 = 103 = c_4(N_g) + 10
 general rule tested:  Z^2 = (z^2 + (-1)^m d)/3,  z = prod z_i, d = prod d_i,  (z,d) = (1,2), (3,6), (5,14) for L, D, P."""
import sympy as sp
t, a1, a2, s = sp.symbols('t a1 a2 s')
H = a1 + a2
def trunc(expr, d):
    e = sp.expand(expr.subs({a1: t * a1, a2: t * a2, s: t * s}))
    return sum(e.coeff(t, k) for k in range(d + 1)).subs(t, 1)
def inv(expr, d):
    u = sp.expand(expr - 1); out = 1; term = 1
    for _ in range(d):
        term = trunc(sp.expand(-term * u), d); out += term
    return sp.expand(out)
def part(expr, d):
    e = sp.expand(expr.subs({a1: t * a1, a2: t * a2, s: t * s}))
    return e.coeff(t, d).subs(t, 1)
def int_G25(expr):
    e = sp.Poly(sp.expand(-expr * (a1 - a2)**2), a1, a2)
    return e.coeff_monomial(a1**4 * a2**4) / 2
assert int_G25(H**6) == 5
def cTG(d): return trunc(((1 + a1) * (1 + a2))**5 * inv((1 + a1 - a2) * (1 + a2 - a1), d), d)
# linear sections of G(2,5):  codim c section in a cubic 2m-fold, m = 6 - c
for (c, m, name) in [(4, 2, "P  : quintic del Pezzo surface in a cubic fourfold (rule: (25 + 14)/3 = 13)"), (3, 3, "LP : V_5 in a cubic sixfold (rule: -1)"), (2, 4, "LLP: G(2,5) cap P^7 in a cubic eightfold (rule: 27)")]:
    cTZ = trunc(cTG(m) * inv((1 + H)**c, m), m)
    cTX = trunc((1 + H)**(2 * m + 2) * inv(1 + 3 * H, m), m)
    cN = trunc(cTX * inv(cTZ, m), m)
    print(f"{name}: degree {int_G25(H**(6 - c) * H**c)}, Z^2 = {int_G25(part(cN, m) * H**c)}")
# DP: Z~ in G(2,5) x P^1, zero locus of O(H + s)^3
m = 4
cTZ = trunc(cTG(m) * (1 + s)**2 * inv((1 + H + s)**3, m), m)
cTX = trunc((1 + H)**10 * inv(1 + 3 * H, m), m)
cN = trunc(cTX * inv(cTZ, m), m)
def int_GP(expr):
    e = sp.Poly(sp.expand(expr * (H + s)**3), s)
    return int_G25(e.coeff_monomial(s))
print(f"DP : degree {int_GP(H**4)}, c_4(N_g) = {int_GP(part(cN, 4))}, plus 2 per contracted line (5 lines): {int_GP(part(cN, 4)) + 10}   (rule: 103)")
