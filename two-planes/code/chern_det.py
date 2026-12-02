"""Self-intersection in a cubic 2m-fold of linear determinantal m-folds, via Chern roots (exact).
(a) T(p x q, corank 1 in the columns):  T~ in P^N x P^(q-1), zero locus of O(1,1)^p,   p = q + 3 (N = 7) ...
(b) T(4x4, rank <= 2):                 T~ in P^N x G(2,4), zero locus of (U^* (H))^4.
Prints degree, Z^2 and D := (d^2 - 3 Z^2)/2  (so that 3 Z^2 = d^2 - 2 D)."""
import sympy as sp
t, H, a1, a2 = sp.symbols('t H a1 a2')
def trunc(expr, d):
    """terms of total degree <= d in (H, a1, a2)"""
    e = sp.expand(expr.subs({H: t * H, a1: t * a1, a2: t * a2}))
    return sum(e.coeff(t, k) for k in range(d + 1)).subs(t, 1)
def inv(expr, d):
    u = sp.expand(expr - 1); out = 1; term = 1
    for _ in range(d):
        term = trunc(sp.expand(-term * u), d); out += term
    return sp.expand(out)
def part(expr, d):
    e = sp.expand(expr.subs({H: t * H, a1: t * a1, a2: t * a2}))
    return e.coeff(t, d).subs(t, 1)
def int_G24(expr):
    e = sp.Poly(sp.expand(-expr * (a1 - a2)**2), a1, a2)
    return e.coeff_monomial(a1**3 * a2**3) / 2
def report(name, d, Z2):
    D = sp.Rational(d * d - 3 * Z2, 2)
    print(f"{name}: degree {d}, Z^2 = {Z2}, d^2/3 = {sp.Rational(d*d,3)}, primitive self-intersection {Z2 - sp.Rational(d*d,3)}, D = {D}")
# (b) 4x4, rank <= 2, in P^7 (threefold in a cubic sixfold) and in P^8 (fourfold in a hyperplane section of an eightfold)
for (N, dimX) in [(7, 6), (8, 8)]:
    m = dimX // 2
    cE = ((1 + a1 + H) * (1 + a2 + H))**4
    ctop = ((a1 + H) * (a2 + H))**4
    cTG = trunc(((1 + a1) * (1 + a2))**4 * inv((1 + a1 - a2) * (1 + a2 - a1), m), m)
    cTP = (1 + H)**(N + 1)
    cTX = trunc((1 + H)**(dimX + 2) * inv(1 + 3 * H, m), m)
    cTT = trunc(cTP * cTG * inv(trunc(cE, m), m), m)
    cN = trunc(cTX * inv(cTT, m), m)
    top = part(cN, m)
    def integ(e):
        e = sp.Poly(sp.expand(e * ctop), H)
        return int_G24(e.coeff_monomial(H**N))
    d = integ(H**m); Z2 = integ(top)
    report(f"4x4 rank<=2 in P^{N}, cubic {dimX}-fold", int(d), Z2)
    if N == 7:
        # Chern numbers of T for the record
        c = [part(cTT, k) for k in range(4)]
        print("   H^3, H^2c1, Hc1^2, Hc2, c1^3, c1c2, c3 =", [integ(e) for e in (H**3, H**2*c[1], H*c[1]**2, H*c[2], c[1]**3, c[1]*c[2], c[3])])
