# Symbolic check of the binary identities behind the n = 8 localisation proof (conventions of exact_n8_identity.py)
import sympy as sp
from math import comb
s, u, t1, t2, a = sp.symbols("s u t1 t2 a")
c = sp.symbols("c0:4"); b = sp.symbols("b0:3"); pp = sp.symbols("p0:3")
q8 = a * (s - t1 * u) * (s - t2 * u)
q9 = b[0] * s**2 + b[1] * s * u + b[2] * u**2
C = c[0] * s**3 + c[1] * s**2 * u + c[2] * s * u**2 + c[3] * u**3
P = pp[0] * s**2 + pp[1] * s * u + pp[2] * u**2
J = sp.expand(sp.diff(q8, s) * sp.diff(q9, u) - sp.diff(q8, u) * sp.diff(q9, s))
cf = lambda F, d: [sp.Poly(sp.expand(F), s, u).coeff_monomial(s**(d - k) * u**k) for k in range(d + 1)]
def pair(F, G, d):
    x, y = cf(F, d), cf(G, d)
    return sum(sp.Rational((-1) ** k, comb(d, k)) * x[k] * y[d - k] for k in range(d + 1))
A_, B_, C_ = cf(J, 2); disc = B_**2 - 4 * A_ * C_
tv = lambda F, G, k: sp.expand(sum((-1) ** i * comb(k, i) * sp.diff(F, s, k - i, u, i) * sp.diff(G, s, i, u, k - i) for i in range(k + 1)))
W = lambda q: sp.expand(sp.Rational(1, 96) * tv(J, J, 2) * tv(C, q, 2) + sp.Rational(1, 240) * tv(tv(C, J, 1), tv(J, q, 1), 2))
rho8 = sp.diff(q8, s)            # ρ8 = ∂_s q8 / u at the representative (t, 1)
def rootsum(expr):               # Σ over the roots (t_k, 1) of q8
    return sum(expr.subs({s: tk, u: 1}) for tk in (t1, t2))
R = sp.simplify(rootsum(P / (q9 * rho8)))
r = sp.simplify(R / pair(J, P, 2))
print("(B1) R(P) / <J,P> =", sp.factor(r), "   equals -8/disc(J):", sp.simplify(r + 8 / disc) == 0)
for m, name in ((s, "x6"), (u, "x7")):
    S8 = rootsum(m * C / (q9**2 * rho8))
    lhs = -disc**2 * S8 / 320
    rhs = pair(W(q8), m, 1)
    print(f"(B2) κ_(x9 {name}) = -disc(J)^2/320 · Σ_(q8=0) m C/(q9^2 ρ8)  equals <W(q8), m>:", sp.simplify(lhs - rhs) == 0)
    # x8 components: points = roots of q9, weights with the opposite sign
# x8 components: the points are the roots of q9 and the weights carry the opposite sign
t3, t4, bb = sp.symbols("t3 t4 bb"); e = sp.symbols("e0:3")
q9f = bb * (s - t3 * u) * (s - t4 * u); q8g = e[0] * s**2 + e[1] * s * u + e[2] * u**2
Jx = sp.expand(sp.diff(q8g, s) * sp.diff(q9f, u) - sp.diff(q8g, u) * sp.diff(q9f, s))
Ax, Bx, Cx = cf(Jx, 2); dx = Bx**2 - 4 * Ax * Cx
Wx = lambda q: sp.expand(sp.Rational(1, 96) * tv(Jx, Jx, 2) * tv(C, q, 2) + sp.Rational(1, 240) * tv(tv(C, Jx, 1), tv(Jx, q, 1), 2))
rho9 = sp.diff(q9f, s)
for m, name in ((s, "x6"), (u, "x7")):
    S9 = sum((m * C / (q8g**2 * rho9)).subs({s: tk, u: 1}) for tk in (t3, t4))
    print(f"(B3) κ_(x8 {name}) = disc(J)^2/320 · Σ_(q9=0) m C/(q8^2 ρ9)  equals -<W(q9), m>:", sp.simplify(dx**2 * S9 / 320 + pair(Wx(q9f), m, 1)) == 0)
