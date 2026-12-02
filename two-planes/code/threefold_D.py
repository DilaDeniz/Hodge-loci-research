"""For smooth threefolds Z ⊂ X (cubic sixfold): Z^2 = c3(N_{Z/X}), D = (d^2 - 3 Z^2)/2 (b = 1), and the matching fourfold numbers
of a hyperplane section S ⊂ Y (cubic fourfold, after projection): S^2 = (d^2 + D)/3.  Also chi(N_{Z/X}) (= -expected codim of L_Z
when Z is rigid and unobstructed in X) via Hirzebruch-Riemann-Roch.  Target values: D_pt(lambda) = 8r^2 - 2r rr + 8 rr^2."""
import sympy as sp
from fractions import Fraction
def numbers(d, a, b, c, e1, e2, e3):
    # d=H^3, a=H^2 c1, b=H c1^2, c=H c2, e1=c1^3, e2=c1 c2 (=24 chi(O)), e3=c3
    Z2 = 17*d - 13*a + 5*(b - c) - e1 + 2*e2 - e3
    chiO = Fraction(e2, 24)
    chiN = Fraction(-19*d, 6) - Fraction(a, 4) + Fraction(5*(b + c), 12) + 25*chiO - Fraction(e1, 2) - Fraction(e3, 2)
    D = Fraction(d*d - 3*Z2, 2)
    return Z2, D, chiN
rows = []
# del Pezzo threefolds V_d (c1 = 2H, H c2 = 12, c1c2 = 24, e3 = euler)
for name, d, e in [("V3 cubic 3fold", 3, -6), ("V4", 4, 0), ("V5", 5, 4), ("V6=W flag", 6, 6), ("V6=P1^3", 6, 8), ("V7=Bl_pt P3", 7, 6), ("V8=v2(P3)", 8, 4)]:
    rows.append((name, d, *numbers(d, 2*d, 4*d, 12, 8*d, 24, e)))
# products P1 x S, S ⊂ P3 smooth of degree k, in Segre P1xP3 ⊂ P7 (H = A + Bb, A^2 = 0, A B^2 = k, B^3 = 0)
A, Bv = sp.symbols("A B")
def prod_P1_S(k):
    # c(T_Z) = (1+2A) * (1+B)^4/(1+kB) truncated; intersection: A*B^2 = k, others 0
    t = sp.symbols("t")
    cT = sp.series((1 + 2*A*t) * (1 + Bv*t)**4 / (1 + k*Bv*t), t, 0, 4).removeO()
    c = [sp.expand(cT.coeff(t, i)) for i in range(4)]
    H = A + Bv
    def num(expr):
        e = sp.expand(expr); P = sp.Poly(e, A, Bv); s = 0
        for (i, j), co in P.terms():
            if i == 1 and j == 2: s += co * k
        return s
    d = num(H**3); a = num(H**2*c[1]); b = num(H*c[1]**2); cc = num(H*c[2]); e1 = num(c[1]**3); e2 = num(c[1]*c[2]); e3 = num(c[3])
    return int(d), *numbers(int(d), int(a), int(b), int(cc), int(e1), int(e2), int(e3))
for k in (1, 2, 3, 4):
    rows.append((f"P1 x (deg {k} surface) ⊂ P1xP3", *prod_P1_S(k)))
# scrolls over P1 already: S(a1,a2,a3) degree 5 -> D=17 ; P(E) over P2 with c1=c, c2=n:  d = c^2-n
reps = {}
for r in range(-8, 9):
    for rr in range(-8, 9):
        from math import gcd
        if (r, rr) != (0, 0) and gcd(r, rr) == 1: reps.setdefault(8*r*r - 2*r*rr + 8*rr*rr, (r, rr))
print(f"{'Z':34s} {'d':>3s} {'Z^2':>5s} {'D':>7s} {'chi(N_Z/X)':>11s}  lambda")
for name, d, Z2, D, chiN in rows:
    lam = reps.get(int(D)) if D == int(D) else None
    print(f"{name:34s} {d:3d} {int(Z2):5d} {str(D):>7s} {str(chiN):>11s}  {lam if lam else '-'}")
print("D_pt values:", sorted(k for k in reps if k < 130))
