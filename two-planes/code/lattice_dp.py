"""Which smooth threefolds Z can represent δ = rΠ1 + řΠ2 (mod h^3) on a cubic sixfold?
Lattice <h^3, δ>:  h^3·h^3 = 3, h^3·Π = 1, Π^2 = -5 (normal bundle), Π1·Π2 = 1  ->  disc = -2D,  D = 8r^2 - 2rř + 8ř^2
(D = Hassett discriminant of the matching cubic-fourfold class).  For Z = a h^3 + b δ of degree d:  3 Z^2 = d^2 - 2D b^2.
Z^2 = c3(N_{Z/X}) = [ (1+H)^8 / ((1+3H) c(T_Z)) ]_3   (Z ⊂ P^7 ⊃ X).  Del Pezzo threefolds: c1 = 2H, H·c2 = 12, c3 = e(Z)."""
import sympy as sp
H, c1, c2, c3 = sp.symbols("H c1 c2 c3")
def self_int(deg, Hc1sq_terms):
    pass
# generic formula Z^2 = 17H^3 - 13H^2c1 + 5H(c1^2 - c2) - c1^3 + 2c1c2 - c3, evaluated with intersection numbers
def Z2(H3, H2c1, Hc1c1, Hc2, c1c1c1, c1c2, c3v):
    return 17*H3 - 13*H2c1 + 5*(Hc1c1 - Hc2) - c1c1c1 + 2*c1c2 - c3v
# check the generic formula by series expansion for P^3 (c(T) = (1+H)^4)
t = sp.symbols("t")
ser = sp.series((1+t)**8 / ((1+3*t)*(1+t)**4), t, 0, 4).removeO()
print("check 3-plane: series coefficient", ser.coeff(t, 3), " formula", Z2(1, 4, 16, 6, 64, 24, 4))
table = {   # name: (degree d = H^3, Euler number e, spans)
    "3-plane": None,
    "V3 cubic 3fold": (3, -6), "V4 = Q∩Q' ⊂ P^5": (4, 0), "V5 = G(2,5)∩P^6": (5, 4),
    "P1xP1xP1 ⊂ P^7": (6, 8), "W = F(1,2;3) ⊂ P^7": (6, 6),
}
def D_of(d, z2):
    return sp.Rational(d*d - 3*z2, 2)
reps = {}
for r in range(-6, 7):
    for rr in range(-6, 7):
        if (r, rr) != (0, 0) and sp.gcd(r, rr) == 1:
            reps.setdefault(8*r*r - 2*r*rr + 8*rr*rr, (r, rr))
print(f"{'threefold':22s} d  Z^2   D   (r,ř) with D = 8r²−2rř+8ř²")
print(f"{'3-plane':22s} 1  {-5:4d}  {D_of(1,-5)}  {reps.get(int(D_of(1,-5)))}")
for name, (d, e) in list(table.items())[1:]:
    z2 = 3*d - 12 - e            # del Pezzo: Z^2 = 3d - 12 - e
    D = D_of(d, z2)
    print(f"{name:22s} {d}  {z2:4d}  {D}  {reps.get(int(D)) if D == int(D) else 'non-integer'}")
