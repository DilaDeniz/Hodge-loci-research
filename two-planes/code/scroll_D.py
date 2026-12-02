"""Threefolds Z ⊂ P^7 lying on a cubic sixfold X: self-intersection Z^2 = c3(N_{Z/X}), lattice discriminant
D = (d^2 - 3 Z^2)/(2 b^2), and the expected codimension of L_Z = {X ⊃ Z} = h^0(O_Z(3)) - dim Hilb (rigid case).
Scrolls P(E) over P^1, E = O(a1)+O(a2)+O(a3), embedded by O(1) (h^0 = Σ(a_i+1))."""
import sympy as sp
H, F = sp.symbols("H F")
def reduce(expr, e):            # Chow ring of P(E) over P^1:  F^2 = 0,  H^3 = e H^2 F,  H^2 F = 1
    expr = sp.expand(expr)
    P = sp.Poly(expr, H, F); out = 0
    for (i, j), c in P.terms():
        if j >= 2: continue
        if i + j != 3: continue
        out += c * (e if j == 0 else 1)
    return out
def scroll(a):
    e = sum(a)
    cT = sp.expand(sp.prod([1 + H - ai * F for ai in a]) * (1 + 2 * F))
    # c(N_{Z/X}) = (1+H)^8 / ((1+3H) c(T_Z)) truncated at degree 3
    t = sp.symbols("t")
    cTt = sp.expand(cT.subs({H: t * H, F: t * F}))
    ser = sp.series((1 + t * H) ** 8 / ((1 + 3 * t * H) * cTt), t, 0, 4).removeO()
    c3N = reduce(ser.coeff(t, 3), e)
    d = e
    h0_3 = sum(sp.binomial(3 * 1 + 0, 0) * 0 for _ in a)  # placeholder
    # h^0(O_Z(3H)) = h^0(P^1, Sym^3 E) = Σ_{i<=j<=k} (a_i+a_j+a_k+1)
    import itertools
    h3 = sum(a[i] + a[j] + a[k] + 1 for i, j, k in itertools.combinations_with_replacement(range(3), 3))
    # dim Aut(P(E) -> P^1) = 3 + Σ_{i,j} h^0(O(a_j - a_i)) - 1
    autE = sum(max(aj - ai + 1, 0) for ai in a for aj in a) - 1
    hilb = 63 - (3 + autE)
    Dnum = d * d - 3 * c3N
    return d, c3N, Dnum, h3, hilb, h3 - hilb
for a in [(1, 2, 2), (1, 1, 3), (0, 2, 3), (0, 1, 4), (1, 1, 2), (1, 1, 1)]:
    d, z2, Dn, h3, hilb, cod = scroll(a)
    n = sum(ai + 1 for ai in a) - 1
    print(f"S{a}: spans P^{n}, deg {d}, Z^2 = {z2}, d^2-3Z^2 = {Dn} (=2Db^2), h0(O(3)) = {h3}, dim Hilb = {hilb}, expected codim L_Z = {cod}")
reps = {}
for r in range(-8, 9):
    for rr in range(-8, 9):
        if (r, rr) != (0, 0) and sp.gcd(r, rr) == 1:
            reps.setdefault(8*r*r - 2*r*rr + 8*rr*rr, []).append((r, rr))
print({k: v[:2] for k, v in sorted(reps.items()) if k <= 120})
