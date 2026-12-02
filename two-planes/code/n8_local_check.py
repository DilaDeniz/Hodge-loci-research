"""n = 8: the steps of the localisation proof of Theorem E, checked exactly mod p at random cubic eightfolds.
D1 = det(L_ij|Π1), D2 = det(L_ij|Π2) (cubics on the planes), r = -8/disc(J), ε1 = 1, ε2 = -1:
 (i)   φ1(P D1) = ε1 r <J,P|ℓ>,  φ2(P D2) = ε2 r <J,P|ℓ>          for all P in S_2   (so E_j|Π_j = c_j D_j, c_j = 1/(ε_j r))
 (ii)  ψ1(x9 m D1^2) = -64 <W(q8),m>/disc^2,  ψ1(x8 m D1^2) = 64 <W(q9),m>/disc^2   (m = x6, x7)
 (iii) ψ1(x_i x_{3+j} D1^2) = -(8/5) <J, adj M_{ji}> / disc
 (iv)  ψ2(x_i x_{3+j} E D2) = 0 for E in the Artinian Gorenstein ideal of Π2 (here E = x6 Q8 and E = x_0 h'_1)
usage: python3 n8_local_check.py PRIME SEED"""
import sys
src = open("exact_n8_identity.py").read()
g = {"__name__": "n8"}
exec(compile(src, "exact_n8_identity.py", "exec"), g)
p, B, IDX, U, add, pmul, padd, N = g["p"], g["B"], g["IDX"], g["U"], g["add"], g["pmul"], g["padd"], g["N"]
phi, psis, L, Q8, Q9, h2 = g["phi"], g["psis"], g["L"], g["Q8"], g["Q9"], g["h2"]
sp, s, u, pair, W, disc, Jb, adj, modp, inv = g["sp"], g["s"], g["u"], g["pair"], g["W"], g["disc"], g["Jb"], g["adj"], g["modp"], g["inv"]
det_poly = g["det_poly"]
def restrict(P, kill):
    return {e: c for e, c in P.items() if all(e[v] == 0 for v in kill)}
D1 = det_poly([[restrict(L[i][j], (0, 1, 2, 8, 9)) for j in range(3)] for i in range(3)])
D2 = det_poly([[restrict(L[i][j], (3, 4, 5, 8, 9)) for j in range(3)] for i in range(3)])
def phival(j, poly):
    return sum(int(phi[j][IDX[5][e]]) * c for e, c in poly.items() if sum(e) == 5) % p
def psival(j, poly):
    return sum(psis[j].get(e, 0) * c for e, c in poly.items()) % p
def onl(P):        # P|ℓ as a binary form in s = x6, u = x7
    return sum(c * s**e[6] * u**e[7] for e, c in P.items() if all(e[v] == 0 for v in range(N) if v not in (6, 7)))
r = sp.Rational(-8) / disc
ok_i = True
for P in B[2]:
    Pd = {P: 1}; jp = pair(Jb, onl(Pd), 2)
    ok_i &= phival(0, pmul(Pd, D1)) == modp(r * jp)
    ok_i &= phival(1, pmul(Pd, D2)) == modp(-r * jp)
print(f"(i)   φ1(P D1) = r<J,P|ℓ> and φ2(P D2) = -r<J,P|ℓ> for all {len(B[2])} monomials P in S_2: {ok_i}")
D1sq = pmul(D1, D1)
ok_ii = True
for m in (6, 7):
    mm = s if m == 6 else u
    lhs9 = psival(0, pmul({add(U(9), U(m)): 1}, D1sq)); rhs9 = modp(-64 * pair(W(g["q8"]), mm, 1) / disc**2)
    lhs8 = psival(0, pmul({add(U(8), U(m)): 1}, D1sq)); rhs8 = modp(64 * pair(W(g["q9"]), mm, 1) / disc**2)
    ok_ii &= (lhs9 == rhs9) and (lhs8 == rhs8)
print(f"(ii)  ψ1(x9 m D1²) and ψ1(x8 m D1²) for m = x6, x7: {ok_ii}")
ok_iii = True
for i in range(3):
    for j in range(3):
        lhs = psival(0, pmul({add(U(i), U(3 + j)): 1}, D1sq))
        ok_iii &= lhs == modp(-sp.Rational(8, 5) * pair(Jb, adj[j, i], 2) / disc)
print(f"(iii) ψ1(x_i x_(3+j) D1²) = -(8/5)<J, adj M_ji>/disc for all 9 (i,j): {ok_iii}")
ok_iv = True
for E in (pmul({U(6): 1}, Q8), pmul({U(0): 1}, h2[1])):
    ED2 = pmul(E, D2)
    for i in range(3):
        for j in range(3):
            ok_iv &= psival(1, pmul({add(U(i), U(3 + j)): 1}, ED2)) == 0
print(f"(iv)  ψ2(x_i x_(3+j) E D2) = 0 for E in the AG ideal of Π2: {ok_iv}")
