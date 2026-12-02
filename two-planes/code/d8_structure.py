# n = 8: structure of D8 = {κ = 0} from the closed formula of Theorem E (exact symbolic computation)
import sympy as sp, random
from math import comb
s, u = sp.symbols("s u")
m6 = sp.symbols("m6_0:9"); m7 = sp.symbols("m7_0:9"); a = sp.symbols("a0:3"); b = sp.symbols("b0:3")
M = sp.Matrix(3, 3, lambda i, j: m6[3*i+j]*s + m7[3*i+j]*u)
q8 = a[0]*s**2 + a[1]*s*u + a[2]*u**2; q9 = b[0]*s**2 + b[1]*s*u + b[2]*u**2
J = sp.expand(sp.diff(q8, s)*sp.diff(q9, u) - sp.diff(q8, u)*sp.diff(q9, s))
cf = lambda F, d: [sp.Poly(sp.expand(F), s, u).coeff_monomial(s**(d-k)*u**k) for k in range(d+1)]
def pair(F, G, d):
    x, y = cf(F, d), cf(G, d); return sum(sp.Rational((-1)**k, comb(d, k))*x[k]*y[d-k] for k in range(d+1))
A_, B_, C_ = cf(J, 2); disc = sp.expand(B_**2 - 4*A_*C_)
res = sp.resultant(q8.subs(u, 1), q9.subs(u, 1), s)
print("(S1) disc(J) / Res(q8, q9) =", sp.factor(sp.simplify(disc / res)))
tv = lambda F, G, k: sp.expand(sum((-1)**i*comb(k, i)*sp.diff(F, s, k-i, u, i)*sp.diff(G, s, i, u, k-i) for i in range(k+1)))
C = sp.expand(M.det()); adj = M.adjugate()
W = lambda q: sp.expand(sp.Rational(1, 96)*tv(J, J, 2)*tv(C, q, 2) + sp.Rational(1, 240)*tv(tv(C, J, 1), tv(J, q, 1), 2))
lp = lambda V, m: (-sp.Poly(V, s, u).coeff_monomial(u) if m == 6 else sp.Poly(V, s, u).coeff_monomial(s))
kap = [-sp.Rational(1, 40)*disc*pair(J, adj[j, i], 2) for i in range(3) for j in range(3)]
kap += [-lp(W(q9), m) for m in (6, 7)] + [lp(W(q8), m) for m in (6, 7)]
vars_ = list(m6) + list(m7) + list(a) + list(b)
Jac = sp.Matrix([[sp.diff(k, v) for v in vars_] for k in kap])
# a rational point of D8 of kernel type, in coordinates with J ∝ su (a1 = b1 = 0)
random.seed(3); ri = lambda: sp.Rational(random.randint(-5, 5))
def kernel_point():
    N7 = [[ri() for _ in range(2)] for _ in range(3)]
    n6 = sp.symbols("n0:6"); N6 = [[n6[2*r+c] for c in range(2)] for r in range(3)]
    eqs = []
    for r1, r2 in [(0, 1), (0, 2), (1, 2)]:
        eqs.append(N6[r1][0]*N7[r2][1] + N7[r1][0]*N6[r2][1] - N6[r1][1]*N7[r2][0] - N7[r1][1]*N6[r2][0])
    sol = list(sp.linsolve(eqs, list(n6)))[0]
    free = sorted(set().union(*[sp.sympify(x).free_symbols for x in sol]), key=str)
    rnd = {v: ri() for v in free}
    vals6 = [sp.sympify(x).subs(rnd) for x in sol]
    N6v = [[vals6[2*r+c] for c in range(2)] for r in range(3)]
    G = sp.Matrix(3, 3, lambda i, j: ri())
    while G.det() == 0: G = sp.Matrix(3, 3, lambda i, j: ri())
    M6 = sp.Matrix([[N6v[r][0], N6v[r][1], 0] for r in range(3)])*G
    M7 = sp.Matrix([[N7[r][0], N7[r][1], 0] for r in range(3)])*G
    pt = {m6[k]: M6[k//3, k % 3] for k in range(9)}
    pt.update({m7[k]: M7[k//3, k % 3] for k in range(9)})
    pt.update({a[0]: ri() or 1, a[1]: 0, a[2]: ri() or 2, b[0]: ri() or 3, b[1]: 0, b[2]: ri() or -1})
    return pt
for trial in range(3):
    pt = kernel_point()
    vals = [sp.simplify(k.subs(pt)) for k in kap]
    print(f"(S2) kernel-type point {trial}: all 13 components of κ vanish: {all(v == 0 for v in vals)};"
          f"  rank of the Jacobian of κ (24 binary coordinates) = {Jac.subs(pt).rank()}")
# (S3) the general point of {C ≡ 0, adj M ⊥ J} of kernel type also has a common cokernel: rank [M6 | M7] = 2
for trial in range(3):
    pt = kernel_point()
    M6v = sp.Matrix(3, 3, lambda i, j: pt[m6[3*i+j]]); M7v = sp.Matrix(3, 3, lambda i, j: pt[m7[3*i+j]])
    print(f"(S3) point {trial}: rank [M6 M7] = {M6v.row_join(M7v).rank()} (common cokernel iff 2),"
          f" rank [M6; M7] = {M6v.col_join(M7v).rank()} (common kernel iff 2)")
# (S4) conversely, kernel + cokernel + det N' apolar to J  =>  κ = 0 (here N' = 2x2 pencil, J = su)
n = sp.symbols("p0:8"); Np = sp.Matrix(2, 2, lambda i, j: n[2*(2*i+j)]*s + n[2*(2*i+j)+1]*u)
cond = sp.Poly(sp.expand(Np.det()), s, u).coeff_monomial(s*u)
sol = sp.solve(cond, n[0], dict=True)[0]
G1 = sp.Matrix(3, 3, lambda i, j: random.randint(-4, 4)); G2 = sp.Matrix(3, 3, lambda i, j: random.randint(-4, 4))
while G1.det() == 0 or G2.det() == 0:
    G1 = sp.Matrix(3, 3, lambda i, j: random.randint(-4, 4)); G2 = sp.Matrix(3, 3, lambda i, j: random.randint(-4, 4))
Mbig = G1 * sp.diag(Np.subs(sol), 0) * G2
pt = {}
for k in range(9):
    e = sp.Poly(sp.expand(Mbig[k//3, k % 3]), s, u)
    pt[m6[k]] = e.coeff_monomial(s); pt[m7[k]] = e.coeff_monomial(u)
pt.update({a[0]: 2, a[1]: 0, a[2]: -3, b[0]: 1, b[1]: 0, b[2]: 5})
print("(S4) kernel + cokernel + det N' ⊥ J (symbolic in the remaining entries) => all 13 components of κ vanish:",
      all(sp.simplify(sp.expand(k.subs(pt))) == 0 for k in kap))
