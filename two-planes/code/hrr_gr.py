"""Independent check of Hodge numbers of complete intersections X = Gr(2,n) cap V(f_1..f_c) by Hirzebruch-Riemann-Roch.
chi_y(X) = int_G prod_{T_G} Q_y * prod_i (d_i h)/Q_y(d_i h),  Q_y(a) = a(1 + y e^{-a})/(1 - e^{-a}).
In K-theory T_G = S^* (x) C^n - S^* (x) S, so with x1, x2 the Chern roots of S^*:
   prod_{T_G} Q_y = (Q_y(x1) Q_y(x2))^n / ((1+y)^2 Q_y(x1-x2) Q_y(x2-x1)).
int_G f = (1/2)[x1^{n-1} x2^{n-1}] f (x1-x2)^2, up to the sign fixed by deg Gr(2,n) > 0.
Off the middle row h^{p,q}(X) = h^{p,q}(G) (Lefschetz and Poincare duality), so chi(Omega^p_X) gives the middle row.
usage: python3 hrr_gr.py n d1,d2,..."""
import sys
import sympy as sp
n = int(sys.argv[1]); ds = [int(a) for a in sys.argv[2].split(",") if a]
x1, x2, y, t = sp.symbols('x1 x2 y t')
N = 2 * (n - 2); dimX = N - len(ds)
Qs = sp.series(t * (1 + y * sp.exp(-t)) / (1 - sp.exp(-t)), t, 0, N + 1).removeO()
iQs = sp.series((1 - sp.exp(-t)) / (t * (1 + y * sp.exp(-t))), t, 0, N + 1).removeO()
qc = [sp.expand(Qs.coeff(t, k)) for k in range(N + 1)]
iqc = [sp.expand(iQs.coeff(t, k)) for k in range(N + 1)]
def tr(e):
    P = sp.Poly(sp.expand(e), x1, x2)
    return sp.Poly.from_dict({m: c for m, c in P.as_dict().items() if sum(m) <= N}, x1, x2) if P.as_dict() else sp.Poly(0, x1, x2)
def ser(coeffs, arg):
    return tr(sum(c * arg ** k for k, c in enumerate(coeffs)))
def mul(a, b): return tr((a * b).as_expr())
A = mul(ser(qc, x1), ser(qc, x2))
An = sp.Poly(1, x1, x2)
for _ in range(n): An = mul(An, A)
Bv = mul(ser(iqc, x1 - x2), ser(iqc, x2 - x1))
tot = mul(An, Bv)
h = x1 + x2
for d in ds:
    tot = mul(tot, mul(ser(iqc, d * h), sp.Poly(d * h, x1, x2)))
tot = sp.expand(tot.as_expr() / (1 + y) ** 2)
def integrate(f):
    g = sp.expand(f * (x1 - x2) ** 2)
    return sp.Poly(g, x1, x2).coeff_monomial(x1 ** (n - 1) * x2 ** (n - 1)) / 2
deg = integrate(h ** N); sign = 1 if deg > 0 else -1
chi_y = sp.cancel(sp.together(sign * integrate(tot)))
coeffs = sp.Poly(sp.expand(chi_y), y).all_coeffs()[::-1]
coeffs += [0] * (dimX + 1 - len(coeffs))
def hpp(p): return sum(1 for a in range(0, n - 1) for b in range(0, a + 1) if a + b == p)
out = []
for p in range(dimX + 1):
    q = dimX - p
    if 2 * p == dimX: out.append(((p, q), (-1) ** q * coeffs[p]))
    else: out.append(((p, q), (-1) ** q * (coeffs[p] - (-1) ** p * hpp(min(p, dimX - p)))))
print(f"Gr(2,{n}) cap ({sys.argv[2]}): dim {dimX}, chi_y = {coeffs}; middle row " + ", ".join(f"h^{{{p},{q}}}={v}" for (p, q), v in out))
