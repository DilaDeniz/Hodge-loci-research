"""Universal syzygy ring U_Z = C[z, lambda]/N_Z, N_Z = I(Z) + I_1(sum lambda_i grad q_i), for Z in P^{2m+1} with
quadratic ideal (q_1..q_r).  B = C[Z]/(J_f|_Z) is the specialisation lambda -> Lambda(z) (forms of degree e = d-2).
When U_Z is Cohen-Macaulay of grade 2m+2, the last module of its bigraded minimal resolution gives the socle of B:
a generator of bidegree (a, b) (z-degree a, lambda-degree b) gives a socle element of degree a + b e - (2m+2).
The period functional uses the one of degree sigma; the others are the kernel of B -> A.
usage: python3 univ_socle.py Ver|P1Q2|P1Q3|S122"""
import sys
from sage.all__sagemath_singular import GF, PolynomialRing, matrix, TermOrder
sys.path.insert(0, '.')
from cyc_sing import veronese_surface, p1_times_quadric, scroll_ideal
case = sys.argv[1]
spec = {"Ver": (2, veronese_surface), "P1Q2": (3, p1_times_quadric(2)), "P1Q3": (4, p1_times_quadric(3)),
        "S122": (3, scroll_ideal([1, 2, 2])), "S22": (2, scroll_ideal([2, 2]))}
m, gfn = spec[case]; N = 2 * m + 2
R0 = PolynomialRing(GF(32003), 'z', N)
Q = gfn(R0); r = len(Q)
R = PolynomialRing(GF(32003), ['z%d' % i for i in range(N)] + ['l%d' % i for i in range(r)], order='degrevlex')
z = R.gens()[:N]; l = R.gens()[N:]
phi = R0.hom(list(z), R)
q = [phi(x) for x in Q]
f = sum(li * qi for li, qi in zip(l, q))
NZ = R.ideal(q + [f.derivative(v) for v in z])
print(case, "r =", r, "dim U =", NZ.dimension(), "(expected r =", r, ")", flush=True)
degs = [(1, 0)] * N + [(0, 1)] * r
F = NZ.graded_free_resolution(degrees=degs)
print(F, flush=True)
L = len([k for k in range(1, 4 * N) if F.shifts(k)])
last = F.shifts(L)
print("length", L, "last module shifts (z-degree, lambda-degree):", last, flush=True)
for (a, b) in last:
    a, b = -a, -b
    print(f"   generator ({a},{b}) -> socle element of B in degree {a} - {N} + {b} e = {a - N} + {b}e", flush=True)
