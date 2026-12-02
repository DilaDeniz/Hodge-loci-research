"""Checks for the scroll series in degree d (logs 189):
 (1) A = specialisation of C[V_n] with weights (1, d-2) is palindromic of degree sigma (socle degree e(n-1));
 (2) dim A = (-1)^m d [S_m]^2_prim, with [S_m]^2_prim = -((1-d)^{m+1}((m+2)d^2-2(m+1)d-2)+2)/d^3 (never 0);
 (3) HS_A has no factorisation into two palindromic polynomials with nonnegative coefficients and constant term 1,
     so the algebra is not a tensor product and the family is not a join or block family (level >= 4);
 (4) codim = [t^d] HS_A = h^0(O_S(d)) - 3m^2 - 8m - 1 (dim gl_{2m+2} minus dim of the stabiliser of S, m >= 3)."""
import sys, sympy as sp
from fractions import Fraction
from math import comb
from scroll_degree_d import hilbA

def prim(d, m):
    x = (1 - d) ** (m + 1)
    return Fraction(-(x * ((m + 2) * d * d - 2 * (m + 1) * d - 2) + 2), d ** 3)

def h0(d, m):
    return sum(comb(a + m - 3, m - 3) * (d - a + 1) * (2 * d - a + 1) for a in range(d + 1)) if m >= 3 else (d + 1) * (2 * d + 1)

def tensor_factors(A):
    t = sp.symbols('t'); P = sp.Poly(sum(c * t**i for i, c in enumerate(A)), t)
    facs = [f for f, e in sp.factor_list(P)[1] for _ in range(e)]
    # try all sub-products: a tensor factor must have constant term 1, nonnegative coefficients and be palindromic
    import itertools
    found = []
    for r in range(1, len(facs)):
        for sub in itertools.combinations(range(len(facs)), r):
            Q = sp.Poly(1, t)
            for i in sub: Q = Q * facs[i]
            c = Q.all_coeffs()[::-1]
            if c[0] < 0: c = [-x for x in c]
            if c[0] == 1 and all(x >= 0 for x in c) and c == c[::-1] and len(c) > 1:
                R = sp.div(P, sp.Poly(c[::-1], t))[0].all_coeffs()[::-1]
                if all(x >= 0 for x in R) and R == R[::-1]: found.append((c, R))
    return found

if __name__ == "__main__":
    dmax, mmax = int(sys.argv[1]), int(sys.argv[2])
    for d in range(3, dmax + 1):
        for m in range(2, mmax + 1):
            sigma = (d - 2) * (m + 1)
            if sigma < 2 * d: continue          # level <= 2
            if (d, m) == (3, 4): continue       # Cartan exception
            A = hilbA(d, m)
            assert A[sigma] == 1 and A[sigma + 1] == 0 and A[:sigma + 1] == A[:sigma + 1][::-1]
            dimA = sum(A); p = prim(d, m)
            ok2 = (dimA == (-1) ** m * d * p) and p != 0
            ok4 = (A[d] == h0(d, m) - 3 * m * m - 8 * m - 1) if m >= 3 else None
            tf = tensor_factors(A[:sigma + 1]) if sigma <= 40 else "skipped"
            print(f"d={d} m={m}: codim={A[d]}, dim A={dimA}, prim square={p}, dimA=(-1)^m d prim: {ok2}, "
                  f"codim=h0-3m^2-8m-1: {ok4}, tensor factorisations: {tf if tf else 'none'}", flush=True)
