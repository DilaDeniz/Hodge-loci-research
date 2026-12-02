"""Scrolls S_m = S(1^{m-2},2,2) on hypersurfaces of degree d in P^{2m+1}, every d >= 3.
Every f in I(S)_d is <Lambda, r1 ^ r2> with Lambda alternating of forms of degree e = d-2.
The Gorenstein algebra of [S_m] is the specialisation of C[V_n] (n = m+2) with weights deg M = 1, deg Omega = e:
   HS_A(t) = HS_{C[V_n]}^{(1,e)}(t) * (1-t)^2 * (1-t^e)^{C(n,2)},
a palindromic polynomial of degree e(n-1) = sigma.  The bigraded pieces of C[V_n] come from Kempf collapsing
(see vmain_hilbert.py).  B = C[S]/(J_f|_S) exceeds A by 2 in degree d-1 (Q, Q') and, for n even, by 1 in degree e*n/2 (Pf).
usage: python3 scroll_degree_d.py d m      (prints A, its t^d coefficient = codimension, dim A, and the B prediction)"""
import sys
from math import comb
from vmain_hilbert import dimC

def polymul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): c[i + j] += x * y
    return c

def hilbA(d, m):
    e = d - 2; n = m + 2; sigma = e * (n - 1)
    top = sigma + 1
    hs = [0] * (top + 1)
    for i in range(top // e + 1):
        for j in range(top - e * i + 1):
            hs[e * i + j] += dimC(n, i, j)
    fac = [1]
    fac = polymul(fac, [1, -2, 1])
    one_te = [1] + [0] * (e - 1) + [-1]
    for _ in range(comb(n, 2)):
        fac = polymul(fac, one_te)[:top + 1]
    A = polymul(hs, fac)[:top + 1]
    return A

def hilbB_pred(d, m):
    A = hilbA(d, m); e = d - 2; n = m + 2
    B = list(A); B[d - 1] += 2
    if n % 2 == 0 and e * n // 2 < len(B): B[e * n // 2] += 1
    return B

if __name__ == "__main__":
    d, m = int(sys.argv[1]), int(sys.argv[2])
    A = hilbA(d, m); sigma = (d - 2) * (m + 1)
    assert A[sigma + 1] == 0 and A[sigma] == 1 and A[:sigma + 1] == A[:sigma + 1][::-1], A
    print(f"d={d} 2m={2*m}: A = {A[:sigma+1]}, codim = {A[d]}, dim A = {sum(A)}, B (pred) = {hilbB_pred(d, m)[:sigma+1]}")
