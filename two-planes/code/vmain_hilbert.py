"""h-vector of C[V_n], V_n = {(M, Lambda): M 2 x n of rank <= 1, Lambda alternating n x n, Lambda M^T = 0}
(Pf Lambda = 0 included for n even). By Kempf collapsing over P^{n-1} x P^1,
C[V_n]_{(i,j)} = H^0(P^{n-1}, Sym^i(wedge^2 Q)(j)) (x) Sym^j C^2, and by Littlewood and Borel-Weil
H^0 = sum over mu |- i of S_{(mu1,mu1,mu2,mu2,...) + (j^{n-1}), 0}(C^n).  dim V_n = C(n,2) + 2."""
from fractions import Fraction
from math import comb
from functools import lru_cache
import sys

def weyl(lam):
    n = len(lam); num = 1; den = 1
    for i in range(n):
        for k in range(i + 1, n):
            num *= lam[i] - lam[k] + k - i; den *= k - i
    return num // den

def partitions(i, maxpart=None):
    if maxpart is None: maxpart = i
    if i == 0: yield (); return
    for p in range(min(i, maxpart), 0, -1):
        for rest in partitions(i - p, p): yield (p,) + rest

def dimC(n, i, j):
    tot = 0
    for mu in partitions(i):
        lam = [x for p in mu for x in (p, p)]
        if len(lam) > n - 1: continue
        lam = [x + j for x in lam] + [j] * (n - 1 - len(lam)) + [0]
        tot += weyl(lam)
    return tot * (j + 1)

def HF(n, k): return sum(dimC(n, i, k - i) for i in range(k + 1))

def hvec(n, kmax):
    D = comb(n, 2) + 2
    hf = [HF(n, k) for k in range(kmax + 1)]
    return [sum((-1) ** l * comb(D, l) * hf[k - l] for l in range(k + 1)) for k in range(kmax + 1)]

if __name__ == "__main__":
    for n in range(4, 9):
        m = n - 2
        print(f"n={n} (m={m}): h-vector of C[V_n] = {hvec(n, n + 1)}")
    print("h_3 against (2m^3 - 11m + 3)/3 for m = n - 2:")
    for n in range(5, 23):
        m = n - 2; h3 = hvec(n, 3)[3]
        print(f"  m={m}: h_3 = {h3}, formula = {Fraction(2*m**3 - 11*m + 3, 3)}, dim h = {sum(hvec(n, n+1))}, (2^(m+1)(3m+10) - 2(-1)^m)/9 = {Fraction(2**(m+1)*(3*m+10) - 2*(-1)**m, 9)}")
