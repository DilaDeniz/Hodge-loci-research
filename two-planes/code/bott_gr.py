"""Cohomology H^q(Gr(k,n), Omega^p(t)) by Borel-Weil-Bott (Snow's computation), to locate the residual terms of the
Griffiths-type ring.  Omega^p = wedge^p(Q^* (x) R) = sum_{|lam|=p} S_lam Q^* (x) S_lam' R, O(1) = det Q.
For S_alpha Q (x) S_beta R the weight is (alpha; beta) in Z^n; add rho = (n-1,...,0): repeated entries give zero,
otherwise sorting with l inversions gives H^l = S_mu C^n, mu = sorted - rho.
usage: python3 bott_gr.py k n tmin tmax"""
import sys
from math import prod
from itertools import combinations
def partitions_in_box(p, rows, cols):
    def rec(p, rows, maxpart):
        if p == 0: yield (); return
        if rows == 0: return
        for a in range(min(p, maxpart), 0, -1):
            for rest in rec(p - a, rows - 1, a): yield (a,) + rest
    yield from rec(p, rows, cols)
def conj(lam):
    return tuple(sum(1 for x in lam if x > i) for i in range(lam[0])) if lam else ()
def weyl_dim(mu):
    n = len(mu); return prod(mu[i] - mu[j] + j - i for i in range(n) for j in range(i + 1, n)) // prod(j - i for i in range(n) for j in range(i + 1, n))
def bwb(w):
    n = len(w); v = [w[i] + (n - 1 - i) for i in range(n)]
    if len(set(v)) < n: return None
    inv = sum(1 for i in range(n) for j in range(i + 1, n) if v[i] < v[j])
    s = sorted(v, reverse=True); mu = [s[i] - (n - 1 - i) for i in range(n)]
    return inv, mu
if __name__ == "__main__":
    k, n, tmin, tmax = map(int, sys.argv[1:5]); r = n - k; N = k * r
    for t in range(tmin, tmax + 1):
        for p in range(N + 1):
            coh = {}
            for lam in partitions_in_box(p, r, k):
                lam_full = list(lam) + [0] * (r - len(lam))
                lc = list(conj(lam)) + [0] * (k - len(conj(lam)))
                alpha = [t - lam_full[r - 1 - i] for i in range(r)]       # S_lam Q^* (x) det Q^t
                beta = lc
                res = bwb(alpha + beta)
                if res:
                    q, mu = res; coh.setdefault(q, []).append((tuple(mu), weyl_dim(mu)))
            for q in sorted(coh):
                if q > 0:
                    print(f"Gr({k},{n}): H^{q}(Omega^{p}({t})) = " + " + ".join(f"S_{mu}C^{n} (dim {dmu})" for mu, dmu in coh[q]))
