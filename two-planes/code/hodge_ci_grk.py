"""Hodge numbers of complete intersections X = Gr(k,n) cap V(f_1..f_r), deg f_i = d_i, exactly, by Koszul and Borel-Weil-Bott.
  chi(Omega^p_X) = sum_j (-1)^j chi(X, Sym^j N^* (x) Omega^{p-j}_G|_X),   N^* = sum O(-d_i)   (resolution of wedge^p of a quotient)
  chi(X, E|_X)   = sum_i (-1)^i chi(G, E (x) wedge^i N^*)                      (Koszul resolution of O_X)
  chi(G, Omega^a(t)) = sum_{|lam|=a} (-1)^q dim H^q(S_lam Q^* (x) S_lam' R (x) det Q^t)   (bott_gr.bwb)
Off the middle row h^{p,q}(X) = h^{p,q}(G) (Lefschetz, Poincare duality), so chi(Omega^p_X) gives the middle row.
The level of the vanishing cohomology is max |p-q| over the nonzero h^{p,q}_van.
usage: python3 hodge_ci_grk.py k n d1,d2,...      or   python3 hodge_ci_grk.py scan k n maxdeg"""
import sys, itertools
from functools import lru_cache
from collections import Counter
sys.path.insert(0, __import__('os').path.dirname(__file__))
from bott_gr import partitions_in_box, conj, weyl_dim, bwb

@lru_cache(maxsize=None)
def chi_omega(k, n, a, t):
    r = n - k; tot = 0
    for lam in partitions_in_box(a, r, k):
        lf = list(lam) + [0] * (r - len(lam)); lc = list(conj(lam)) + [0] * (k - len(conj(lam)))
        alpha = [t - lf[r - 1 - i] for i in range(r)]
        res = bwb(alpha + lc)
        if res:
            q, mu = res; tot += (-1) ** q * weyl_dim(mu)
    return tot

def twists_sym(ds, j):
    c = Counter()
    for combo in itertools.combinations_with_replacement(range(len(ds)), j):
        c[sum(ds[i] for i in combo)] += 1
    return c

def twists_wedge(ds, i):
    c = Counter()
    for combo in itertools.combinations(range(len(ds)), i):
        c[sum(ds[x] for x in combo)] += 1
    return c

def hodge(k, n, ds):
    N = k * (n - k); dimX = N - len(ds)
    def hG(p):  # h^{p,p}(Gr(k,n)) = partitions of p in a k x (n-k) box
        return sum(1 for _ in partitions_in_box(p, k, n - k)) if p >= 0 else 0
    chis = []
    for p in range(dimX + 1):
        tot = 0
        for j in range(p + 1):
            for tj, mj in twists_sym(ds, j).items():
                for i in range(len(ds) + 1):
                    for ti, mi in twists_wedge(ds, i).items():
                        tot += (-1) ** (i + j) * mj * mi * chi_omega(k, n, p - j, -(tj + ti))
        chis.append(tot)
    mid = {}
    for p in range(dimX + 1):
        q = dimX - p
        off = hG(min(p, dimX - p)) if 2 * p != dimX else 0
        mid[(p, q)] = (-1) ** q * (chis[p] - (-1) ** p * off)
    van = dict(mid)
    if dimX % 2 == 0: van[(dimX // 2, dimX // 2)] -= hG(dimX // 2)
    level = max((abs(p - q) for (p, q), h in van.items() if h), default=-1)
    return dimX, chis, mid, van, level

def index(k, n, ds): return n - sum(ds)   # Fano index of X (K_G = O(-n))

if __name__ == "__main__":
    if sys.argv[1] == "scan":
        k, n, maxdeg = map(int, sys.argv[2:5])
        N = k * (n - k)
        for r in range(1, N):
            for ds in itertools.combinations_with_replacement(range(1, maxdeg + 1), r):
                if all(d == 1 for d in ds) and r > N - 2: continue
                dimX = N - r
                if dimX % 2 or dimX < 2: continue
                if sum(ds) > n + 1: continue
                dX, chis, mid, van, level = hodge(k, n, ds)
                w = dX // 2
                if level <= 2 and any(van.values()):
                    k3 = van.get((w + 1, w - 1), 0)
                    print(f"Gr({k},{n}) cap {ds}: dim {dX}, index {index(k, n, ds)}, level {level}, "
                          f"h^(w+1,w-1)={k3}, h^(w,w)_van={van[(w, w)]}" + ("  [K3 type]" if level == 2 and k3 == 1 else "")
                          + ("  [level 0]" if level == 0 else ""), flush=True)
    else:
        k, n = int(sys.argv[1]), int(sys.argv[2]); ds = tuple(int(a) for a in sys.argv[3].split(","))
        dX, chis, mid, van, level = hodge(k, n, ds)
        print(f"Gr({k},{n}) cap {ds}: dim {dX}, chi(Omega^p) = {chis}")
        print("  middle row:", ", ".join(f"h^{{{p},{q}}}={h}" for (p, q), h in sorted(mid.items(), reverse=True)), f"; level of vanishing part {level}")
