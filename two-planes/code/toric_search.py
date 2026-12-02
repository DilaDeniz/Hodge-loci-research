"""Search weight vectors w on the 9 entries x_ij of a 3x3 matrix such that the initial ideal in_w(I) of the Segre
P2xP2 (2x2 minors) has V(in_w) = (cubic cell) ∪ (P^4) ∪ (quadric cell), with the cubic cell
Y = {x02 = x10 = x21 = 0, x00 x11 x22 = x01 x12 x20}. Linear algebra mod a small prime in degrees 2, 3."""
import numpy as np, itertools
q = 32003
V = [(i, j) for i in range(3) for j in range(3)]; vi = {v: k for k, v in enumerate(V)}
def mons(d): return [m for m in itertools.product(range(d + 1), repeat=9) if sum(m) == d]
Bd = {d: mons(d) for d in (0, 1, 2, 3)}; ID = {d: {m: i for i, m in enumerate(Bd[d])} for d in Bd}
def mono(*vs):
    e = [0] * 9
    for v in vs: e[vi[v]] += 1
    return tuple(e)
minors = []
for (i1, i2) in itertools.combinations(range(3), 2):
    for (j1, j2) in itertools.combinations(range(3), 2):
        minors.append({mono((i1, j1), (i2, j2)): 1, mono((i1, j2), (i2, j1)): q - 1})
def ideal(d):
    rows = []
    for g in minors:
        for m in Bd[d - 2]:
            r = np.zeros(len(Bd[d]), dtype=np.int64)
            for e, c in g.items(): r[ID[d][tuple(a + b for a, b in zip(e, m))]] += c
            rows.append(r % q)
    return np.array(rows)
def rref(A, order):
    A = A[:, order] % q; r = 0; piv = []
    for c in range(A.shape[1]):
        if r == A.shape[0]: break
        nz = np.nonzero(A[r:, c])[0]
        if not len(nz): continue
        pr = r + nz[0]; A[[r, pr]] = A[[pr, r]]
        A[r] = A[r] * pow(int(A[r, c]), q - 2, q) % q
        col = A[:, c].copy(); col[r] = 0
        for i in np.nonzero(col)[0]: A[i] = (A[i] - col[i] * A[r]) % q
        piv.append(c); r += 1
    inv = np.argsort(order)
    return A[:r][:, inv], [order[c] for c in piv]
I2, I3 = ideal(2), ideal(3)
def initial(Id, d, w):
    wt = np.array([sum(wi * ei for wi, ei in zip(w, m)) for m in Bd[d]])
    order = list(np.argsort(wt, kind="stable"))
    R, piv = rref(Id, order)
    out = []
    for row, pc in zip(R, piv):
        keep = (wt == wt[pc])
        out.append(np.where(keep, row, 0))
    return np.array(out)
def vanishes_on(rows, d, test):   # test: function (exponent) -> whether monomial / polynomial vanishes ... use ideal membership
    return None
# ideals of candidate components, as subspaces in degrees 2,3
def lin_ideal(zero_vars, d, extra=()):
    rows = []
    for m in Bd[d]:
        if any(m[vi[v]] for v in zero_vars):
            r = np.zeros(len(Bd[d]), dtype=np.int64); r[ID[d][m]] = 1; rows.append(r)
    for g, dg in extra:
        for m in Bd[d - dg]:
            r = np.zeros(len(Bd[d]), dtype=np.int64)
            for e, c in g.items(): r[ID[d][tuple(a + b for a, b in zip(e, m))]] += c
            rows.append(r % q)
    return np.array(rows)
def rank(A):
    if len(A) == 0: return 0
    return len(rref(np.array(A), list(range(A.shape[1])))[1])
def contained(Iin, Icomp):     # span(Iin) ⊂ span(Icomp)?
    return rank(np.vstack([Icomp, Iin])) == rank(Icomp)
cub = {mono((0, 0), (1, 1), (2, 2)): 1, mono((0, 1), (1, 2), (2, 0)): q - 1}
Y = {d: lin_ideal([(0, 2), (1, 0), (2, 1)], d, [(cub, 3)] if d >= 3 else []) for d in (2, 3)}
found = 0
rng = np.random.default_rng(0)
cands = set()
for w in itertools.product(range(3), repeat=9):
    if w[0] != 0: continue
    in2 = initial(I2, 2, w)
    if not contained(in2, Y[2]): continue
    in3 = initial(I3, 3, w)
    if not contained(in3, Y[3]): continue
    cands.add(w)
print("weights with the cubic cell as a component:", len(cands))
# for each, find coordinate P^4 components (5 vertices S with in_w(I) ⊂ (x_v : v ∉ S))
for w in sorted(cands)[:400]:
    in2 = initial(I2, 2, w); in3 = initial(I3, 3, w)
    P4s = []
    for S in itertools.combinations(V, 5):
        Z = [v for v in V if v not in S]
        if contained(in2, lin_ideal(Z, 2)) and contained(in3, lin_ideal(Z, 3)): P4s.append(S)
    if len(P4s) == 1:
        print("w =", w, " P^4 cells:", P4s)
        found += 1
        if found >= 8: break
