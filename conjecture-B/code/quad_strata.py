# Rung 1: fake-quadric strata. Quadric-type ideal I = (l_1..l_m) + (q, a, G_1..G_m) ⊇ J_f, Pi = P(W), dim W = m+2.
# K' = {v : (d_v f)|_W in (q,a)}, kappa = dim K' >= m+2, k = dim K'∩W >= 2 (since dim V/W = m), kappa - k <= m.
# Lower bound: codim >= conds - params,
#   conds  = codim_{S_d W*} Phi(K'_0) + (kappa-k) * c_e,  Phi(K0) = {F : d_v F in (q,a)_e  for v in K0}
#   params = dim Gr(m+2,2m+2) + dim{ideals (q,a)} + dim{K' : dim K'=kappa, dim K'∩W = k}
# genuine <=> K'_0 = W (k=m+2): reproduces c_quad.
import random
from math import comb
from flint import nmod_mat
p = 1000003


def monos(n, d):
    if n == 0:
        return [()] if d == 0 else []
    return [(a,) + r for a in range(d, -1, -1) for r in monos(n - 1, d - a)]


def rank_of(vectors, ncols):
    if not vectors:
        return 0
    return nmod_mat(len(vectors), ncols, [x for v in vectors for x in v], p).rank()


def run(m, d, seed=3):
    rnd = random.Random(seed)
    n = m + 2
    e = d - 1
    Md = monos(n, d)
    Me = monos(n, e)
    ide = {x: i for i, x in enumerate(Me)}
    q = {mm: rnd.randrange(p) for mm in monos(n, 2)}
    a = {mm: rnd.randrange(p) for mm in monos(n, e - 1)}

    def mul(P, Q):
        R = {}
        for x, c in P.items():
            for y, c2 in Q.items():
                z = tuple(i + j for i, j in zip(x, y))
                R[z] = (R.get(z, 0) + c * c2) % p
        return R

    gens = [mul(q, {mm: 1}) for mm in monos(n, e - 2)] + [mul(a, {mm: 1}) for mm in monos(n, 1)]

    def vec(P):
        v = [0] * len(Me)
        for x, c in P.items():
            v[ide[x]] = (v[ide[x]] + c) % p
        return v

    QA = [vec(g) for g in gens]
    dimQA = rank_of(QA, len(Me))
    c_e = len(Me) - dimQA
    M = nmod_mat(len(QA), len(Me), [x for r in QA for x in r], p)
    ns, nul = M.nullspace()  # x with M x = 0: functionals vanishing on (q,a)_e
    Lam = [[int(ns[i, j]) for i in range(len(Me))] for j in range(nul)]
    assert nul == c_e
    res = {}
    for k in range(2, m + 3):
        B = [[rnd.randrange(p) for _ in range(n)] for _ in range(k)]
        rows = []
        for b in B:
            for lam in Lam:
                row = [0] * len(Md)
                for j, mm in enumerate(Md):
                    s = 0
                    for i in range(n):
                        if mm[i] == 0 or b[i] == 0:
                            continue
                        dm = list(mm)
                        dm[i] -= 1
                        s = (s + b[i] * mm[i] * lam[ide[tuple(dm)]]) % p
                    row[j] = s
                rows.append(row)
        res[k] = rank_of(rows, len(Md))
    grW = (m + 2) * m
    if e - 1 == 2:
        ideal_par = 2 * (comb(n + 1, 2) - 2)  # pencil of quadrics
    else:
        ideal_par = (comb(n + 1, 2) - 1) + (comb(n + e - 2, e - 1) - comb(n + e - 4, e - 3) - 1)

    def pm(A, B):
        R = [0] * (len(A) + len(B) - 1)
        for i, x in enumerate(A):
            for j, y in enumerate(B):
                R[i + j] += x * y
        return R

    H = pm([1, 1], [1] * (e - 1))
    for _ in range(m):
        H = pm(H, [1] * e)
    c_quad = H[d]
    out = []
    for k in range(2, m + 3):
        for kappa in range(max(m + 2, k), min(2 * m + 2, k + m) + 1):
            schub = kappa * (2 * m + 2 - kappa) - k * (k - kappa + m)
            conds = res[k] + (kappa - k) * c_e
            params = grW + ideal_par + schub
            out.append((k, kappa, conds - params))
    return c_quad, c_e, res, out


if __name__ == "__main__":
    for (m, d) in [(3, 4), (4, 4), (3, 5), (2, 6), (2, 7), (3, 6), (5, 4)]:
        c_quad, c_e, res, out = run(m, d)
        gen = [x for x in out if x[0] == m + 2 and x[1] == m + 2][0][2]
        fake = [x for x in out if x[0] < m + 2]
        worst = min(fake, key=lambda t: t[2])
        verdict = 'fake strata too small' if worst[2] > c_quad else 'NOT separated'
        print(f"d={d} m={m}: c_quad={c_quad}  genuine count={gen}  min fake bound={worst[2]} "
              f"at (k={worst[0]},kappa={worst[1]})  -> {verdict}", flush=True)
        print("     all (k,kappa,bound):", sorted(out))
