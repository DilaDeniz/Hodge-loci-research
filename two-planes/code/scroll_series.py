"""Scroll series S(1^{m-2},2,2) on cubic 2m-folds: cycle criterion, socle of B, and the Pfaffian test.
f = r1 Lambda r2^T with Lambda a random skew matrix of linear forms (every cubic through S has this form).
B = C[S]/(J_f|_S), A = Gorenstein algebra of [S] (rank of the pairing into B_sigma).
Prints dim B_t, the Hilbert function of A, dim socle(B)_t for 2 <= t < sigma, and for m even whether
Pf(Lambda)|_S is a nonzero element of B in the kernel of B -> A.
usage: python3 scroll_series.py m [seed]"""
import sys, random, itertools
from flint import nmod_mat
PR = 1000003

def padd(a, b):
    return tuple(x + y for x, y in zip(a, b))

def pmul(P, Q):
    out = {}
    for e1, c1 in P.items():
        for e2, c2 in Q.items():
            e = padd(e1, e2); out[e] = (out.get(e, 0) + c1 * c2) % PR
    return {e: c for e, c in out.items() if c}

def psum(P, Q, sQ=1):
    out = dict(P)
    for e, c in Q.items(): out[e] = (out.get(e, 0) + sQ * c) % PR
    return {e: c for e, c in out.items() if c}

def pfaff(L, idx):
    if not idx: return {tuple([0] * NV): 1}
    i0 = idx[0]; out = {}
    for k, j in enumerate(idx[1:]):
        rest = [x for x in idx[1:] if x != j]
        term = pmul(L[i0][j], pfaff(L, rest))
        out = psum(out, term, 1 if k % 2 == 0 else -1)
    return out

def main(m, seed):
    global NV
    av = [1] * (m - 2) + [2, 2]; N = 2 * m + 2; NV = N; sigma = m + 1; d = 3
    rng = random.Random(seed)
    coords, idx = [], []
    for j, aj in enumerate(av):
        idx.append([])
        for i in range(aj + 1):
            idx[-1].append(len(coords)); coords.append(tuple([i, aj - i] + [1 if k == j else 0 for k in range(len(av))]))
    assert len(coords) == N
    zero = tuple([0] * len(coords[0]))
    def var(i): return {tuple(1 if k == i else 0 for k in range(N)): 1}
    top, bot = [], []
    for j, aj in enumerate(av):
        for i in range(aj): top.append(idx[j][i + 1]); bot.append(idx[j][i])
    nc = len(top); assert nc == m + 2
    def lin(): return {tuple(1 if k == i else 0 for k in range(N)): rng.randrange(PR) for i in range(N)}
    L = [[None] * nc for _ in range(nc)]
    for a in range(nc):
        L[a][a] = {}
        for b in range(a + 1, nc):
            L[a][b] = lin(); L[b][a] = {e: (-c) % PR for e, c in L[a][b].items()}
    f = {}
    for a in range(nc):
        for b in range(a + 1, nc):
            minor = psum(pmul(var(top[a]), var(bot[b])), pmul(var(top[b]), var(bot[a])), -1)
            f = psum(f, pmul(L[a][b], minor))
    def img(e):
        v = zero
        for i, k in enumerate(e):
            for _ in range(k): v = padd(v, coords[i])
        return v
    def restrict(P):
        out = {}
        for e, c in P.items():
            v = img(e); out[v] = (out.get(v, 0) + c) % PR
        return {v: c for v, c in out.items() if c}
    assert restrict(f) == {}, "f does not vanish on S"
    G = []
    for i in range(N):
        g = {}
        for e, c in f.items():
            if e[i]:
                ee = list(e); ee[i] -= 1; g[tuple(ee)] = (g.get(tuple(ee), 0) + c * e[i]) % PR
        G.append(restrict(g))
    def ring(t):
        out = set()
        for alpha in itertools.combinations_with_replacement(range(N), t):
            v = zero
            for i in alpha: v = padd(v, coords[i])
            out.add(v)
        return sorted(out)
    R = {t: ring(t) for t in range(0, sigma + 1)}
    TIX = {t: {mm: i for i, mm in enumerate(R[t])} for t in R}
    def gens(t):
        return [(g, s) for g in G for s in R[t - 2]]
    def genmat(t, rows):
        tix = TIX[t]; M = nmod_mat(len(rows), len(R[t]), PR)
        for r, (g, s) in enumerate(rows):
            for gv, x in g.items():
                c = tix[padd(s, gv)]; M[r, c] = (int(M[r, c]) + x) % PR
        return M
    def annihilator(t, cap=None):
        rows = gens(t)
        if cap and len(rows) > cap:
            rows = rng.sample(rows, cap)
        X, nul = genmat(t, rows).nullspace()
        return [[int(X[i, k]) for i in range(len(R[t]))] for k in range(nul)]
    dims, ann = {}, {}
    for t in range(0, sigma + 1):
        if t < 2: dims[t] = len(R[t]); continue
        cap = int(1.12 * len(R[t])) + 200 if t == sigma and len(R[t]) > 3000 else None
        ann[t] = annihilator(t, cap)
        if t == sigma and len(ann[t]) != 1 and cap:
            ann[t] = annihilator(t, None)
        dims[t] = len(ann[t])
        print(f"  t={t}: dim C[S]_t = {len(R[t])}, dim B_t = {dims[t]}", flush=True)
    ann[1] = None
    print(f"m={m} S{tuple(av)}: B = {[dims[t] for t in range(sigma + 1)]}", flush=True)
    assert dims[sigma] == 1, "dim B_sigma != 1"
    phi = ann[sigma][0]; ts = TIX[sigma]
    hf = []
    for t in range(0, sigma + 1):
        Q = nmod_mat(len(R[t]), len(R[sigma - t]), PR)
        for i, a in enumerate(R[t]):
            for j, b in enumerate(R[sigma - t]): Q[i, j] = phi[ts[padd(a, b)]]
        hf.append(Q.rank())
    soc = {}
    for t in range(2, sigma):
        A_ = ann[t + 1]; tix = TIX[t + 1]
        Mt = nmod_mat(len(A_) * N, len(R[t]), PR)
        for k, psi in enumerate(A_):
            for i in range(N):
                for c, a in enumerate(R[t]): Mt[k * N + i, c] = psi[tix[padd(a, coords[i])]]
        soc[t] = dims[t] - Mt.rank()
    verdict = "COMPONENT" if hf[d] == dims[d] else "not a component (T NL bigger)"
    print(f"  A = {hf}; codim T V_S = {dims[d]}, codim T NL = {hf[d]} -> {verdict}", flush=True)
    print(f"  socle(B)_t for 2 <= t < sigma: {[soc[t] for t in range(2, sigma)]}; B_t - A_t: {[dims[t] - hf[t] for t in range(sigma + 1)]}", flush=True)
    if nc % 2 == 0:
        k = nc // 2; P = restrict(pfaff(L, list(range(nc))))
        vec = [0] * len(R[k])
        for v, c in P.items(): vec[TIX[k][v]] = c
        nonzero = any(sum(psi[i] * vec[i] for i in range(len(vec))) % PR for psi in ann[k]) if k >= 2 else True
        inker = all(sum(phi[ts[padd(a, v)]] * c for v, c in P.items()) % PR == 0 for a in R[sigma - k])
        print(f"  Pf(Lambda)|_S: degree {k}, nonzero in B: {nonzero}, in the kernel of B -> A: {inker}", flush=True)

if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 1)
