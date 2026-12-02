"""Cycle criterion (Lemma cycle) for toric m-cycles Z on hypersurfaces of degree d in P^{2m+1}, sigma = (d-2)(m+1).
f random in I(Z)_d; B = C[Z]/(J_f|_Z); codim T_X V_Z = dim B_d, codim T_X NL([Z]) = rank of B_d x B_{sigma-d} -> B_sigma
(when dim B_sigma = 1).  [Z]_prim != 0 is automatic when d does not divide deg Z (h^m is not divisible, h^m.h^m = d).
usage: python3 cycle_criterion.py d m name [name ...]"""
import sys, random, itertools
from flint import nmod_mat
PR = 1000003

def scroll(av, N):
    c = []
    for j, aj in enumerate(av):
        for i in range(aj + 1):
            c.append(tuple([i, aj - i] + [1 if k == j else 0 for k in range(len(av))]))
    assert len(c) <= N, "span too big"
    return c + [None] * (N - len(c))
def segre(dims, N):
    c = []
    for idx in itertools.product(*[range(a + 1) for a in dims]):
        v = []
        for a, i in zip(dims, idx): v += [1 if k == i else 0 for k in range(a + 1)]
        c.append(tuple(v))
    assert len(c) <= N, "span too big"
    return c + [None] * (N - len(c))
def degree(name):
    if name.startswith("S("): return sum(int(x) for x in name[2:-1].split(","))
    return None

def run(d, m, name, coords, seed=1):
    N = 2 * m + 2; sigma = (d - 2) * (m + 1)
    rng = random.Random(seed)
    zero = tuple([0] * len(next(c for c in coords if c is not None)))
    def add(a, b): return tuple(x + y for x, y in zip(a, b))
    def img(e):
        v = zero
        for i, k in enumerate(e):
            if k:
                if coords[i] is None: return None
                for _ in range(k): v = add(v, coords[i])
        return v
    def ring(t):
        out = set()
        for alpha in itertools.combinations_with_replacement([i for i in range(N) if coords[i] is not None], t):
            v = zero
            for i in alpha: v = add(v, coords[i])
            out.add(v)
        return sorted(out)
    classes = {}
    for alpha in itertools.combinations_with_replacement(range(N), d):
        e = [0] * N
        for i in alpha: e[i] += 1
        e = tuple(e); classes.setdefault(img(e), []).append(e)
    f = {}
    for v, mons in classes.items():
        if v is None:
            for e in mons: f[e] = rng.randrange(PR)
        elif len(mons) > 1:
            cs = [rng.randrange(PR) for _ in mons]; cs[-1] = (-sum(cs[:-1])) % PR
            for e, c in zip(mons, cs): f[e] = c
    G = []
    for i in range(N):
        g = {}
        for e, c in f.items():
            if e[i]:
                ee = list(e); ee[i] -= 1; v = img(tuple(ee))
                if v is not None: g[v] = (g.get(v, 0) + c * e[i]) % PR
        G.append({k: x for k, x in g.items() if x})
    R = {t: ring(t) for t in range(0, sigma + 2)}
    dims = {}; mats = {}
    for t in range(0, sigma + 2):
        tgt = R[t]; tix = {mm: i for i, mm in enumerate(tgt)}
        if t < d - 1: dims[t] = len(tgt); continue
        src = R[t - (d - 1)]
        M = nmod_mat(len(tgt), max(1, N * len(src)), PR); c = 0
        for g in G:
            for s in src:
                for gv, x in g.items():
                    r = tix[add(s, gv)]; M[r, c] = (int(M[r, c]) + x) % PR
                c += 1
        dims[t] = len(tgt) - M.rank(); mats[t] = (M, tix)
    out = f"d={d} 2m={2*m} {name}: B = {[dims[t] for t in range(sigma + 1)]}, dim B_(sigma+1) = {dims[sigma + 1]}"
    if dims[sigma] != 1:
        print(out + f" -> dim B_sigma = {dims[sigma]} (criterion not applicable)", flush=True); return
    Ms, tixs = mats[sigma]
    X, nul = Ms.transpose().nullspace()
    phi = [int(X[i, 0]) for i in range(len(R[sigma]))]
    hf = []
    for t in range(0, sigma + 1):
        Ta, Tb = R[t], R[sigma - t]
        Q = nmod_mat(max(1, len(Ta)), max(1, len(Tb)), PR)
        for i, a in enumerate(Ta):
            for j, b in enumerate(Tb): Q[i, j] = phi[tixs[add(a, b)]]
        hf.append(Q.rank())
    verdict = "COMPONENT" if hf[d] == dims[d] else "not a component (T NL bigger)"
    print(out + f"; codim T V_Z = {dims[d]}, codim T NL = {hf[d]} -> {verdict}; A_[Z] = {hf}", flush=True)

if __name__ == "__main__":
    d, m = int(sys.argv[1]), int(sys.argv[2]); N = 2 * m + 2
    for nm in sys.argv[3:]:
        if nm.startswith("S("): coords = scroll([int(x) for x in nm[2:-1].split(",")], N)
        elif nm.startswith("Seg("): coords = segre([int(x) for x in nm[4:-1].split(",")], N)
        elif nm.startswith("P"): k = int(nm[1:]); coords = [tuple(1 if j == i else 0 for j in range(k + 1)) for i in range(k + 1)] + [None] * (N - k - 1)
        run(d, m, nm, coords)
