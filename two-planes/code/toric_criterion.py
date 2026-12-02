"""Cycle criterion for toric cycles Z of dimension 5 on cubic tenfolds X in P^11 (sigma = 6, d = 3).
Z is given by 12 coordinate monomials in parameter variables (zero vector = coordinate vanishing on Z).
f is a random element of I(Z)_3 (random combinations of monomials with the same image), B = C[Z]/(J_f|_Z).
Prints dim B_t (t <= 6), the rank of B_3 x B_3 -> B_6 (= codim T_X NL([Z]) when dim B_6 = 1) and the
Hilbert function of the Gorenstein algebra of [Z]; then [Z]^2 and the primitive square from Chern classes."""
import sys, random, itertools
from flint import nmod_mat
PR = 1000003

def run(name, coords, seed=1):
    rng = random.Random(seed)
    nv = len(coords[0]) if coords[0] else 0
    live = [c for c in coords if c is not None]
    def add(a, b): return tuple(x + y for x, y in zip(a, b))
    zero = tuple([0] * len(live[0]))
    def img(alpha):            # alpha: exponent tuple over the 12 coordinates
        v = zero
        for i, e in enumerate(alpha):
            if e:
                if coords[i] is None: return None
                for _ in range(e): v = add(v, coords[i])
        return v
    # degree-t part of C[Z]: images of degree-t monomials
    def ring(t):
        out = set()
        for alpha in itertools.combinations_with_replacement(range(12), t):
            v = zero; ok = True
            for i in alpha:
                if coords[i] is None: ok = False; break
                v = add(v, coords[i])
            if ok: out.add(v)
        return sorted(out)
    # random cubic in I(Z)_3
    classes = {}
    for alpha in itertools.combinations_with_replacement(range(12), 3):
        e = [0] * 12
        for i in alpha: e[i] += 1
        e = tuple(e); v = img(e)
        classes.setdefault(v, []).append(e)
    f = {}
    for v, mons in classes.items():
        if v is None:
            for e in mons: f[e] = rng.randrange(PR)
        elif len(mons) > 1:
            cs = [rng.randrange(PR) for _ in mons]; cs[-1] = (-sum(cs[:-1])) % PR
            for e, c in zip(mons, cs): f[e] = c
    # partials restricted to Z
    G = []
    for i in range(12):
        g = {}
        for e, c in f.items():
            if e[i]:
                ee = list(e); ee[i] -= 1; v = img(tuple(ee))
                if v is not None: g[v] = (g.get(v, 0) + c * e[i]) % PR
        G.append({k: x for k, x in g.items() if x})
    R = {t: ring(t) for t in range(0, 7)}
    dims = {}; mats = {}
    for t in range(0, 7):
        tgt = R[t]; tix = {m: i for i, m in enumerate(tgt)}
        if t < 2: dims[t] = len(tgt); continue
        src = R[t - 2]
        M = nmod_mat(len(tgt), max(1, 12 * len(src)), PR); c = 0
        for g in G:
            for s in src:
                for gv, x in g.items():
                    r = tix[add(s, gv)]; M[r, c] = (int(M[r, c]) + x) % PR
                c += 1
        dims[t] = len(tgt) - M.rank(); mats[t] = (M, tix)
    out = f"{name}: dim C[Z]_3 = {len(R[3])}, B = {[dims[t] for t in range(7)]}"
    if dims[6] != 1:
        print(out + " -> dim B_6 != 1", flush=True); return
    M6, tix6 = mats[6]
    X, nul = M6.transpose().nullspace()
    phi = [int(X[i, 0]) for i in range(len(R[6]))]
    hf = []
    for t in range(0, 7):
        Ta, Tb = R[t], R[6 - t]
        Q = nmod_mat(len(Ta), len(Tb), PR)
        for i, a in enumerate(Ta):
            for j, b in enumerate(Tb): Q[i, j] = phi[tix6[add(a, b)]]
        hf.append(Q.rank())
    verdict = "COMPONENT" if hf[3] == dims[3] else "not a component (T NL bigger)"
    print(out + f"; codim T V_Z = {dims[3]}, codim T NL = {hf[3]} -> {verdict}; A_[Z] = {hf}", flush=True)

def P5():
    c = [tuple(1 if j == i else 0 for j in range(6)) for i in range(6)]
    return c + [None] * 6
def segre(a, b):
    c = []
    for i in range(a + 1):
        for j in range(b + 1):
            c.append(tuple([1 if k == i else 0 for k in range(a + 1)] + [1 if k == j else 0 for k in range(b + 1)]))
    return c + [None] * (12 - len(c))
def scroll(av):
    c = []
    n = len(av)
    for j, aj in enumerate(av):
        for i in range(aj + 1):
            c.append(tuple([i, aj - i] + [1 if k == j else 0 for k in range(n)]))
    return c + [None] * (12 - len(c))

cands = {"P5": P5(), "Seg(P1xP4)": segre(1, 4), "Seg(P2xP3)": segre(2, 3),
         "S(1,1,1,1,2)": scroll([1, 1, 1, 1, 2]), "S(1,1,1,2,2)": scroll([1, 1, 1, 2, 2]),
         "S(1,1,1,1,3)": scroll([1, 1, 1, 1, 3])}
for nm in (sys.argv[1:] or cands):
    run(nm, cands[nm])
