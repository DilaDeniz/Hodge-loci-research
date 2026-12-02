"""The list for complete intersections: two linear k-spaces meeting in P^(k-c) on a complete intersection of multidegree
(d_1..d_r) and dimension 2k, at a very general point of V_Z (exact mod p, random forms).

excess (generic lambda) = dim (C[x_C, y] / (QQ_rho|L, det M_L))_(k-1,b)          (formula of ci_excess.py)
excess (lambda_c)       = dim (C[x_C, y] / (QQ_rho|L))_(k-1,b)
For the cases with positive excess we also compute h = h^(k+1,k-1)(X) = dim R_(k-1,b) and codim V_Z (directly from I_Z + J);
rank dPhi = codim V_Z - excess.  'typical' means rank dPhi = h: NL(delta) has the expected codimension h < codim V_Z.
usage: python3 ci_list.py [maxdeg] [maxk] [maxr]"""
import sys, itertools, random
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from ci_planes import PR, monos, padd, pmul, pdiff, perm_sign, nmod_mat


def rnd(deg, nv, rng):
    if deg < 0: return {}
    return {m: rng.randrange(1, PR) for m in monos(deg, nv)}


def formula(degs, k, c, seed=1):
    rng = random.Random(seed)
    r = len(degs); m = k - c + 1; nR = k + r - c
    n = 2 * k + r; b = sum(degs) - n - 1
    nv = m + r
    if m < 0 or nR < 0: return None
    yv = lambda i: {tuple(1 if t == m + i else 0 for t in range(nv)): 1}
    QQ = []
    for _ in range(nR):
        q = {}
        for i, d in enumerate(degs): q = padd(q, pmul(yv(i), {mm + tuple([0] * r): v for mm, v in rnd(d - 1, m, rng).items()}))
        QQ.append(q)
    ML = []
    for a in range(c):
        row = []
        for bb in range(c):
            l = {}
            for i, d in enumerate(degs): l = padd(l, pmul(yv(i), {mm + tuple([0] * r): v for mm, v in rnd(d - 2, m, rng).items()}))
            row.append(l)
        ML.append(row)
    det = {}
    for perm in itertools.permutations(range(c)):
        t = {tuple([0] * nv): 1}
        for i in range(c): t = pmul(t, ML[i][perm[i]])
        det = padd(det, t, perm_sign(perm))
    def mons_L(a, bdeg):
        out = []
        if a < 0: return out
        for beta in monos(a, r):
            ex = bdeg + sum(bi * di for bi, di in zip(beta, degs))
            if ex < 0: continue
            for mx in (monos(ex, m) if m > 0 else ([()] if ex == 0 else [])): out.append(mx + beta)
        return out
    tgt = mons_L(k - 1, b)
    if not tgt: return 0, 0, 0
    if len(tgt) > 2500: return None
    tix = {mm: i for i, mm in enumerate(tgt)}
    gQ = [pmul(q, {mm: 1}) for q in QQ for mm in mons_L(k - 2, b + 1)]
    gD = [pmul(det, {mm: 1}) for mm in mons_L(k - 1 - c, b + 2 * c)] if det else []
    def rk(gens):
        gens = [g for g in gens if g]
        if not gens: return 0
        A = nmod_mat(len(tgt), len(gens), PR)
        for j, p in enumerate(gens):
            for mm, v in p.items(): A[tix[mm], j] = v
        return A.rank()
    return len(tgt) - rk(gQ + gD), len(tgt) - rk(gQ), len(tgt)


def hodge_and_codim(degs, k, c, seed=2):
    """h^(k+1,k-1) and codim T V_Z for a random X in V_Z"""
    rng = random.Random(seed)
    r = len(degs); n = 2 * k + r; nx = n + 1; nv = nx + r; b = sum(degs) - n - 1
    c0 = k - c + 1
    A = list(range(c)); B = list(range(c, 2 * c)); C = list(range(2 * c, 2 * c + c0)); R = list(range(2 * c + c0, nx))
    e = lambda *idx: tuple(sum(1 for t in idx if t == s) for s in range(nv))
    def rp(deg):
        return {mm + tuple([0] * r): rng.randrange(1, PR) for mm in monos(deg, nx)} if deg >= 0 else {}
    fs = []
    for d in degs:
        f = {}
        for a in A:
            for bb in B: f = padd(f, pmul({e(a, bb): 1}, rp(d - 2)))
        for rho in R: f = padd(f, pmul({e(rho): 1}, rp(d - 1)))
        fs.append(f)
    F = {}
    for i, f in enumerate(fs): F = padd(F, pmul({tuple(1 if t == nx + i else 0 for t in range(nv)): 1}, f))
    def full(a, bdeg):
        out = []
        for beta in monos(a, r):
            ex = bdeg + sum(bi * di for bi, di in zip(beta, degs))
            if ex < 0: continue
            for mx in monos(ex, nx): out.append(mx + beta)
        return out
    def J_in(a, bdeg):
        gens = []
        for j in range(nx):
            dF = pdiff(F, j)
            for mm in full(a - 1, bdeg + 1): gens.append(pmul(dF, {mm: 1}))
        for i, f in enumerate(fs):
            for mm in full(a, bdeg - degs[i]): gens.append(pmul(f, {mm: 1}))
        return gens
    def rank_in(gens, tgt):
        tix = {mm: i for i, mm in enumerate(tgt)}
        gens = [g for g in gens if g]
        if not gens: return 0
        Mx = nmod_mat(len(tgt), len(gens), PR)
        for j, p in enumerate(gens):
            for mm, v in p.items(): Mx[tix[mm], j] = v
        return Mx.rank()
    tP = full(k - 1, b)
    h = len(tP) - rank_in(J_in(k - 1, b), tP)
    tA = full(1, 0)
    W1, W2 = set(A + R), set(B + R)
    IZ = [{mm: 1} for mm in tA if any(mm[w] for w in W1) and any(mm[w] for w in W2)]
    codim = len(tA) - rank_in(IZ + J_in(1, 0), tA)
    return h, codim


def report(degs, k, c, eg, ec):
    tag = ""
    try:
        h, cz = hodge_and_codim(list(degs), k, c) if k <= 4 else (None, None)
        if h is not None:
            tag = f"  h^(k+1,k-1)={h}, codim V_Z={cz}, rank dPhi={cz - eg}: " + ("typical" if cz - eg >= h else "ATYPICAL (borderline)")
    except Exception as ex:
        tag = f"  ({ex})"
    print(f"   {degs} k={k} c={c}: excess {eg}, at lambda_c {ec}{tag}", flush=True)


if __name__ == "__main__":
    maxdeg = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    maxk = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    maxr = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    rows = []; skipped = []
    print("cases with positive excess at generic lambda (degs, k, c, excess, excess at lambda_c):", flush=True)
    for r in range(1, maxr + 1):
        for degs in itertools.combinations_with_replacement(range(2, maxdeg + 1), r):
            if r == 1 and degs[0] == 2: continue
            for k in range(1, maxk + 1):
                for c in range(1, k + 2):
                    res = formula(list(degs), k, c)
                    if res is None: skipped.append((degs, k, c)); continue
                    eg, ec, dimP = res
                    if eg > 0 or ec > 0: rows.append((degs, k, c, eg, ec))
                    if eg > 0: report(degs, k, c, eg, ec)
    print("skipped (too large):", skipped)

def _unused():
    for degs, k, c, eg, ec in rows:
        tag = ""
        if eg > 0:
            try:
                h, cz = hodge_and_codim(list(degs), k, c)
                tag = f"  h^(k+1,k-1)={h}, codim V_Z={cz}, rank dPhi={cz - eg}: " + ("typical" if cz - eg >= h else "ATYPICAL (borderline)")
            except Exception as ex:
                tag = f"  ({ex})"
            print(f"   {degs} k={k} c={c}: excess {eg}, at lambda_c {ec}{tag}", flush=True)
    print("cases with excess only at lambda_c:", sum(1 for row in rows if row[3] == 0))
