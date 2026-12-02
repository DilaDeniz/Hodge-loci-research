import random, sys, itertools
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from cone_test import *
rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 3)
which = sys.argv[1]

def P2_linear_system(deg, pts_mults):
    """basis of degree-deg forms in 3 vars with multiplicity >= m at given points."""
    mons = monos(deg, 3)
    rows = []
    for (pt, m) in pts_mults:
        # all derivatives of order < m vanish: use affine chart z=1 expansions via substitution
        # condition: coefficients of Taylor expansion at pt up to order m-1 vanish
        # parametrize line-free: evaluate sum c_mon * mon(pt + t) - use monomial derivatives
        for a in range(m):
            for b in range(m - a):
                # derivative d^a/dx^a d^b/dy^b at pt (dehomogenized z=1 with pt=(px,py,1))
                row = []
                for mon in mons:
                    ex, ey, ez = mon
                    if ex < a or ey < b: row.append(0); continue
                    c = 1
                    for k in range(a): c = c * (ex - k) % P
                    for k in range(b): c = c * (ey - k) % P
                    c = c * pow(pt[0], ex - a, P) * pow(pt[1], ey - b, P) % P
                    row.append(c)
                rows.append(row)
    ns = nullspace(rows, len(mons))
    return [{mons[i]: c for i, c in enumerate(v) if c} for v in ns]

def sample_param(sections, npts, nvars=3):
    pts = []
    while len(pts) < npts:
        q = [rng.randrange(P) for _ in range(nvars)]
        v = [Poly.ev(s, q) for s in sections]
        if any(v): pts.append(v)
    return pts

def random_cubic_in(S):
    basis = S.I[3]
    v = [0] * len(S.mon[3])
    for b in basis:
        c = rng.randrange(1, P)
        v = [(x + c * y) % P for x, y in zip(v, b)]
    return S.poly(v, 3)

if which == "plane":
    pts = [[rng.randrange(P) for _ in range(3)] + [0, 0, 0] for _ in range(500)]
    S = Surface(points=pts, maxdeg=5)
elif which == "dP5":
    q = [(rng.randrange(P), rng.randrange(P)) for _ in range(4)]
    secs = P2_linear_system(3, [(pt, 1) for pt in q])
    print("sections", len(secs))
    S = Surface(points=sample_param(secs, 500), maxdeg=5)
elif which == "dP6":
    q = [(rng.randrange(P), rng.randrange(P)) for _ in range(3)]
    secs = P2_linear_system(3, [(pt, 1) for pt in q])
    print("sections", len(secs))
    Mproj = [[rng.randrange(P) for _ in range(len(secs))] for _ in range(6)]
    proj = [{} for _ in range(6)]
    for i in range(6):
        for j, s in enumerate(secs):
            proj[i] = Poly.add(proj[i], {m: c * Mproj[i][j] % P for m, c in s.items()})
    S = Surface(points=sample_param(proj, 500), maxdeg=5)
elif which == "enriques":
    # 3x3 minors of symmetric 4x4 matrix of linear forms in x0..x5
    def lin(): return {tuple(1 if k == i else 0 for k in range(6)): rng.randrange(P) for i in range(6)}
    A = [[None]*4 for _ in range(4)]
    for i in range(4):
        for j in range(i, 4):
            A[i][j] = A[j][i] = lin()
    def det3(rows, cols):
        tot = {}
        for perm in itertools.permutations(range(3)):
            sgn = 1
            for a in range(3):
                for b in range(a+1, 3):
                    if perm[a] > perm[b]: sgn = -sgn
            t = {(0,)*6: 1}
            for a in range(3): t = Poly.mul(t, A[rows[a]][cols[perm[a]]])
            tot = Poly.add(tot, t, sgn)
        return tot
    minors = [det3(r, c) for r in itertools.combinations(range(4), 3) for c in itertools.combinations(range(4), 3)]
    def idb(Sf, d):
        rows = []
        if d >= 3:
            for g in minors:
                for m in Sf.mon[d - 3]:
                    rows.append(Sf.vec(Poly.mul(g, {m: 1}), d))
        return rows
    S = Surface(ideal_by_degree=idb, maxdeg=5)
elif which == "S12":
    q = [(rng.randrange(P), rng.randrange(P)) for _ in range(12)]
    secs = P2_linear_system(10, [(pt, 3) for pt in q[:8]] + [(pt, 2) for pt in q[8:]])
    print("sections", len(secs))
    S = Surface(points=sample_param(secs, 640), maxdeg=5)
F = random_cubic_in(S)
report(which, S, F, kmax=int(sys.argv[3]) if len(sys.argv) > 3 else None)
