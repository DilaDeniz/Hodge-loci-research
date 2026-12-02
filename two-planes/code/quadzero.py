"""Common zeros of quadratic forms in e variables (exact mod p): Q_1..Q_N have no common zero in P^{e-1}
iff (Q) contains a power of (s_1..s_e), i.e. dim (C[s]/(Q))_t = 0 for some t.  Exceptional lambda for
Q(lambda) = lambda U + V: roots of the maximal minors of the degree-t0 multiplication matrix."""
import sys, random
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from grci import monos, PR, nmod_mat
from flint import nmod_poly


def quad_list(uvd, e, nP, lam):
    """Q_P(s) for the cokernel directions P: dicts {exponent tuple: coeff}"""
    Qs = []
    for t in range(nP):
        q = {}
        for i in range(e):
            for j in range(i, e):
                c = (lam * uvd[(i, j)][0][t] + uvd[(i, j)][1][t]) % PR
                if c:
                    m = [0] * e; m[i] += 1; m[j] += 1
                    q[tuple(m)] = (q.get(tuple(m), 0) + c) % PR
        if q: Qs.append(q)
    return Qs


def mult_matrix(Qs, e, t):
    rows = monos(t, e); rix = {m: i for i, m in enumerate(rows)}
    cols = []
    for q in Qs:
        for m in monos(t - 2, e): cols.append((q, m))
    M = nmod_mat(len(rows), max(len(cols), 1), PR)
    for c, (q, m) in enumerate(cols):
        for mq, v in q.items():
            mm = tuple(a + b for a, b in zip(m, mq))
            M[rix[mm], c] = (int(M[rix[mm], c]) + v) % PR
    return M, len(rows), len(cols)


def quot_dims(Qs, e, tmax):
    out = []
    for t in range(2, tmax + 1):
        M, nr, nc = mult_matrix(Qs, e, t)
        out.append(nr - (M.rank() if nc else 0))
    return out


def no_common_zero(Qs, e, tmax=None):
    tmax = tmax or e + 3
    d = quot_dims(Qs, e, tmax)
    return (0 in d), d


def exceptional(uvd, e, nP, tmax=None, seed=5):
    """lambda (nonzero) where lambda U + V has a common zero; generic t0 first"""
    rng = random.Random(seed)
    tmax = tmax or e + 3
    gen = [rng.randrange(1, PR) for _ in range(3)]
    t0 = None
    for t in range(2, tmax + 1):
        if all(quot_dims(quad_list(uvd, e, nP, l), e, t)[-1] == 0 for l in gen):
            t0 = t; break
    if t0 is None: return None, 'generic lambda: common zero (not Artinian up to degree %d)' % tmax
    # matrix entries are linear in lambda: M(lambda) = lambda MU + MV
    MU, nr, nc = mult_matrix(quad_list(uvd, e, nP, 1), e, t0)
    M0, _, _ = mult_matrix(quad_list(uvd, e, nP, 0), e, t0)
    roots = None
    for _ in range(2):
        C = nmod_mat(nc, nr, PR)
        for i in range(nc):
            for j in range(nr): C[i, j] = rng.randrange(PR)
        def detp(l):
            M = M0 + (MU - M0) * l
            return int((M * C).det())
        xs = list(range(1, nr + 2)); ys = [detp(x) for x in xs]
        poly = nmod_poly([0], PR)
        for i, xi in enumerate(xs):
            num = nmod_poly([1], PR); den = 1
            for j, xj in enumerate(xs):
                if j != i:
                    num = num * nmod_poly([(-xj) % PR, 1], PR); den = den * (xi - xj) % PR
            poly = poly + num * (ys[i] * pow(den, PR - 2, PR) % PR)
        rs = set()
        for fac, ee in poly.factor()[1]:
            if fac.degree() == 1:
                rs.add((-int(fac[0]) * pow(int(fac[1]), PR - 2, PR)) % PR)
        roots = rs if roots is None else roots & rs
    out = {}
    for l in sorted(roots or []):
        if l == 0: continue
        ok, d = no_common_zero(quad_list(uvd, e, nP, l), e, tmax + 2)
        out[l] = (ok, d)
    return t0, out
