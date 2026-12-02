"""Order of vanishing of kappa along D = {det N = 0} for (2,3) fourfolds with two disjoint planes (exact mod p).
Along a line N(t) = N0 + t N1 through a point of D (rank N0 = 2) we compute kappa(t) with an intrinsic normalisation
(M1 E1 takes the value 1 on the monomial y_1; the cokernel vector P0 has coefficient 1 on a fixed monomial), then reconstruct the
rational function r(t) = kappa(t) / det N(t) from its values and evaluate it at t = 0.  r(0) != 0 means that kappa vanishes
to first order along D, so the second component of Theorem H is smooth there.
usage: python3 kappa_order.py [seed]"""
import sys, random, io, contextlib
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from ci_planes import TwoPlanesCI, PR, pmul, padd, nmod_mat, vstack
import ci_obstr as O

def det3(N):
    return (N[0][0] * (N[1][1] * N[2][2] - N[1][2] * N[2][1]) - N[0][1] * (N[1][0] * N[2][2] - N[1][2] * N[2][0])
            + N[0][2] * (N[1][0] * N[2][1] - N[1][1] * N[2][0])) % PR

NORM_INDEX = []          # the monomial on which the cokernel vector is normalised (fixed along the line)

def kappa(N, seed):
    X = TwoPlanesCI([2, 3], 2, 3, seed, None, N)
    Ps, As, M1, M2 = X.dphi()
    nA, nP = len(As), len(Ps)
    y1 = next(i for i, m in enumerate(Ps) if m[X.nx] == 1 and sum(m) == 1)        # the monomial y_1
    K1, K2 = O.kernel(M1), O.kernel(M2)
    n1, n2 = len(K2), len(K1)
    MK2 = [O.matvec(M1, v) for v in K2]; MK1 = [O.matvec(M2, v) for v in K1]
    Cm = nmod_mat(nP, n1 + n2, PR)
    for i in range(nP):
        for a in range(n1): Cm[i, a] = MK2[a][i]
        for b in range(n2): Cm[i, n1 + b] = (-MK1[b][i]) % PR
    for s in O.kernel(Cm):
        e1 = [sum(s[a] * K2[a][j] for a in range(n1)) % PR for j in range(nA)]
        img = O.matvec(M1, e1)
        if img[y1]: break
    e2 = [sum(s[n1 + b] * K1[b][j] for b in range(n2)) % PR for j in range(nA)]
    sc = pow(img[y1], PR - 2, PR)
    E1 = O.vec_to_poly([x * sc for x in e1], As); E2 = O.vec_to_poly([x * sc for x in e2], As)
    Ml = nmod_mat(nP, nA, PR)
    for i in range(nP):
        for j in range(nA): Ml[i, j] = (int(M1[i, j]) + 7 * int(M2[i, j])) % PR
    cok = O.kernel(Ml.transpose()); assert len(cok) == 1
    p0 = cok[0]
    j0 = NORM_INDEX[0] if NORM_INDEX else next(j for j in range(nP) if p0[j])
    if not NORM_INDEX: NORM_INDEX.append(j0)
    sp = pow(p0[j0], PR - 2, PR); P0 = O.vec_to_poly([x * sp for x in p0], Ps)
    lam = 2
    v = padd(pmul({tuple([0] * X.nv): lam}, E1), E2, -1)
    E = pmul(P0, pmul(v, v))
    II = (X.P1.theta1(E) + lam * X.P2.theta1(E)) % PR
    return II * pow(lam * (lam - 1), PR - 2, PR) % PR          # II(lambda) = lambda(lambda-1) kappa

def pade_at0(ts, rs, D):
    """find A, B of degree <= D with A(t) = r B(t) at the points; return A(0)/B(0)"""
    rows = []
    for t, r in zip(ts, rs):
        rows.append([pow(t, j, PR) for j in range(D + 1)] + [(-r * pow(t, j, PR)) % PR for j in range(D + 1)])
    M = nmod_mat(len(rows), 2 * D + 2, [x for row in rows for x in row], PR)
    X, nul = M.nullspace()
    assert nul >= 1, "no rational function of this degree"
    col = [int(X[i, 0]) for i in range(2 * D + 2)]
    A0, B0 = col[0], col[D + 1]
    if B0 == 0: return None
    return A0 * pow(B0, PR - 2, PR) % PR, nul

if __name__ == "__main__":
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    rng = random.Random(seed)
    u = [rng.randrange(PR) for _ in range(3)]; v = [rng.randrange(PR) for _ in range(3)]; w = [rng.randrange(PR) for _ in range(3)]
    N0 = [[(u[i] * v[j] + w[i] * u[j]) % PR for j in range(3)] for i in range(3)]
    N1 = [[rng.randrange(PR) for _ in range(3)] for _ in range(3)]
    kappa([[rng.randrange(PR) for _ in range(3)] for _ in range(3)], seed)   # fixes the normalising monomial
    k0 = kappa(N0, seed)
    print(f"seed {seed}: kappa at the point of D: {k0}", flush=True)
    ts, rs = [], []
    for t in range(1, 21):
        Nt = [[(N0[i][j] + t * N1[i][j]) % PR for j in range(3)] for i in range(3)]
        dn = det3(Nt)
        if not dn: continue
        ts.append(t); rs.append(kappa(Nt, seed) * pow(dn, PR - 2, PR) % PR)
    for D in (3, 4, 5, 6, 7, 8, 9):
        try:
            res = pade_at0(ts, rs, D)
        except AssertionError:
            continue
        if res is None: continue
        r0, nul = res
        const = len(set(rs)) == 1
        print(f"   kappa/det N reconstructed with degree {D} ({len(ts)} points, kernel {nul}): value at t = 0 is {r0} = 1/3: {r0 * 3 % PR == 1};"
              f" kappa/det N constant along the line: {const} -> kappa = det N / 3, first-order vanishing: {r0 != 0}", flush=True)
        break
