"""Localisation at the critical points for (2,3) fourfolds with two disjoint planes (exact mod p).

P(E|Pi) is the blow-up of P^3 = <p, Pi> at a point p, via [u : t] = [y2 u : y1]; the sections G_w are the strict transforms
of the quadrics h_w(u, t) = t a_w(u) + b_w(u) through p (a_w = df1/dx_w|Pi, b_w = df2/dx_w|Pi).  Z = V(h_a : a in A) is a
complete intersection of three quadrics: p and seven further points q.  We construct X so that the h_a split into linear
factors (all eight points rational) and check, for random H, G:
   phi(H)       = s * sum_{q != p} H(q) / (h_6(q) c(q)),
   theta1(x6 G) = s/3 * sum_{q != p} G(q) / (h_6(q)^2 c(q)),
with det[grad h_0; grad h_1; grad h_2; d] = c(v) (d . v), a single sign s = +-1 per plane, s_2 = -s_1, and finally
   kappa = -det N / (3 s_1)   (Euler-Jacobi: the missing point p, where c(p) = det N).
usage: python3 node_ci_check.py [seed]"""
import sys, random, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ci_planes import CIPlane, TwoPlanesCI, PR, padd, pmul, monos, random_poly, nmod_mat, vstack
import ci_obstr as O

inv = lambda a: pow(a % PR, PR - 2, PR)
NV = 9                      # x0..x6, y1 (7), y2 (8)
A, B, R = [0, 1, 2], [3, 4, 5], [6]
e = lambda *idx: tuple(sum(1 for t in idx if t == s) for s in range(NV))


def lin(coeffs, vars_):
    return {e(v): c % PR for c, v in zip(coeffs, vars_) if c % PR}


def det(M):
    n = len(M); M = [row[:] for row in M]; d = 1
    for i in range(n):
        piv = next((r for r in range(i, n) if M[r][i] % PR), None)
        if piv is None: return 0
        if piv != i: M[i], M[piv] = M[piv], M[i]; d = -d
        d = d * M[i][i] % PR; iv = inv(M[i][i])
        for r in range(i + 1, n):
            f = M[r][i] * iv % PR
            for c in range(i, n): M[r][c] = (M[r][c] - f * M[i][c]) % PR
    return d % PR


def solve_point(rows):
    """kernel vector of a 3x4 system"""
    M = nmod_mat(3, 4, [x % PR for r in rows for x in r], PR)
    X, nul = M.nullspace()
    assert nul == 1
    return [int(X[i, 0]) for i in range(4)]


def build(seed):
    rng = random.Random(seed)
    N = [[rng.randrange(1, PR) for _ in range(3)] for _ in range(3)]
    m = [[rng.randrange(PR) for _ in range(3)] for _ in range(3)]      # m_a(x_B), a in A
    mp = [[rng.randrange(PR) for _ in range(3)] for _ in range(3)]     # m'_b(x_A), b in B
    f1, f2 = {}, {}
    for ia, a in enumerate(A):
        for ib, b in enumerate(B):
            f1 = padd(f1, {e(a, b): N[ia][ib]})
            Lab = padd(lin([N[ia][ib] * m[ia][j] for j in range(3)], B), lin([N[ia][ib] * mp[ib][j] for j in range(3)], A))
            Lab = padd(Lab, {e(6): rng.randrange(PR)})
            f2 = padd(f2, pmul({e(a, b): 1}, Lab))
    f1 = padd(f1, pmul({e(6): 1}, random_poly(1, NV, rng, range(7))))
    f2 = padd(f2, pmul({e(6): 1}, random_poly(2, NV, rng, range(7))))
    return N, m, mp, [f1, f2]


def crit_points(N, mm, plane):
    """the eight points of V(h_a) in coordinates (u0, u1, u2, t); h_a = l_a(u) (t + m_a(u)), l_a = row (col) of N"""
    pts = []
    for S in range(8):
        rows = []
        for a in range(3):
            la = N[a] if plane == 1 else [N[i][a] for i in range(3)]
            rows.append(la + [0] if not (S >> a) & 1 else mm[a] + [1])
        pts.append(solve_point(rows))
    return pts                                   # S = 0 is p = (0, 0, 0, 1)


def run(seed):
    N, m, mp, fs = build(seed)
    P1 = CIPlane(fs, [2, 3], 7, A + R, 2, 'cone', B[0])
    P2 = CIPlane(fs, [2, 3], 7, B + R, 2, 'cone', A[0])
    rng = random.Random(seed + 1)
    out = {}
    for j, (pl, mm, W) in enumerate(((P1, m, A), (P2, mp, B)), 1):
        pts = crit_points(N, mm, j)
        assert pts[0][:3] == [0, 0, 0]
        # the four quadrics h_w on <p, Pi> as functions of v = (u, t):  t * df1/dx_w|Pi + df2/dx_w|Pi
        def h(w, v):
            g = pl.G[w]                                # poly on (U, y1, y2)
            return (sum(c * pow(v[0], mo[0], PR) * pow(v[1], mo[1], PR) * pow(v[2], mo[2], PR)
                        for mo, c in g.items() if mo[4] == 1)
                    + v[3] * sum(c * pow(v[0], mo[0], PR) * pow(v[1], mo[1], PR) * pow(v[2], mo[2], PR)
                                 for mo, c in g.items() if mo[3] == 1)) % PR
        def grad(w, v):
            out_ = []
            for i in range(4):
                v1 = v[:]; v1[i] = (v1[i] + 1) % PR; v2 = v[:]; v2[i] = (v2[i] - 1) % PR
                # h is a quadric: central difference is exact
                out_.append((h(w, v1) - h(w, v2)) * inv(2) % PR)
            return out_
        def cval(v):
            i0 = next(i for i in range(4) if v[i] % PR)
            d = [0] * 4; d[i0] = 1
            return det([grad(w, v) for w in W] + [d]) * inv(v[i0]) % PR
        cp = cval(pts[0])
        Nmat = N if j == 1 else [list(r) for r in zip(*N)]
        assert cp == det(Nmat), (cp, det(Nmat))
        qs = pts[1:]
        h6 = [h(6, q) for q in qs]; cs = [cval(q) for q in qs]
        assert all(h6) and all(cs) and all(h(w, q) == 0 for w in W for q in qs)
        def ev(poly, q):                              # poly on (U, y1, y2) at (u, y1 = t, y2 = 1)
            return sum(c * pow(q[0], mo[0], PR) * pow(q[1], mo[1], PR) * pow(q[2], mo[2], PR) * pow(q[3], mo[3], PR)
                       for mo, c in poly.items()) % PR
        X0 = TwoPlanesCI([2, 3], 2, 3, 1)
        Hs = X0.full_bimonos(2, -2); Gs = X0.full_bimonos(3, -3)
        ratios, ratios2 = set(), set()
        for trial in range(4):
            H = {mo: rng.randrange(PR) for mo in Hs}
            loc = sum(ev(pl.restrict(H), q) * inv(h6[i] * cs[i]) for i, q in enumerate(qs)) % PR
            ratios.add(pl.phi(H) * inv(loc) % PR)
            G = {mo: rng.randrange(PR) for mo in Gs}
            loc2 = sum(ev(pl.restrict(G), q) * inv(h6[i] * h6[i] * cs[i]) for i, q in enumerate(qs)) * inv(3) % PR
            ratios2.add(pl.theta1(pmul({e(6): 1}, G)) * inv(loc2) % PR)
        s = ratios.pop() if len(ratios) == 1 else None
        s = s if s is None else (s if s < PR // 2 else s - PR)
        s2 = ratios2.pop() if len(ratios2) == 1 else None
        s2 = s2 if s2 is None else (s2 if s2 < PR // 2 else s2 - PR)
        print(f"plane {j}: c(p) = det N = {cp};  phi = s * localised sum with s = {s};  theta1(x6 G) = s'/3 * sum G/(h6^2 c), s' = {s2}", flush=True)
        out[j] = s
    # kappa with the normalisation of Theorem CI_H: phi_1(y1 E1) = 1, P0 = y2 x6
    X = TwoPlanesCI([2, 3], 2, 3, 1)
    X.fs, X.P1, X.P2, X.F = fs, P1, P2, P1.F
    Ps, As, M1, M2 = X.dphi()
    nA, nP = len(As), len(Ps)
    y1 = Ps.index(e(7)); P0i = Ps.index(e(6, 8))
    Ml = nmod_mat(nP, nA, PR)
    for i in range(nP):
        for jj in range(nA): Ml[i, jj] = (int(M1[i, jj]) + 7 * int(M2[i, jj])) % PR
    cok = O.kernel(Ml.transpose())
    print(f"rank dPhi = {Ml.rank()}, cokernel spanned by y2 x6: {len(cok) == 1 and all(v == 0 for i, v in enumerate(cok[0]) if i != P0i)}", flush=True)
    K1, K2 = O.kernel(M1), O.kernel(M2)
    n1, n2 = len(K2), len(K1)
    MK2 = [O.matvec(M1, v) for v in K2]; MK1 = [O.matvec(M2, v) for v in K1]
    Cm = nmod_mat(nP, n1 + n2, PR)
    for i in range(nP):
        for a in range(n1): Cm[i, a] = MK2[a][i]
        for b in range(n2): Cm[i, n1 + b] = (-MK1[b][i]) % PR
    for sv in O.kernel(Cm):
        e1 = [sum(sv[a] * K2[a][jj] for a in range(n1)) % PR for jj in range(nA)]
        img = O.matvec(M1, e1)
        if img[y1]: break
    e2 = [sum(sv[n1 + b] * K1[b][jj] for b in range(n2)) % PR for jj in range(nA)]
    sc = inv(img[y1])
    E1 = O.vec_to_poly([x * sc for x in e1], As); E2 = O.vec_to_poly([x * sc for x in e2], As)
    P0 = {e(6, 8): 1}
    lam = 5
    v = padd(pmul({tuple([0] * NV): lam}, E1), E2, -1)
    E = pmul(P0, pmul(v, v))
    kap = (P1.theta1(E) + lam * P2.theta1(E)) * inv(lam * (lam - 1)) % PR
    pred = (-det(N) * inv(3 * out[1])) % PR
    print(f"kappa = {kap};  -det N / (3 s_1) = {pred};  equal: {kap == pred};  kappa = det N / 3: {kap == det(N) * inv(3) % PR}", flush=True)


if __name__ == "__main__":
    for sd in (sys.argv[1:] or ['1', '2']):
        run(int(sd))
