"""An arc inside the second component H_lam of cubic sixfolds, and the generic rank of two pairings along it (exact mod p).
Start at a general point F0 of D.  H_lam is smooth there, of codimension 8, and meets V_Z in D.  We compute an arc
   f_eps = F0 + eps A_1 + eps^2 A_2 + ...
that satisfies the equations of NL(delta) to order R (so its (R-2)-jet is the jet of a true arc of H_lam), and expand
   T(eps) = Theta_{k+1}( . ; f_eps)   on forms of degree 4,   Theta_{k+1}(G; f+g) = sum_j (-1)^j binom(k+j,j) theta_j(G g^j).
Then, modulo eps^N (N = R-1):
   M(eps) = T(P A),  P in S_1, A in S_3 :  the differential of the period map (rank 7 on V_Z, 8 on H_lam);
   B(eps) = T(P Q),  P, Q in S_2        :  the pairing R_2 x R_2 -> C given by the Hodge class (rank 12 on V_Z).
The elementary divisors eps^a with a < N of a matrix over F_p[[eps]] are determined by the matrix modulo eps^N, and their
number is a lower bound for the rank at the general point of the arc.
usage: python3 arc6.py PRIME SEED LAM R"""
import sys, random, time
from math import comb
from locN import *
p, seed = int(sys.argv[1]), int(sys.argv[2]); lam = sys.argv[3]; R = int(sys.argv[4])
num, den = (lam.split("/") + ["1"])[:2]; lamp = int(num) * pow(int(den), p - 2, p) % p
N = R - 1; n = 6; k = 3
t0 = time.time(); rnd = random.Random(seed + 500)
f6, _, _ = make_cubic(n, p, seed, "D")
X = TwoPlanes(n, p, f6, lamp, maxorder=R, seed=seed)
ring = X.R
E = X.random_kernel(rnd)
# a tangent vector of V_Z along which the second-order obstruction has nonzero derivative
def arc_to(As, r):
    """extend [A_1..A_{r-1}] to order r; the obstruction at order r is removed by moving A_{r-2} along V_Z"""
    ok, obs, Ar = X.solve_order(r, As)
    if ok: return As + [Ar]
    assert r >= 3, "the starting point is not on D"
    def trial(c):
        B = list(As); B[r - 3] = ring.add(B[r - 3], tdir, c)
        ok2, _, Am = X.solve_order(r - 1, B[:r - 2]); assert ok2       # A_{r-1} depends on A_{r-2}
        B[r - 2] = Am
        return B, X.obstruction(r, B)[0]
    o0 = obs[0]
    B1, o1 = trial(1); d = (o1 - o0) % p; assert d
    c = (-o0) * pow(d, p - 2, p) % p
    B, oc = trial(c); assert oc == 0, "the obstruction is not affine in the correction"
    ok, obs, Ar = X.solve_order(r, B); assert ok
    return B + [Ar]
while True:
    tdir = X.random_tangent(rnd)
    try:
        As = arc_to([E], 2); As = arc_to(As, 3); break
    except AssertionError: continue
for r in range(4, R + 1): As = arc_to(As, r)
print(f"[p={p} seed={seed} lam={lam}] arc of order {R} in NL(delta) through a point of D, leaving V_Z  ({time.time()-t0:.0f}s)", flush=True)
# T(eps) on degree-4 monomials, modulo eps^N
S4 = mons(4, n + 2); idx4 = {m: i for i, m in enumerate(S4)}
T = np.zeros((len(S4), N), dtype=np.int64)
G = X.powers(As[:N - 1], N) if N >= 2 else None
for j, pl in enumerate(X.planes):
    wj = X.w(j)
    for i, m in enumerate(S4):
        msp = pl.sparse({m: 1}, N)
        if not msp: continue
        nd = sum(msp[0][0])
        if nd == 0: T[i, 0] = (T[i, 0] + wj * pl.theta(0, pl.jet({m: 1}, 4, 0))) % p
        for q in range(1, N):
            tot = 0
            for jj in range(1, q + 1):
                if nd > jj: continue
                Gm = G[j][jj].get(q)
                if Gm is None: continue
                J = pl.jmul(Gm, msp, 4, jj)
                if J.comps: tot += (-1) ** jj * comb(k + jj, jj) * pl.theta(jj, J)
            T[i, q] = (T[i, q] + wj * tot) % p
print(f"   Theta_(k+1) expanded modulo eps^{N} on the {len(S4)} quartic monomials  ({time.time()-t0:.0f}s)", flush=True)
# ---- elementary divisors over F_p[eps]/(eps^N)
def pmul(a, b):
    out = [0] * N
    for i, x in enumerate(a):
        if x:
            for j2 in range(N - i):
                if b[j2]: out[i + j2] = (out[i + j2] + x * b[j2]) % p
    return out
def val(a):
    for i, x in enumerate(a):
        if x: return i
    return N
def uinv(u):                      # inverse of a unit modulo eps^N
    inv0 = pow(u[0], p - 2, p); out = [inv0] + [0] * (N - 1)
    for i in range(1, N):
        s = sum(u[j2] * out[i - j2] for j2 in range(1, i + 1)) % p
        out[i] = (-s) * inv0 % p
    return out
def divisors(Mx):
    Mx = [[list(map(int, e)) for e in row] for row in Mx]; res = []
    nr, nc = len(Mx), len(Mx[0]); r0 = 0
    while r0 < min(nr, nc):
        best = (N, -1, -1)
        for i in range(r0, nr):
            for j2 in range(r0, nc):
                v = val(Mx[i][j2])
                if v < best[0]: best = (v, i, j2)
            if best[0] == 0: break
        a, pi, pj = best
        if a >= N: break
        Mx[r0], Mx[pi] = Mx[pi], Mx[r0]
        for row in Mx: row[r0], row[pj] = row[pj], row[r0]
        unit = Mx[r0][r0][a:] + [0] * a; ui = uinv(unit)
        Mx[r0] = [pmul(e, ui) for e in Mx[r0]]
        prow = Mx[r0]
        for i in range(r0 + 1, nr):
            e = Mx[i][r0]
            if val(e) >= N: continue
            q = e[a:] + [0] * a
            Mx[i] = [[(x - y) % p for x, y in zip(ee, pmul(q, pe))] for ee, pe in zip(Mx[i], prow)]
        for j2 in range(r0 + 1, nc):
            e = Mx[r0][j2]
            if val(e) >= N: continue
            q = e[a:] + [0] * a
            for i in range(r0, nr):
                y = pmul(q, Mx[i][r0]); Mx[i][j2] = [(x - z) % p for x, z in zip(Mx[i][j2], y)]
        res.append(a); r0 += 1
    return res
S1, S2, S3 = mons(1, n + 2), mons(2, n + 2), mons(3, n + 2)
addm = lambda a, b: tuple(x + y for x, y in zip(a, b))
Mmat = [[T[idx4[addm(P, A)]] for A in S3] for P in S1]
dv = divisors(Mmat)
print(f"   dPhi along the arc (8 x 120): elementary divisors eps^a, a = {sorted(dv)}   -> rank >= {len(dv)}  ({time.time()-t0:.0f}s)", flush=True)
Bmat = [[T[idx4[addm(P, Q)]] for Q in S2] for P in S2]
dv = divisors(Bmat)
from collections import Counter
print(f"   pairing S_2 x S_2 along the arc (36 x 36): exponents {dict(sorted(Counter(dv).items()))}   -> rank >= {len(dv)}   (dim R_2 = 28)  ({time.time()-t0:.0f}s)", flush=True)
print(f"RESULT lam={lam}: at the general point of H_lam, rank(R_3 x R_1) >= {len(divisors(Mmat))} and rank(R_2 x R_2) >= {len(dv)}")
