"""Validation of locN.py.
(T1) Griffiths identities for the jet formulas at every level L <= maxorder-1:
        theta_L(C d_m f) = theta_{L-1}(d_m C)/(k+L)   for random C and every variable m (tangential and normal).
(T2) rank dPhi; the second-order obstruction is nonzero at a general point for lam = 2.
(T3) for lam = 1 the Hodge locus contains a smooth germ of codimension rank dPhi through V_Z (Kloosterman), so the
     obstructions of every order must vanish at a general point: orders 2 .. maxorder.
usage: python3 locN_test.py n PRIME SEED MAXORDER"""
import sys, random, time
from locN import *
n, p, seed, mo = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
t0 = time.time(); rnd = random.Random(seed + 77); k = n // 2; N = n + 2
f, Lc, Q = make_cubic(n, p, seed, "generic")
X = TwoPlanes(n, p, f, 2, maxorder=mo, seed=seed)
print(f"[n={n} p={p} seed={seed}] rank dPhi (lam=2) = {X.rank},  coker monomials = {len(X.coker)}   ({time.time()-t0:.0f}s)", flush=True)
ring = X.R
def randC(pl, deg, L):
    """random form of degree deg with terms of every normal degree 0..L with respect to the plane (so that the jets are nonzero)"""
    C = {}
    for nd in range(L + 1):
        for _ in range(2):
            e = [0] * N
            for _ in range(nd): e[rnd.choice(pl.nor)] += 1
            for _ in range(deg - nd): e[rnd.choice(pl.tan)] += 1
            C[tuple(e)] = rnd.randrange(1, p)
    return C
nontriv = 0
for L in range(1, mo):
    ok = True; cnt = 0
    for pl in X.planes:
        for m in range(N):
            C = randC(pl, k + 3 * L - 1, L)
            lhs = pl.theta(L, pl.jet(ring.mul(C, ring.diff(f, m)), k + 1 + 3 * L, L))
            rhs = pl.theta(L - 1, pl.jet(ring.diff(C, m), k - 2 + 3 * L, L - 1)) * pow(k + L, p - 2, p) % p
            ok &= (lhs == rhs); cnt += 1; nontriv += (lhs != 0)
    print(f"(T1) level {L}: Griffiths identities, {cnt} random tests ({nontriv} with nonzero value): {ok}   ({time.time()-t0:.0f}s)", flush=True); nontriv = 0
c2, obs, A2 = X.solve_order(2, [X.random_kernel(rnd)])
print(f"(T2) general point, lam=2: order 2 solvable: {c2};  obstruction: {sum(1 for v in obs if v)}/{len(obs)} nonzero   ({time.time()-t0:.0f}s)", flush=True)
X1 = TwoPlanes(n, p, f, 1, maxorder=mo, seed=seed)
X1.planes = X.planes                       # same planes (the division data are shared)
As = [X1.random_kernel(rnd)]
for r in range(2, mo + 1):
    c, obs, Ar = X1.solve_order(r, As)
    print(f"(T3) general point, lam=1: order {r} obstruction: {sum(1 for v in obs if v)}/{len(obs)} nonzero; solvable: {c}   ({time.time()-t0:.0f}s)", flush=True)
    if not c: break
    As.append(Ar)
