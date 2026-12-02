"""Third- and fourth-order obstructions at one point of D8 (n = 8) for a list of values of lambda (exact mod p).
The planes, hence the division data, do not depend on lambda and are shared.
usage: python3 o4_scan.py PRIME SEED MODE LAM1 LAM2 ..."""
import sys, random, time
from locN import *
p, seed, mode = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
lams = sys.argv[4:]
n = 8; t0 = time.time()
f, Lc, Q = make_cubic(n, p, seed, mode)
planes = None
for lam in lams:
    num, den = (lam.split("/") + ["1"])[:2]; lamp = int(num) * pow(int(den), p - 2, p) % p
    rnd = random.Random(seed + 1000)
    X = TwoPlanes(n, p, f, lamp, maxorder=4, seed=seed)
    if planes is None: planes = X.planes
    else: X.planes = planes
    E = X.random_kernel(rnd)
    def order3(A1):
        c2, obs2, A2 = X.solve_order(2, [A1])
        if not c2: return None, obs2
        return A2, X.obstruction(3, [A1, A2])
    A2, O3E = order3(E)
    if A2 is None:
        print(f"lam={lam}: rank dPhi = {X.rank}; second-order obstruction NONZERO ({sum(1 for v in O3E if v)} components)  ({time.time()-t0:.0f}s)", flush=True); continue
    ts, diffs = [], []
    for i in range(9):
        t = X.random_tangent(rnd)
        _, Oi = order3(X.R.add(E, t))
        ts.append(t); diffs.append([(a - b) % p for a, b in zip(Oi, O3E)])
    rW = rank(diffs, p); rWE = rank(diffs + [O3E], p)
    if rWE > rW:
        print(f"lam={lam}: rank dPhi = {X.rank}; dim W = {rW}; third-order obstruction NONZERO  ({time.time()-t0:.0f}s)", flush=True); continue
    c, ok, _ = solve(np.array(diffs, dtype=np.int64).T, (-np.array(O3E, dtype=np.int64)) % p, p)
    tstar = {}
    for ci, t in zip(c, ts):
        if ci: tstar = X.R.add(tstar, t, int(ci))
    A1 = X.R.add(E, tstar)
    def order4(A1, shift=None):
        c2, obs2, A2 = X.solve_order(2, [A1])
        if shift: A2 = X.R.add(A2, shift)
        c3, obs3, A3 = X.solve_order(3, [A1, A2]); assert c3
        return X.obstruction(4, [A1, A2, A3])
    O4 = order4(A1)
    d4 = []
    for i in range(3):
        Oi = order4(A1, X.random_tangent(rnd)); d4.append([(a - b) % p for a, b in zip(Oi, O4)])
    r1 = rank(d4 + diffs, p); r2 = rank(d4 + diffs + [O4], p)
    print(f"lam={lam}: rank dPhi = {X.rank}; dim W = {rW}; order 3 vanishes; order 4: variations in W: {r1 == rW}; "
          f"O4 in W: {r2 == r1}  -> fourth-order obstruction {'VANISHES' if r2 == r1 else 'NONZERO'}  ({time.time()-t0:.0f}s)", flush=True)
