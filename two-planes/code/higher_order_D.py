"""Obstructions of order 3 and 4 for NL(Pi1 + lam Pi2) at points of the vanishing locus of the second-order obstruction.
Let X0 be such a point (D for n = 6, D8 for n = 8), ker dPhi = T V_Z + C.E, and W = image of the differential of the
second-order obstruction along V_Z (rank 1 for n = 6, rank 7 for n = 8).
  order 3:  O3(E + t), t in T V_Z, sweeps the affine space O3(E) + W.  A component of NL other than V_Z through X0
            requires 0 in O3(E) + W.
  order 4:  choose t with O3(E + t) = 0, solve orders 2 and 3, and compute O4.  Changing A_2 by tangent vectors of V_Z
            moves O4 inside W.  A component other than V_Z through X0 requires O4 in W.
usage: python3 higher_order_D.py n PRIME SEED LAM [MODE] [MAXORDER]      MODE: D (default) or cone (n = 8)"""
import sys, random, time
from locN import *
n, p, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
lam = sys.argv[4]; mode = sys.argv[5] if len(sys.argv) > 5 else "D"; mo = int(sys.argv[6]) if len(sys.argv) > 6 else 4
num, den = (lam.split("/") + ["1"])[:2]; lamp = int(num) * pow(int(den), p - 2, p) % p
t0 = time.time(); rnd = random.Random(seed + 1000)
T = lambda: f"({time.time()-t0:.0f}s)"
f, Lc, Q = make_cubic(n, p, seed, mode)
X = TwoPlanes(n, p, f, lamp, maxorder=mo, seed=seed)
print(f"[n={n} p={p} seed={seed} lam={lam} mode={mode}] rank dPhi = {X.rank};  coker monomials: {len(X.coker)}", flush=True)
E = X.random_kernel(rnd)
def order3(A1):
    c2, obs2, A2 = X.solve_order(2, [A1])
    assert c2, f"second-order obstruction nonzero: {sum(1 for v in obs2 if v)} components"
    return A2, X.obstruction(3, [A1, A2])
A2, O3E = order3(E)
print(f"   order 2: obstruction vanishes.  order 3: O3(E) has {sum(1 for x in O3E if x)}/{len(O3E)} nonzero components  {T()}", flush=True)
ts, diffs = [], []
NT = 3 if n == 6 else 9
for i in range(NT):
    t = X.random_tangent(rnd)
    _, Oi = order3(X.R.add(E, t))
    ts.append(t); diffs.append([(a - b) % p for a, b in zip(Oi, O3E)])
rW = rank(diffs, p); rWE = rank(diffs + [O3E], p)
print(f"   order 3: dim W = {rW} (from {NT} tangent directions);  dim (W + O3(E)) = {rWE}  {T()}", flush=True)
if rWE > rW:
    print(f"RESULT n={n} lam={lam}: the third-order obstruction is NONZERO at this point"); sys.exit()
print(f"   -> the third-order obstruction vanishes at this point", flush=True)
if mo < 4: sys.exit()
# t* with O3(E + t*) = 0:  sum_i c_i diffs_i = -O3(E)
Dm = np.array(diffs, dtype=np.int64).T
c, ok, _ = solve(Dm, (-np.array(O3E, dtype=np.int64)) % p, p); assert ok
tstar = {}
for ci, t in zip(c, ts):
    if ci: tstar = X.R.add(tstar, t, int(ci))
A1 = X.R.add(E, tstar)
def order4(A1, A2shift=None):
    c2, obs2, A2 = X.solve_order(2, [A1]); assert c2
    if A2shift: A2 = X.R.add(A2, A2shift)
    c3, obs3, A3 = X.solve_order(3, [A1, A2])
    assert c3, f"third-order equations not solvable: {sum(1 for v in obs3 if v)} components"
    return X.obstruction(4, [A1, A2, A3])
O4 = order4(A1)
print(f"   order 3 solved with A1 = E + t*.  order 4: O4 has {sum(1 for x in O4 if x)}/{len(O4)} nonzero components  {T()}", flush=True)
d4 = []
NV = 2 if n == 6 else 8
for i in range(NV):
    Oi = order4(A1, X.random_tangent(rnd))
    d4.append([(a - b) % p for a, b in zip(Oi, O4)])
    print(f"   order 4, A2 moved along V_Z ({i+1}): dim span = {rank(d4, p)}, dim (span + W) = {rank(d4 + diffs, p)}, "
          f"dim (span + W + O4) = {rank(d4 + diffs + [O4], p)}  {T()}", flush=True)
r1 = rank(d4 + diffs, p); r2 = rank(d4 + diffs + [O4], p)
print(f"RESULT n={n} lam={lam}: dim W = {rW}; variations of O4 lie in W: {r1 == rW}; O4 in W: {r2 == r1}   -> " +
      ("the fourth-order obstruction vanishes at this point" if r2 == r1 else "the fourth-order obstruction is NONZERO at this point"))
