"""An arc of NL(delta) through an Eckardt cubic eightfold over a sixfold of D (exact mod p).

Let X = V(F(x0..x6,x8) + x9 Q9) be a cubic eightfold whose tangent hyperplane section at v = e7 is the cone over the cubic
sixfold X6 = V(F) (v is an Eckardt point).  If X6 lies in the second component H6 of the Hodge locus of pi1 + lam pi2, then
the cone class is a Hodge class on X and is the flat transport of Pi1 + lam Pi2 (Pi_j = cone over pi_j).  These cubics form a
family E(H6) of codimension 28 + 8 = 36 inside NL(delta).
We start at X1 = an Eckardt cubic over F0 in D (the divisor of sixfolds), take the tangent direction A1 of H6 at F0
transverse to V_Z (computed with the sixfold code), and check on the eightfold:
   A1 lies in ker dPhi;  the second-order equations are solvable;  the third-order obstruction along A1 is exactly zero.
So the Eckardt arc is an arc of NL(delta) leaving V_Z, as the theory says.
The first-order rank increase rho = rank of (P, A) -> psi(P A1 A) on coker x ker is 0, as it must be on D8 (the second-order
obstruction vanishes there); the rank along such arcs is obtained from arc6.py and Theorem R(3) of the note.
usage: python3 eckardt_component.py PRIME SEED LAM"""
import sys, random, time
from locN import *
p, seed = int(sys.argv[1]), int(sys.argv[2]); lam = sys.argv[3]
num, den = (lam.split("/") + ["1"])[:2]; lamp = int(num) * pow(int(den), p - 2, p) % p
t0 = time.time(); rnd = random.Random(seed + 500)
# ---- the sixfold F0 on D and the tangent direction of H6
f6, _, _ = make_cubic(6, p, seed, "D")
X6 = TwoPlanes(6, p, f6, lamp, maxorder=3, seed=seed)
E6 = X6.random_kernel(rnd)
def o3_six(A1):
    c2, obs2, A2 = X6.solve_order(2, [A1]); assert c2, "F0 is not on D"
    return X6.obstruction(3, [A1, A2])[0]
o0 = o3_six(E6)
while True:
    t6 = X6.random_tangent(rnd); d = (o3_six(X6.R.add(E6, t6)) - o0) % p
    if d: break
A1six = X6.R.add(E6, t6, (-o0) * pow(d, p - 2, p) % p)
print(f"[p={p} seed={seed} lam={lam}] sixfold F0 on D: rank dPhi6 = {X6.rank}; tangent direction of H6: third-order term = {o3_six(A1six)}  ({time.time()-t0:.0f}s)", flush=True)
# ---- the eightfold with an Eckardt point at e7
def embed(F):                       # variables x0..x6 -> x0..x6, x7 -> x8
    out = {}
    for e, c in F.items():
        ee = [0] * 10
        for v in range(7): ee[v] = e[v]
        ee[8] = e[7]; out[tuple(ee)] = c
    return out
ring = Ring(10, p)
Q9 = {m: rnd.randrange(p) for m in mons(2, 10)}
f8 = ring.add(embed(f6), ring.mul({ring.U(9): 1}, Q9))
X8 = TwoPlanes(8, p, f8, lamp, maxorder=3, seed=seed)
A1 = embed(A1six)
v1 = np.array([A1.get(m, 0) for m in X8.S[3]], dtype=np.int64)
inker = not np.any(X8.M @ v1 % p)
c2, obs2, A2 = X8.solve_order(2, [A1])
O3 = X8.obstruction(3, [A1, A2]) if c2 else None
print(f"   eightfold X1 (Eckardt point e7, base F0): rank dPhi = {X8.rank}; A1 in ker dPhi: {inker}; "
      f"order 2 solvable: {c2}; third-order obstruction along A1: {None if O3 is None else sum(1 for x in O3 if x)}/{len(X8.coker)} nonzero  ({time.time()-t0:.0f}s)", flush=True)
# ---- rho
k = 4
Psi = np.zeros((len(X8.coker), len(X8.S[3])), dtype=np.int64)
for j, pl in enumerate(X8.planes):
    J1 = pl.jet(A1, 3, 1)
    Psp = [pl.sparse({P: 1}, 1) for P in X8.coker]
    for b, m in enumerate(X8.S[3]):
        msp = pl.sparse({m: 1}, 1)
        if not msp: continue
        J = pl.jmul(J1, msp, 3, 1)
        if not J.comps: continue
        for a, Ps in enumerate(Psp):
            if not Ps: continue
            JP = pl.jmul(J, Ps, 2, 1)
            if JP.comps: Psi[a, b] = (Psi[a, b] + X8.w(j) * pl.theta(1, JP)) % p
K = np.array(X8.ker, dtype=np.int64).T                # 220 x 201
PK = np.zeros((Psi.shape[0], K.shape[1]), dtype=np.int64)
for a in range(Psi.shape[0]):
    PK[a] = (Psi[a][None, :] @ K % p)[0]
rho = rank(PK.tolist(), p)
print(f"   first-order rank increase rho = {rho}  (expected 0 on D8)  ({time.time()-t0:.0f}s)", flush=True)
print(f"RESULT lam={lam}: the Eckardt arc satisfies the equations of NL(delta) to third order: {inker and c2 and O3 is not None and not any(O3)}")
