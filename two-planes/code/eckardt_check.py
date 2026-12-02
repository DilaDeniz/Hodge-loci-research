"""Cubic eightfolds with an Eckardt point: the period functional of a cone class (exact mod p).
Normal form: f = x7^2 x9 + F(x') + x9 C(x', x9),  x' = (x0..x6, x8).  v = e7 is an Eckardt point, T_v X = {x9 = 0}, the
tangent section is the cone over the sixfold X' = V(F), and iota: x7 -> -x7 is an involution of X.
Take X' with two 3-planes pi_j (general in V_Z for sixfolds) and Pi_j = cone over pi_j.  Then for delta = Pi1 + lam Pi2:
  (E1) phi8 vanishes on the monomials of even degree in x7 and on x7 x9 S_3;
  (E2) phi8(x7 P) = c * phi6(P) for all quartic monomials P in x', with one constant c;
  (E3) rank dPhi8 = rank dPhi6 + rank(B),  B the pairing S_2(x') x S_2(x') -> C given by phi6.
usage: python3 eckardt_check.py PRIME SEED LAM [MODE6]"""
import sys, random, time
from locN import *
p, seed = int(sys.argv[1]), int(sys.argv[2]); lam = sys.argv[3]; mode6 = sys.argv[4] if len(sys.argv) > 4 else "generic"
num, den = (lam.split("/") + ["1"])[:2]; lamp = int(num) * pow(int(den), p - 2, p) % p
rnd = random.Random(seed + 900)
f6, _, _ = make_cubic(6, p, seed, mode6)
X6 = TwoPlanes(6, p, f6, lamp, maxorder=2, seed=seed)
def embed(F):
    out = {}
    for e, c in F.items():
        ee = [0] * 10
        for v in range(7): ee[v] = e[v]
        ee[8] = e[7]; out[tuple(ee)] = c
    return out
ring = Ring(10, p); U = ring.U
C = {m: rnd.randrange(p) for m in mons(2, 10) if m[7] == 0}
f8 = ring.add(embed(f6), ring.mul({U(9): 1}, ring.add(C, {tuple(2 * int(l == 7) for l in range(10)): 1})))
X8 = TwoPlanes(8, p, f8, lamp, maxorder=2, seed=seed)
def phi_full(X, m):
    k = X.k; tot = 0
    for j, pl in enumerate(X.planes):
        if any(m[v] for v in pl.nor): continue
        tot += X.w(j) * int(pl.phibar[pl.IDX[k + 1][tuple(m[v] for v in pl.tan)]])
    return tot % p
S5 = mons(5, 10)
e1 = all(phi_full(X8, m) == 0 for m in S5 if m[7] % 2 == 0 or (m[7] == 1 and m[9] >= 1))
ratios = set(); nz = 0
for P in mons(4, 8):
    a = phi_full(X6, P)
    m8 = list(embed({P: 1}))[0]; m8 = tuple(x + int(i == 7) for i, x in enumerate(m8))
    b = phi_full(X8, m8)
    if a == 0: ratios.add(("zero", b == 0))
    else: ratios.add(b * pow(a, p - 2, p) % p); nz += 1
S2 = mons(2, 8)
B = [[phi_full(X6, tuple(x + y for x, y in zip(P, Q))) for Q in S2] for P in S2]
rB = rank(B, p)
print(f"[p={p} seed={seed} lam={lam} base sixfold: {mode6} point of V_Z]")
print(f"(E1) phi8 = 0 on monomials even in x7 and on x7 x9 S_3: {e1}")
print(f"(E2) phi8(x7 P)/phi6(P) over the quartic monomials with phi6(P) != 0 ({nz} of them): values {sorted(r for r in ratios if not isinstance(r, tuple))}; "
      f"phi8(x7 P) = 0 whenever phi6(P) = 0: {all(r[1] for r in ratios if isinstance(r, tuple))}")
print(f"(E3) rank dPhi8 = {X8.rank};  rank dPhi6 + rank B = {X6.rank} + {rB} = {X6.rank + rB}")
