"""The pairing B = (R_2 x R_2 -> C) of the flag threefold class on a cubic sixfold X containing W = F(1,2;3) (exact mod p).
W = {(a,b) in P^2 x P^2 : a.b = 0} in P^7 = {x_00 + x_11 + x_22 = 0},  C[W]_d = V_{d,d}/(a.b).
Checks: codim (I_W + J)_3 = 9 and rank(R_3 x R_1) = 8 (the known numbers of the flag locus);  then rank B and its kernel.
usage: python3 flag_B.py SEED"""
import sys, random, itertools
import numpy as np
from locN import nullspace, rank
p = 2147483647 if False else 16777213
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
rnd = random.Random(seed)
def mons3(d): return [m for m in itertools.product(range(d + 1), repeat=3) if sum(m) == d]
add = lambda u, v: tuple(x + y for x, y in zip(u, v))
def mul(F, G):
    out = {}
    for e1, c1 in F.items():
        for e2, c2 in G.items():
            e = add(e1, e2); out[e] = (out.get(e, 0) + c1 * c2) % p
    return {e: c for e, c in out.items() if c}
def padd(F, G, s=1):
    out = dict(F)
    for e, c in G.items(): out[e] = (out.get(e, 0) + s * c) % p
    return {e: c for e, c in out.items() if c}
def reduce(F):
    """normal form modulo a.b: no monomial divisible by a2 b2"""
    F = dict(F)
    while True:
        bad = [e for e in F if e[2] and e[5]]
        if not bad: return {e: c for e, c in F.items() if c}
        for e in bad:
            c = F.pop(e)
            if not c: continue
            base = list(e); base[2] -= 1; base[5] -= 1
            for i in (0, 1):
                ee = list(base); ee[i] += 1; ee[3 + i] += 1; ee = tuple(ee)
                F[ee] = (F.get(ee, 0) - c) % p
def basisW(d): return [a + b for a in mons3(d) for b in mons3(d) if not (a[2] and b[2])]
BW = {d: basisW(d) for d in range(1, 5)}; IX = {d: {m: i for i, m in enumerate(BW[d])} for d in BW}
def vec(F, d):
    v = [0] * len(BW[d])
    for e, c in reduce(F).items(): v[IX[d][e]] = c
    return v
# coordinates of P^7: the pairs (i,j) != (2,2);  x_22 = -x_00 - x_11
coords = [(i, j) for i in range(3) for j in range(3) if (i, j) != (2, 2)]
def xW(i, j):
    e = [0] * 6; e[i] = 1; e[3 + j] = 1; return {tuple(e): 1}
minors = [(i, i2, j, j2) for i in range(3) for i2 in range(i + 1, 3) for j in range(3) for j2 in range(j + 1, 3)]
def dminor_full(mn, c):            # d m / d x_c for c in all nine entries, restricted to W
    i, i2, j, j2 = mn; out = {}
    for (u, v, s) in (((i, j), (i2, j2), 1), ((i, j2), (i2, j), -1)):
        if c == u: out = padd(out, xW(*v), s)
        if c == v: out = padd(out, xW(*u), s)
    return out
def dminor(mn, c):                 # chain rule for the substitution x_22 = -x_00 - x_11
    out = dminor_full(mn, c)
    if c in ((0, 0), (1, 1)): out = padd(out, dminor_full(mn, (2, 2)), -1)
    return out
def lin():
    out = {}
    for c in coords: out = padd(out, xW(*c), rnd.randint(-5, 5))
    return out
ls = [lin() for _ in minors]
dF = []
for c in coords:
    g = {}
    for mn, l in zip(minors, ls): g = padd(g, mul(l, dminor(mn, c)))
    dF.append(reduce(g))
def span_rank(gens, d): return rank([vec(g, d) for g in gens], p)
mono = lambda m: {m: 1}
J3 = [mul(mono(m), g) for g in dF for m in BW[1]]
print(f"[seed {seed}] dim C[W]_d, d=1..4: {[len(BW[d]) for d in (1,2,3,4)]};  codim (I_W+J)_3 = {len(BW[3]) - span_rank(J3, 3)}  (flag locus: 9)")
J4 = [mul(mono(m), g) for g in dF for m in BW[2]]
ker, piv = nullspace(np.array([vec(g, 4) for g in J4], dtype=np.int64), p)
assert len(ker) == 1, len(ker)
phi = ker[0]
phiW = lambda F: int(sum(int(phi[IX[4][e]]) * c for e, c in reduce(F).items()) % p)
M31 = [[phiW(mul(mono(g), mono(h))) for h in BW[1]] for g in BW[3]]
print(f"   rank(R_3 x R_1) = {rank(M31, p)}  (codim T NL = 8)")
B = [[phiW(mul(mono(g), mono(h))) for h in BW[2]] for g in BW[2]]
rB = rank(B, p)
J2 = [vec(g, 2) for g in dF]
print(f"   pairing on C[W]_2 (dim {len(BW[2])}): rank B = {rB};  dim J_2|W = {rank(J2, p)};  kernel modulo J_2|W: {len(BW[2]) - rB - rank(J2, p)}")
print(f"   so on S_2 (dim 36): rank B = {rB}, kernel = I_W(2) (9) + J_2 (8) + {36 - 9 - 8 - rB} more")
