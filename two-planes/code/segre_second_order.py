"""Second-order obstruction of NL([S]) along L_S, for S = P^2 x P^2 in a cubic eightfold X (exact mod p).
ker dPhi_S = T L_S + C.E,  coker = I_S(2) = <nine minors m_k, x_9 x_j>  (19-dimensional).
Localisation on S (same derivation as Lemma 'nodes' of the note; psi_S vanishes on I_S^2 and satisfies Griffiths reduction):
   psi_S(m_k E^2)   = (1/5) phi_S( sum_c c_c * (d m_k/d x_c)|_S ),   where  E^2|_S = sum_c c_c (df/dx_c)|_S ;
   psi_S(x_9 x_j E^2) = (1/5) phi_S( c'_9 ),                          where  x_j E^2|_S = sum_c c'_c (df/dx_c)|_S .
The result must not depend on the choice of the c's: we add random syzygies and compare.
usage: python3 segre_second_order.py SEED"""
import sys, random, itertools
from flint import nmod_mat
exec(open("segre_locus.py").read().split("# J restricted to S, degrees 3 and 5")[0])
B.update({d: bimons(d) for d in range(6, 8)}); IDX.update({d: {m: i for i, m in enumerate(B[d])} for d in (6, 7)})
inv5 = pow(5, p - 2, p)
J5 = [mul({m: 1}, g) for g in dF for m in B[3]]
K, nul = nmod_mat(len(J5), len(B[5]), [x for g in J5 for x in vec(g, 5)], p).nullspace(); assert nul == 1
phi = [int(K[i, 0]) for i in range(len(B[5]))]
phiS = lambda F: sum(phi[IDX[5][e]] * c for e, c in F.items()) % p
# E: phi_S(E * V_22) = 0, E not in J_3|_S
rows = [[phi[IDX[5][add(g, h)]] for g in B[3]] for h in B[2]]
Kk, nulk = nmod_mat(len(B[2]), len(B[3]), [x for r in rows for x in r], p).nullspace()
J3 = [mul({m: 1}, g) for g in dF for m in B[1]]
J3m = nmod_mat(len(J3), len(B[3]), [x for g in J3 for x in vec(g, 3)], p); r3 = J3m.rank()
print(f"[seed {seed}] dim ker dPhi_S on S = {nulk} (= {r3} + 1);  codim T L_S = {100 - r3}, codim T NL = {100 - nulk}")
E = None
for col in range(nulk):
    cand = {B[3][i]: int(Kk[i, col]) for i in range(len(B[3])) if int(Kk[i, col])}
    if nmod_mat(len(J3) + 1, len(B[3]), [x for g in J3 for x in vec(g, 3)] + vec(cand, 3), p).rank() == r3 + 1: E = cand; break
E2 = mul(E, E)
def divide(target, d, randomize=False):
    """target in V_dd; return c_c (c = 0..9) in V_(d-2,d-2) with sum c_c dF_c = target; optionally add a random syzygy"""
    cols = [(c, m) for c in range(10) for m in B[d - 2]]
    A = nmod_mat(len(B[d]), len(cols), [0] * (len(B[d]) * len(cols)), p)
    for j, (c, m) in enumerate(cols):
        for e, v in mul({m: 1}, dF[c]).items(): A[IDX[d][e], j] = v
    b = nmod_mat(len(B[d]), 1, vec(target, d), p)
    R = nmod_mat(len(B[d]), len(cols) + 1, [0] * (len(B[d]) * (len(cols) + 1)), p)
    for i in range(len(B[d])):
        for j in range(len(cols)): R[i, j] = A[i, j]
        R[i, len(cols)] = b[i, 0]
    Rr, rk = R.rref()
    sol = [0] * len(cols)
    for i in range(rk):
        j = next(j for j in range(len(cols) + 1) if int(Rr[i, j]) != 0)
        assert j < len(cols), "target not in the ideal"
        sol[j] = int(Rr[i, len(cols)])
    if randomize:
        Ks, ns = A.nullspace()
        for t in range(ns):
            w = rnd.randint(1, p - 1)
            for j in range(len(cols)): sol[j] = (sol[j] + w * int(Ks[j, t])) % p
    out = [dict() for _ in range(10)]
    for j, (c, m) in enumerate(cols):
        if sol[j]: out[c][m] = sol[j]
    return out
res = []
for trial in (False, True):
    II = []
    cs = divide(E2, 6, trial)
    for mn in minors:
        tr = {}
        for c in range(9): tr = padd(tr, mul(cs[c], dminor(mn, c)))
        II.append(phiS(tr) * inv5 % p)
    for j in range(9):
        cs2 = divide(mul(xS(j), E2), 7, trial)
        II.append(phiS(cs2[9]) * inv5 % p)
    res.append(II)
print("   II_S on the 9 minors  :", res[0][:9])
print("   II_S on x_9 x_j, j<9  :", res[0][9:])
print("   independent of the choice of the division (random syzygies added):", res[0] == res[1])
print(f"   II_S nonzero components: {sum(1 for v in res[0] if v)}/18  (x_9^2 omitted: x_9 E^2 restricted to S vanishes)")
