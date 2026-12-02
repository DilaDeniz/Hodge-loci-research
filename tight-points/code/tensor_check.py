#!/usr/bin/env python3
"""
Kunneth check: the external tensor product of pure factorizations is pure.
  (i)  P_1 (l*q, cubic, 2 vars)  ⊠  D_3 (det 3x3, 4 vars)   -> cubic fourfold, expected End = (1,1)⊗(1,4,1) = (1,5,5,1)
  (ii) P_1 ⊠ P_1 ⊠ P_1                                      -> cubic fourfold containing a plane, expected (1,3,3,1)
usage: tensor_check.py [seed]
"""
import sys, random
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import mf_end as M

seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
rng = random.Random(seed)

def embed(p, n_tot, off):
    return {tuple([0] * off + list(k) + [0] * (n_tot - off - len(k))): v for k, v in p.items()}

def emat(A, n_tot, off):
    return [[embed(x, n_tot, off) for x in row] for row in A]

def ident(r, n_tot):
    one = {tuple([0] * n_tot): 1}
    return [[one if i == j else {} for j in range(r)] for i in range(r)]

def kron(A, B, sign=1):
    ra, ca, rb, cb = len(A), len(A[0]), len(B), len(B[0])
    C = [[{} for _ in range(ca * cb)] for _ in range(ra * rb)]
    for i in range(ra):
        for j in range(ca):
            if not A[i][j]:
                continue
            for k in range(rb):
                for l in range(cb):
                    if B[k][l]:
                        C[i * rb + k][j * cb + l] = M.pscale(M.pmul(A[i][j], B[k][l]), sign % M.P)
    return C

def block(TL, TR, BL, BR):
    return [a + b for a, b in zip(TL, TR)] + [a + b for a, b in zip(BL, BR)]

def tensor(Q1, Q2):
    n = Q1.n + Q2.n
    r1, r2 = Q1.r0, Q2.r0
    assert Q1.r0 == Q1.r1 and Q2.r0 == Q2.r1 and Q1.d == Q2.d
    d = Q1.d
    a11, a10 = emat(Q1.d1, n, 0), emat(Q1.d0, n, 0)          # Q1: d1 = delta1 (F1->F0), d0 = delta0
    b11, b10 = emat(Q2.d1, n, Q1.n), emat(Q2.d0, n, Q1.n)
    I1, I2 = ident(r1, n), ident(r2, n)
    # F0 = [Q1^0 Q2^0 ; Q1^1 Q2^1(d)],  F1 = [Q1^1 Q2^0 ; Q1^0 Q2^1]
    D1 = block(kron(a11, I2), kron(I1, b11),
               kron(I1, b10, -1), kron(a10, I2))
    D0 = block(kron(a10, I2), kron(I1, b11, -1),
               kron(I1, b10), kron(a11, I2))
    alpha = [Q1.alpha[i] + Q2.alpha[k] for i in range(r1) for k in range(r2)] + \
            [Q1.beta[j] + Q2.beta[l] - d for j in range(r1) for l in range(r2)]
    beta = [Q1.beta[j] + Q2.alpha[k] for j in range(r1) for k in range(r2)] + \
           [Q1.alpha[i] + Q2.beta[l] for i in range(r1) for l in range(r2)]
    return M.MF(n, d, alpha, beta, D1, D0, name=f"({Q1.name}) ⊠ ({Q2.name})")

def rand_lin(n):
    return {tuple(1 if k == i else 0 for k in range(n)): rng.randrange(1, M.P) for i in range(n)}

def P1():
    return M.MF(2, 3, [0], [1], [[M.rand_form(2, 1, rng)]], [[M.rand_form(2, 2, rng)]], name="P_1")

def D3():
    A = [[rand_lin(4) for _ in range(3)] for _ in range(3)]
    return M.MF(4, 3, [0] * 3, [1] * 3, A, M.adjugate(A), name="D_3")

def run(Q, sigma, expect):
    ok, f = Q.check()
    print(f"== {Q.name}: N={Q.n}, ranks ({Q.r0},{Q.r1}), delta^2 = f*I: {ok}", flush=True)
    ev, od = M.end_star(Q, range(0, sigma + 1), range(-2, sigma - Q.d + 3))
    hv = [ev[t][0] for t in range(sigma + 1)]
    pure = all(ev[t][0] == ev[t][1] for t in ev) and all(v == 0 for v in od.values())
    print(f"   End^ev = {hv}  expected {expect}  match: {hv == expect}   odd = {list(od.values())}   PURE: {pure}\n", flush=True)

run(tensor(P1(), D3()), 3, [1, 5, 5, 1])
run(tensor(tensor(P1(), P1()), P1()), 3, [1, 3, 3, 1])
