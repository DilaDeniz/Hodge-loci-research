#!/usr/bin/env python3
"""
Purity test for the block factorizations (Theorem W / Theorem 10 blocks).

  P_a : rank-one factorization (g, h) of g*h in 2 variables
  D_d : (A, adj A), A a d x d matrix of linear forms in 4 variables (determinantal surface)
  P   : (Omega, Omega^#), Omega a 6 x 6 skew matrix of linear forms in 6 variables (Pfaffian cubic fourfold)
  ctrl: one-variable factorization (x^c, x^{d-c})  -- N odd, never pure (control)

For each block we print dim Hom(Q,Q(t)), the image of S_t, and dim Hom(Q,Q(t)[1]),
over the full window allowed by Serre duality (N even: even t <-> sigma - t, odd t <-> sigma - d - t).
usage: blocks_purity.py [seed]
"""
import sys, random, time
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import mf_end as M

seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
which = sys.argv[2] if len(sys.argv) > 2 else "all"
rng = random.Random(seed)

def rand_lin(n):
    return {tuple(1 if k == i else 0 for k in range(n)): rng.randrange(1, M.P) for i in range(n)}

def report(Q, sigma, tev, todd, expect=None):
    ok, f = Q.check()
    print(f"== {Q.name}: N={Q.n} d={Q.d} ranks ({Q.r0},{Q.r1}) sigma={sigma}  delta^2=f*I: {ok}", flush=True)
    t0 = time.time()
    ev, od = M.end_star(Q, tev, todd)
    hv = [ev[t][0] for t in tev]
    pure = all(ev[t][0] == ev[t][1] for t in tev) and all(v == 0 for v in od.values())
    sym = (sigma is not None) and all(ev[t][0] == ev[sigma - t][0] for t in tev if (sigma - t) in ev)
    print(f"   Hilbert function of End^ev: {hv}   odd: {[od[t] for t in todd]}")
    print(f"   cyclic (S onto End^ev): {all(ev[t][0]==ev[t][1] for t in tev)}   odd part zero: {all(v==0 for v in od.values())}"
          f"   symmetric about sigma: {sym}   PURE: {pure}   ({time.time()-t0:.1f}s)")
    if expect is not None:
        print(f"   expected A_tau: {expect}  match: {hv[:len(expect)] == expect}")
    print(flush=True)
    return pure

results = {}

# ---- P_a : rank one in two variables
for d, a in ([] if which in ("pfaff", "d5") else  [(3, 1), (4, 2), (5, 2), (6, 3)]):
    n = 2
    g = M.rand_form(n, a, rng); h = M.rand_form(n, d - a, rng)
    Q = M.MF(n, d, [0], [a], [[g]], [[h]], name=f"P_{a} in degree {d}")
    sigma = d - 2
    results[Q.name] = report(Q, sigma, range(0, sigma + 2), range(-max(a, d - a), sigma - d + max(a, d - a) + 1),
                             expect=[min(t + 1, a, d - a, d - 1 - t) for t in range(sigma + 1)])

# ---- D_d : determinantal surfaces
for d in ([] if which == "pfaff" else ([3, 4] if which == "small" else ([5] if which == "d5" else [3, 4, 5]))):
    n = 4
    A = [[rand_lin(n) for _ in range(d)] for _ in range(d)]
    adj = M.adjugate(A)
    Q = M.MF(n, d, [0] * d, [1] * d, A, adj, name=f"D_{d} (det {d}x{d}, surface)")
    sigma = 2 * (d - 2)
    results[Q.name] = report(Q, sigma, range(0, sigma + 2), range(1 - d, sigma))

# ---- P : Pfaffian cubic fourfold
if which == "d5":
    print("SUMMARY (pure blocks):", results); sys.exit(0)
n = 6
M.NVARS_GLOBAL[0] = n
Om = [[{} for _ in range(6)] for _ in range(6)]
for i in range(6):
    for j in range(i + 1, 6):
        l = rand_lin(n)
        Om[i][j] = l
        Om[j][i] = M.pscale(l, M.P - 1)
pf = M.pfaff(Om)
# Omega^#: (i,j) entry = sign * Pf of Omega with rows/cols i,j removed; fix the sign convention by testing
def sharp(conv):
    S = [[{} for _ in range(6)] for _ in range(6)]
    for i in range(6):
        for j in range(6):
            if i == j:
                continue
            idx = [k for k in range(6) if k not in (i, j)]
            sub = [[Om[a][b] for b in idx] for a in idx]
            s = conv(i, j)
            S[i][j] = M.pscale(M.pfaff(sub), s % M.P)
    return S
conv_list = [lambda i, j: (-1) ** (i + j + (1 if i < j else 0)),
             lambda i, j: (-1) ** (i + j + (1 if i > j else 0)),
             lambda i, j: (-1) ** (i + j),
             lambda i, j: -(-1) ** (i + j)]
for conv in conv_list:
    S = sharp(conv)
    prod = M.matmul(Om, S)
    if all(prod[i][j] == (pf if i == j else {}) for i in range(6) for j in range(6)):
        break
    S2 = [[M.pscale(S[i][j], M.P - 1) for j in range(6)] for i in range(6)]
    prod = M.matmul(Om, S2)
    if all(prod[i][j] == (pf if i == j else {}) for i in range(6) for j in range(6)):
        S = S2
        break
Q = M.MF(n, 3, [0] * 6, [1] * 6, Om, S, name="P (Pfaffian 6x6, cubic fourfold)")
results[Q.name] = report(Q, 3, range(0, 4), range(-2, 1), expect=[1, 6, 6, 1])
print("   (Serre duality, N=6 even: H^ev_4 = (H^ev_{-1})^* = 0, H^odd_t = (H^odd_{-t})^* for t=1,2)")

# ---- control: one variable (N odd)
for d, c in [(4, 2), (5, 2)]:
    n = 1
    Q = M.MF(1, d, [0], [c], [[{(c,): 1}]], [[{(d - c,): 1}]], name=f"control x^{c}*x^{d-c} (one variable)")
    report(Q, None, range(0, d), range(-d, d))

print("SUMMARY (pure blocks):")
for k, v in results.items():
    print(f"  {k:40s} pure = {v}")
