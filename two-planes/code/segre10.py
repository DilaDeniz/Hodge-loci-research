"""Cubic tenfolds X containing the Segre fivefold Z = P^2 x P^3 in P^11 (x_jk = u_j v_k).
I(Z) is in the Gorenstein ideal of [Z] (directions in I(Z)_3 are tangent to V_Z inside NL), so the period
functional phi_Z kills I(Z) + J_f.  B = C[Z]/(J_f|_Z), sigma = 6.  If dim B_6 = 1, phi_Z is the functional on B_6;
codim T_X V_Z = dim B_3 and codim T_X NL([Z]) = rank of B_3 x B_3 -> B_6."""
import random, itertools, sys
from flint import nmod_mat
PR = 1000003
rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
VARS = [(j, k) for j in range(3) for k in range(4)]; IX = {v: i for i, v in enumerate(VARS)}
def mono(*vs):
    e = [0] * 12
    for v in vs: e[IX[v]] += 1
    return tuple(e)
def padd(P, Q, c=1):
    R = dict(P)
    for m, x in Q.items(): R[m] = (R.get(m, 0) + c * x) % PR
    return {m: x for m, x in R.items() if x}
def pmul(P, Q):
    R = {}
    for m1, a in P.items():
        for m2, b in Q.items():
            m = tuple(x + y for x, y in zip(m1, m2)); R[m] = (R.get(m, 0) + a * b) % PR
    return {m: x for m, x in R.items() if x}
f = {}
for (j1, j2) in itertools.combinations(range(3), 2):
    for (k1, k2) in itertools.combinations(range(4), 2):
        mu = {mono((j1, k1), (j2, k2)): 1, mono((j1, k2), (j2, k1)): PR - 1}
        lin = {mono(v): rng.randrange(PR) for v in VARS}
        f = padd(f, pmul(mu, lin))
def deriv(P, i):
    R = {}
    for m, c in P.items():
        if m[i]:
            mm = list(m); mm[i] -= 1; R[tuple(mm)] = (R.get(tuple(mm), 0) + c * m[i]) % PR
    return R
def restrict(P):
    R = {}
    for m, c in P.items():
        a = [0, 0, 0]; b = [0, 0, 0, 0]
        for i, e in enumerate(m):
            if e: j, k = VARS[i]; a[j] += e; b[k] += e
        key = (tuple(a), tuple(b)); R[key] = (R.get(key, 0) + c) % PR
    return {m: x for m, x in R.items() if x}
G = [restrict(deriv(f, i)) for i in range(12)]
def segmonos(t):
    A = [a for a in itertools.product(range(t + 1), repeat=3) if sum(a) == t]
    Bm = [b for b in itertools.product(range(t + 1), repeat=4) if sum(b) == t]
    return [(a, b) for a in A for b in Bm]
def jmat(t):
    tgt = segmonos(t); tix = {m: i for i, m in enumerate(tgt)}
    src = segmonos(t - 2) if t >= 2 else []
    M = nmod_mat(len(tgt), max(1, len(G) * len(src)), PR); c = 0
    for g in G:
        for (a, b) in src:
            for (ga, gb), x in g.items():
                key = (tuple(p + q for p, q in zip(a, ga)), tuple(p + q for p, q in zip(b, gb)))
                M[tix[key], c] = (int(M[tix[key], c]) + x) % PR
            c += 1
    return M, tgt, tix
dims = {}
for t in range(0, 8):
    if t < 2:
        dims[t] = len(segmonos(t)); continue
    M, tgt, tix = jmat(t); dims[t] = len(tgt) - M.rank()
    print(f"dim B_{t} = {dims[t]}  (C[Z]_{t} = {len(tgt)})", flush=True)
if dims[6] == 1:
    M6, tgt6, tix6 = jmat(6)
    X, nul = M6.transpose().nullspace()
    phi = [int(X[i, 0]) for i in range(len(tgt6))]
    T3 = segmonos(3)
    P = nmod_mat(len(T3), len(T3), PR)
    for i, (a1, b1) in enumerate(T3):
        for j, (a2, b2) in enumerate(T3):
            key = (tuple(p + q for p, q in zip(a1, a2)), tuple(p + q for p, q in zip(b1, b2)))
            P[i, j] = phi[tix6[key]]
    print(f"codim T_X V_Z = dim B_3 = {dims[3]};  codim T_X NL([Z]) = rank of the pairing = {P.rank()}", flush=True)
    # Hilbert function of the Gorenstein algebra A_[Z]: rank of C[Z]_t x C[Z]_{6-t} -> B_6
    hf = []
    for t in range(0, 7):
        Ta, Tb = segmonos(t), segmonos(6 - t)
        Q = nmod_mat(len(Ta), len(Tb), PR)
        for i, (a1, b1) in enumerate(Ta):
            for j, (a2, b2) in enumerate(Tb):
                key = (tuple(p + q for p, q in zip(a1, a2)), tuple(p + q for p, q in zip(b1, b2)))
                Q[i, j] = phi[tix6[key]]
        hf.append(Q.rank())
    print(f"Hilbert function of A_[Z]: {hf}", flush=True)
