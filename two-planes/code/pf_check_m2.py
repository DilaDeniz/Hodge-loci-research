"""m = 2: the cubics Pf [[0, M], [-M^T, L']] (M the 2x4 matrix of the quartic scroll S(2,2), L' skew 4x4 of
linear forms on P^5) vanish on S and span I(S)_3; so every cubic fourfold through S(2,2) is Pfaffian."""
import random, itertools
from flint import nmod_mat
PR = 1000003; N = 6; rng = random.Random(3)
def mono(*ks):
    e = [0] * N
    for k in ks: e[k] += 1
    return tuple(e)
def pmul(P, Q):
    out = {}
    for a, x in P.items():
        for b, y in Q.items():
            e = tuple(i + j for i, j in zip(a, b)); out[e] = (out.get(e, 0) + x * y) % PR
    return {e: c for e, c in out.items() if c}
def padd(P, Q, s=1):
    out = dict(P)
    for e, c in Q.items(): out[e] = (out.get(e, 0) + s * c) % PR
    return {e: c for e, c in out.items() if c}
def pf(A, idx):
    if not idx: return {tuple([0] * N): 1}
    i0 = idx[0]; out = {}
    for k, j in enumerate(idx[1:]):
        rest = [x for x in idx[1:] if x != j]
        out = padd(out, pmul(A[i0][j], pf(A, rest)), 1 if k % 2 == 0 else -1)
    return out
# coordinates x0,x1,x2 (block 1), y0,y1,y2 (block 2); matrix rows (x1, x2, y1, y2) / (x0, x1, y0, y1)
var = lambda i: {mono(i): 1}
M = [[var(1), var(2), var(4), var(5)], [var(0), var(1), var(3), var(4)]]
def onS(P):  # S: x_i = l s^i t^(2-i), y_i = k s^i t^(2-i); substitute random points
    for _ in range(5):
        l, k, s, t = [rng.randrange(1, PR) for _ in range(4)]
        pt = [l * pow(s, i, PR) * pow(t, 2 - i, PR) for i in range(3)] + [k * pow(s, i, PR) * pow(t, 2 - i, PR) for i in range(3)]
        v = sum(c * eval_m(e, pt) for e, c in P.items()) % PR
        if v: return False
    return True
def eval_m(e, pt):
    r = 1
    for i, k in enumerate(e): r = r * pow(pt[i], k, PR) % PR
    return r
cub = sorted(set(mono(*a) for a in itertools.combinations_with_replacement(range(N), 3)))
cix = {e: i for i, e in enumerate(cub)}
rows = []
for trial in range(40):
    A = [[{} for _ in range(6)] for _ in range(6)]
    for i in range(2):
        for j in range(4):
            A[i][2 + j] = M[i][j]; A[2 + j][i] = {e: (-c) % PR for e, c in M[i][j].items()}
    for i in range(4):
        for j in range(i + 1, 4):
            L = {mono(k): rng.randrange(PR) for k in range(N)}
            A[2 + i][2 + j] = L; A[2 + j][2 + i] = {e: (-c) % PR for e, c in L.items()}
    P = pf(A, list(range(6)))
    assert onS(P), "Pfaffian does not vanish on S"
    rows.append(P)
Mx = nmod_mat(len(rows), len(cub), PR)
for r, P in enumerate(rows):
    for e, c in P.items(): Mx[r, cix[e]] = c
print("Pfaffians vanish on S(2,2); rank of their span =", Mx.rank(), "; dim I(S)_3 = 56 - 28 =", 56 - 28)
