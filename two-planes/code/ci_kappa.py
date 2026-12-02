"""(2,3) fourfolds with two disjoint planes (c = 3) and planes meeting in a point (c = 2): structure of II(lambda).
c = 3: II(lambda) = lambda(lambda - 1) kappa; test that kappa vanishes when the 3x3 block N of the quadric
       (the pairing of span(Pi1) with span(Pi2)) is singular, and not when it is invertible.
c = 2: II(lambda) = lambda(lambda + 1) Q, Q a quadratic map C^2 -> C^2; resultant of its two components.
c = 1: II(lambda) = lambda(lambda - 1) Q, Q a quadratic map C^2 -> C^3; resultants of pairs of components.
usage: python3 ci_kappa.py"""
import sys, random
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import ci_obstr as O
from ci_planes import PR
import io, contextlib

def quiet(f, *a, **kw):
    with contextlib.redirect_stdout(io.StringIO()):
        return f(*a, **kw)

def II_c3(N, seed):
    import ci_planes as C
    orig = C.TwoPlanesCI
    class TP(orig):
        def __init__(self, degs, k, c, seed=1, removed=None):
            super().__init__(degs, k, c, seed, removed, N)
    O.TwoPlanesCI = TP
    try:
        X, pairs, res = quiet(O.run, [2, 3], 2, 3, seed)
    finally:
        O.TwoPlanesCI = orig
    return res

rng = random.Random(4)
print("c = 3 (disjoint planes):")
for trial in range(3):
    Ninv = [[rng.randrange(PR) for _ in range(3)] for _ in range(3)]
    u = [rng.randrange(PR) for _ in range(3)]; v = [rng.randrange(PR) for _ in range(3)]; w = [rng.randrange(PR) for _ in range(3)]
    Nsing = [[(u[i] * v[j] + w[i] * u[j]) % PR for j in range(3)] for i in range(3)]       # rank 2
    for name, N in (("det N != 0", Ninv), ("rank N = 2", Nsing)):
        res = II_c3(N, 10 + trial)
        co = list(res.values())[0]
        s = lambda x: x if x < PR // 2 else x - PR
        tag = "II = 0" if not any(co) else f"II = {s(co[1])} l + {s(co[2])} l^2  (root {s((-co[1]) * pow(co[2], PR - 2, PR) % PR) if co[2] else None})"
        print(f"   trial {trial}, {name}: {tag}", flush=True)

print("c = 2 (planes meeting in a point):")
for seed in (1, 2):
    X, pairs, res = quiet(O.run, [2, 3], 2, 2, seed)
    # Q_P(a,b) = coefficient of l^2 (II = l(l+1)Q)
    Q = {}
    for (ip, a, b), co in res.items(): Q.setdefault(ip, {})[(a, b)] = co[2]
    # binary forms q_P(s,t) = Q00 s^2 + 2 Q01 s t + Q11 t^2
    forms = [(Q[ip][(0, 0)], 2 * Q[ip][(0, 1)] % PR, Q[ip][(1, 1)]) for ip in sorted(Q)]
    (a1, b1, c1), (a2, b2, c2) = forms[:2]
    res_ = ((a1 * c2 - a2 * c1) ** 2 - (a1 * b2 - a2 * b1) * (b1 * c2 - b2 * c1)) % PR
    print(f"   seed {seed}: {len(forms)} cokernel components; resultant of the two binary quadratic forms = {res_} (nonzero: {res_ != 0})", flush=True)

print("c = 1 (planes meeting in a line):")
for seed in (1, 2):
    X, pairs, res = quiet(O.run, [2, 3], 2, 1, seed)
    Q = {}
    for (ip, a, b), co in res.items(): Q.setdefault(ip, {})[(a, b)] = co[2]
    forms = [(Q[ip][(0, 0)], 2 * Q[ip][(0, 1)] % PR, Q[ip][(1, 1)]) for ip in sorted(Q)]
    rs = []
    for i in range(len(forms)):
        for j in range(i + 1, len(forms)):
            (a1, b1, c1), (a2, b2, c2) = forms[i], forms[j]
            rs.append(((a1 * c2 - a2 * c1) ** 2 - (a1 * b2 - a2 * b1) * (b1 * c2 - b2 * c1)) % PR)
    print(f"   seed {seed}: {len(forms)} cokernel components; pairwise resultants nonzero: {[r != 0 for r in rs]}", flush=True)
