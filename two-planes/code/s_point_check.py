"""Conjecture S for k-planes meeting in a point (c = k): II along two cokernel directions against the localisation formulas.
R = {r1, r2}, l_r = linear part of the quadric's R-coefficient, lp_r its x_p-coefficient, lhat = l_2 - (lp_2/lp_1) l_1.
  P  = y1^(k-2) y2 x_r2                              : II = -(lp_1 det N/((k+1) s_1)) lambda(lambda - lambda_c), lambda_c = (-1)^(k+1)
  P' = y1^(k-4) y2 (g_2 G2_r1 - g_1 G2_r2), g_r = y1 lp_r + y2 qpp_r x_p : II = lambda(lambda u + v),
       u = -lp_1^2 Ghat/((k+1)s_1), v = (lp_1^2 Ghat - det N Sigma)/((k+1)s_2),
       Ghat = lhat^B adj(N) lhat^A, Sigma = S(lp_2, -lp_1), S_rr' = l_r^(r') + l_r'^(r).
usage: python3 s_point_check.py k seed"""
import sys, os, io, contextlib, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ci_obstr as O
from ci_planes import PR, pmul, padd, nmod_mat
inv = lambda a: pow(a % PR, PR - 2, PR)
k, seed = int(sys.argv[1]), int(sys.argv[2]); c = k
t0 = time.time()
X = O.TwoPlanesCI([2, 3], k, c, seed)
Ps, As, M1, M2 = X.dphi()
nP, nA = len(Ps), len(As)
y1, y2 = X.nx, X.nx + 1; nv = X.nv
K1, K2 = O.kernel(M1), O.kernel(M2)
n1, n2 = len(K2), len(K1)
MK2 = [O.matvec(M1, v) for v in K2]; MK1 = [O.matvec(M2, v) for v in K1]
Cm = nmod_mat(nP, n1 + n2, PR)
for i in range(nP):
    for a in range(n1): Cm[i, a] = MK2[a][i]
    for b in range(n2): Cm[i, n1 + b] = (-MK1[b][i]) % PR
iy = next(i for i, m in enumerate(Ps) if m[y1] == k - 1)
for sv in O.kernel(Cm):
    e1 = [sum(sv[a] * K2[a][j] for a in range(n1)) % PR for j in range(nA)]
    img = O.matvec(M1, e1)
    if img[iy]: break
e2 = [sum(sv[n1 + b] * K1[b][j] for b in range(n2)) % PR for j in range(nA)]
sc = inv(img[iy])
E1 = O.vec_to_poly([x * sc for x in e1], As); E2 = O.vec_to_poly([x * sc for x in e2], As)
def mono(*idx): return {tuple(sum(1 for t in idx if t == s) for s in range(nv)): 1}
def II(P):
    out = []
    for (Ea, Eb) in ((E1, E1), (E1, E2), (E2, E2)):
        PQ = pmul(P, pmul(Ea, Eb)); out.append((X.P1.theta1(PQ), X.P2.theta1(PQ)))
    t11, t12, t22 = out
    return [x % PR for x in (t22[0], -2 * t12[0] + t22[1], t11[0] - 2 * t12[1], t11[1])]
A, B, (p,), (r1, r2) = X.A, X.B, X.C, X.R
z = tuple([0] * nv)
N = [[X.Lc[0][(a, b)].get(z, 0) for b in B] for a in A]
def co(poly, i): return poly.get(tuple(1 if s == i else 0 for s in range(nv)), 0)
l = {r: X.Qc[0][r] for r in (r1, r2)}; q = {r: X.Qc[1][r] for r in (r1, r2)}
lp1, lp2 = co(l[r1], p), co(l[r2], p)
lhat = lambda idx: [(co(l[r2], i) - lp2 * inv(lp1) * co(l[r1], i)) % PR for i in idx]
M = nmod_mat(k, k, [x % PR for r in N for x in r], PR); detN = int(M.det()); adj = M.inv() * detN
hA, hB = lhat(A), lhat(B)
Ghat = sum(hB[j] * int(adj[j, i]) * hA[i] for i in range(k) for j in range(k)) % PR
S = lambda r, rr: (co(l[r], rr) + co(l[rr], r)) % PR
Sig = (lp2 * lp2 * S(r1, r1) - 2 * lp1 * lp2 * S(r1, r2) + lp1 * lp1 * S(r2, r2)) % PR
lam_c = (-1) ** (k + 1)
c1 = II(pmul(mono(*([y1] * (k - 2) + [y2, r2])), {z: 1}))
s1 = (-lp1 * detN) * inv((k + 1) * c1[2]) % PR
print(f"k={k} point case: P = y1^(k-2) y2 x_r2: II = {[O.sgn(x) for x in c1]}, root {O.sgn((-c1[1]) * inv(c1[2]) % PR)} (lambda_c {lam_c}); s_1 = {O.sgn(s1)}", flush=True)
qpp = lambda r: q[r].get(tuple(2 if s == p else 0 for s in range(nv)), 0)
g = {r: padd({tuple(1 if s == y1 else 0 for s in range(nv)): co(l[r], p)}, {tuple(1 if s in (y2, p) else 0 for s in range(nv)): qpp(r)}) for r in (r1, r2)}
def G2(r):
    out = {}
    for m, v in l[r].items():
        if all(m[i] == 0 for i in range(X.nx) if i not in A + [p]): out = padd(out, pmul(mono(y1), {m: v}))
    for m, v in q[r].items():
        if all(m[i] == 0 for i in range(X.nx) if i not in A + [p]): out = padd(out, pmul(mono(y2), {m: v}))
    return out
Pp = pmul(mono(*([y1] * (k - 4) + [y2])), padd(pmul(g[r2], G2(r1)), pmul(g[r1], G2(r2)), -1))
assert all(any(m[a] for a in A) for m in Pp), "P' must vanish on Pi_1"
c2 = II(Pp); u, v = c2[2], c2[1]
s2 = (-1) ** k * s1 % PR
pu = (-lp1 * lp1 * Ghat) * inv((k + 1) * s1) % PR
pv = (lp1 * lp1 * Ghat - detN * Sig) * inv((k + 1) * s2) % PR
print(f"   P' : II = {[O.sgn(x) for x in c2]}; predicted u = {O.sgn(pu)}, v = {O.sgn(pv)}; match: {pu == u and pv == v};"
      f" II(lambda_c) = {O.sgn((u + lam_c * v) % PR)} ({time.time() - t0:.0f}s)", flush=True)
