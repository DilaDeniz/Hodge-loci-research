"""Conjecture S for disjoint planes: II along two cokernel directions, against the localisation formulas (exact mod p).
(2,3) complete intersection of dimension 2k with two disjoint k-planes, E1 normalised by phi_1(y1^(k-1) E1) = 1.
  P = y1^(k-2) y2 x_R      : II = -(det N /((k+1) s_1)) lambda (lambda - lambda_c)
  P = y1^(k-3) y2 G2_R     : II = lambda (lambda u + v), u = Gamma/((k+1)s_1), v = (2 l^R det N - Gamma)/((k+1)s_2),
  Gamma = l^B adj(N) l^A, so II(lambda_c) = 2 (Gamma - l^R det N)/((k+1) s_1), a nonzero multiple of disc(f_1)/det N.
usage: python3 s_disjoint_check.py k seed"""
import sys, io, contextlib, time
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import ci_obstr as O
from ci_planes import PR, pmul, padd, pdiff, nmod_mat
k, seed = int(sys.argv[1]), int(sys.argv[2])
c = k + 1
t0 = time.time()
X = O.TwoPlanesCI([2, 3], k, c, seed)
Ps, As, M1, M2 = X.dphi()
nP, nA = len(Ps), len(As)
y1, y2 = X.nx, X.nx + 1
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
sc = pow(img[iy], PR - 2, PR)
E1 = O.vec_to_poly([x * sc for x in e1], As); E2 = O.vec_to_poly([x * sc for x in e2], As)
nv = X.nv
def mono(*idx): return {tuple(sum(1 for t in idx if t == s) for s in range(nv)): 1}
def II_coeffs(P):
    out = []
    for (Ea, Eb) in ((E1, E1), (E1, E2), (E2, E2)):
        PQ = pmul(P, pmul(Ea, Eb)); out.append((X.P1.theta1(PQ), X.P2.theta1(PQ)))
    t11, t12, t22 = out
    return [x % PR for x in (t22[0], (-2 * t12[0] + t22[1]), (t11[0] - 2 * t12[1]), t11[1])]
A, B, R = X.A, X.B, X.R[0]
N = [[X.Lc[0][(a, b)].get(tuple([0] * nv), 0) for b in B] for a in A]
ell = X.Qc[0][R]
def coef(poly, i): return poly.get(tuple(1 if s == i else 0 for s in range(nv)), 0)
lA = [coef(ell, a) for a in A]; lB = [coef(ell, b) for b in B]; lR = coef(ell, R)
M = nmod_mat(k + 1, k + 1, [x % PR for r in N for x in r], PR)
detN = int(M.det()); adj = M.inv() * detN      # adj = det * inv ; cofactor C = adj^T
Gam = sum(lA[i] * lB[j] * int(adj[j, i]) for i in range(k + 1) for j in range(k + 1)) % PR
lam_c = (-1) ** k
Px = pmul(mono(*([y1] * (k - 2) + [y2, R])), {tuple([0] * nv): 1})
cx = II_coeffs(Px)
print(f"k={k}: P = y1^(k-2) y2 xR: II coeffs (l^0..l^3) = {[O.sgn(x) for x in cx]};  root {O.sgn((-cx[1]) * pow(cx[2], PR - 2, PR) % PR)} (lam_c {lam_c})", flush=True)
inv = lambda a: pow(a % PR, PR - 2, PR)
s1 = (-detN) * inv((k + 1) * cx[2]) % PR
print(f"   implied s_1 = {O.sgn(s1)}", flush=True)
GR2 = {}
for m, v in ell.items():
    if any(m[a] for a in A): GR2 = padd(GR2, pmul(mono(y1), {m: v}))
q = X.Qc[1][R]
for m, v in q.items():
    if all(m[i] == 0 for i in range(X.nx) if i not in A): GR2 = padd(GR2, pmul(mono(y2), {m: v}))
P = pmul(mono(*([y1] * (k - 3) + [y2])), GR2)
cp = II_coeffs(P)
u, v = cp[2], cp[1]
print(f"   P = y1^(k-3) y2 G'_R: II coeffs = {[O.sgn(x) for x in cp]};  II(lam_c) = {O.sgn((lam_c*lam_c*u + lam_c*v) % PR)}", flush=True)
s2 = (-1) ** (k + 1) * s1 % PR
for sig in (1, -1):
    pu = (-sig * Gam) * inv((k + 1) * s1) % PR
    pv = (sig * Gam + 2 * lR * detN) * inv((k + 1) * s2) % PR
    print(f"   sigma'={sig}: predicted u={O.sgn(pu)} v={O.sgn(pv)}  match u: {pu == u}, v: {pv == v}", flush=True)
print(f"   ({time.time() - t0:.0f}s)")
