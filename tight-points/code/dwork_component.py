#!/usr/bin/env python3
"""
Decides whether the Dwork pencil is a component of NL(tau)_red (class + Galois conjugate, sextic fourfolds).
Z = {k in K_y : Q_c(k) = 0, c in L_y} contains the tangent cone at y of T ∩ V(Q) (see dwork_next_order.py).
L0 = J_6 + C*y (tangent space of the GL-orbit of the pencil) lies in Z.  If at a general z in L0 the
Zariski tangent space of Z, ker(k -> (B_c(z,k))_{c in L_y}) on K_y, has dimension 37, then every
component W of NL(tau) containing the pencil has dim W <= 37, i.e. W = GL.pencil.
"""
import sys, random, itertools
from flint import nmod_mat
P = 32003
rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
inv18 = pow(18, P - 2, P)
def monos(n, t):
    out = []
    for c in itertools.combinations_with_replacement(range(n), t):
        e = [0] * n
        for i in c: e[i] += 1
        out.append(tuple(e))
    return out
S6 = monos(6, 6); n6 = len(S6)
def kernel_basis(A):
    X, nul = A.nullspace()
    return nmod_mat(A.ncols(), nul, [int(X[i, j]) for i in range(A.ncols()) for j in range(nul)], P), nul
u, v, u2, v2 = [rng.randrange(1, P) for _ in range(4)]
phi = {(0, 0, 2, 3, 3, 4): u, (4, 4, 0, 1, 1, 2): v, (4, 4, 2, 1, 1, 0): u2, (0, 0, 4, 3, 3, 2): v2}
phi1 = lambda g: phi.get(g, 0) if max(g) <= 4 else 0
def psi2(b):
    big = [k for k in range(6) if b[k] >= 6]
    if len(big) != 1 or b[big[0]] > 10: return 0
    k = big[0]
    g = tuple(b[i] - (6 if i == k else 0) for i in range(6))
    return (b[k] - 5) * inv18 % P * phi1(g) % P
def hankel(poly):
    flat = [0] * (n6 * n6)
    for m, c in poly.items():
        for i1, m1 in enumerate(S6):
            for i2, m2 in enumerate(S6):
                w = psi2(tuple(a + b + e for a, b, e in zip(m1, m2, m)))
                if w: flat[i1 * n6 + i2] = (flat[i1 * n6 + i2] + c * w) % P
    return nmod_mat(n6, n6, flat, P)
C = nmod_mat(n6, n6, [phi1(tuple(a + b for a, b in zip(m1, m2))) for m1 in S6 for m2 in S6], P)
print("h_tau(6) at Fermat:", C.rank())
Tb, nT = kernel_basis(C)
y = tuple([1] * 6)
M = Tb.transpose() * hankel({y: 1}) * Tb
Kc, nK = kernel_basis(M); Lc, nL = kernel_basis(M.transpose())
print(f"dim T = {nT}, dim K_y = {nK}, dim L_y = {nL}")
J = [tuple(5 * (i == k) + (i == l) for i in range(6)) for k in range(6) for l in range(6)]
for trial in range(2):
    z = {j: rng.randrange(1, P) for j in J}
    z[y] = rng.randrange(1, P)
    Hz = hankel(z)
    B = Lc.transpose() * Tb.transpose() * Hz * Tb * Kc      # rows c in L_y, cols k in K_y
    r = B.rank()
    print(f"trial {trial}: rank of k -> B_c(z,k) = {r};  Zariski tangent of Z at z: {nK - r}   (orbit of pencil: 37)")
