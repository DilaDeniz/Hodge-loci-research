#!/usr/bin/env python3
"""
Second-order test at the Fermat point for the Dwork-pencil class (sextic fourfolds, d=6, m=2, sigma=12).

NL(tau) near f = Fermat is cut out by F_P(g) = sum_k c_k psi_k(P g^k), P in S_6 (= S_{sigma-d}),
psi_1 = phi (pole order 3, the Gorenstein functional), psi_2 = pole order 4.
For P in (I_tau)_6 the linear term vanishes, so Q_P(g) = psi_2(P g^2) is a leading form and the
tangent cone C of NL(tau) lies in  T ∩ V(Q_P : P in (I_tau)_6),  T = (I_tau)_6.

Fermat reduction:  x^b Omega/f^4 == ((b_k - 5)/18) x^{b - 6e_k} Omega/f^3  when exactly one b_k >= 6
(b_k <= 10, the others <= 4); every other monomial of degree 18 pairs to zero with a (2,2) class.

Test: y = prod x_i (direction of the Dwork pencil).  K_y = {g in T : psi_2(P y g) = 0 for all P in (I_tau)_6}
is the Zariski tangent space at y of T ∩ V(Q).  It contains J_6 + C*y (dimension 37, the tangent space of
the GL-orbit of the pencil).  If dim K_y = 37, every component of NL(tau) containing the pencil is the
pencil itself (dimension 37 in S_6), while T has codimension h_tau(6) < 425: NL(tau) is then generically
non-reduced along the pencil.
"""
import sys, random, itertools
def iz(M):
    return all(int(x) == 0 for x in M.entries())
from flint import nmod_mat
P = 32003
rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
inv = lambda a: pow(a % P, P - 2, P)

def monos(n, t):
    out = []
    for c in itertools.combinations_with_replacement(range(n), t):
        e = [0] * n
        for i in c: e[i] += 1
        out.append(tuple(e))
    return out

S6 = monos(6, 6)
idx6 = {m: i for i, m in enumerate(S6)}
n6 = len(S6)

def run(phi, label):
    def phi1(g):          # pole order 3 functional on degree 12
        return phi.get(g, 0) if max(g) <= 4 else 0
    def psi2(b):          # pole order 4 on degree 18
        big = [k for k in range(6) if b[k] >= 6]
        if len(big) != 1:
            return 0
        k = big[0]
        if b[k] > 10:
            return 0
        g = tuple(b[i] - (6 if i == k else 0) for i in range(6))
        return (b[k] - 5) * inv(18) % P * phi1(g) % P
    # catalecticant and T = (I_tau)_6
    C = nmod_mat(n6, n6, [phi1(tuple(a + b for a, b in zip(m1, m2))) for m1 in S6 for m2 in S6], P)
    h = C.rank()
    X, nul = C.nullspace()
    Tb = nmod_mat(n6, nul, [int(X[i, j]) for i in range(n6) for j in range(nul)], P)
    print(f"[{label}] h_tau(6) at Fermat = {h},  dim T = dim (I_tau)_6 = {nul}")
    y = tuple([1] * 6)
    # sanity 1: y in T
    yv = nmod_mat(1, n6, [1 if m == y else 0 for m in S6], P)
    print(f"   y = prod x_i lies in T: {iz(yv * C)}")
    # H_y[mu][nu] = psi2(x^{mu+nu} * y)
    Hy = nmod_mat(n6, n6, [psi2(tuple(a + b + 1 for a, b in zip(m1, m2))) for m1 in S6 for m2 in S6], P)
    # sanity 2: Q_P(y) = psi2(P y^2) = 0 on T
    vy = nmod_mat(1, n6, [psi2(tuple(a + 2 for a in m)) for m in S6], P)
    print(f"   Q_P(y) = 0 for all P in (I_tau)_6 (pencil lies in NL): {iz(vy * Tb)}")
    # sanity 3: B_P(y, j) = 0 and Q_P(j) = 0 for j in J_6 (orbit lies in NL)
    J = [tuple(5 * (i == k) + (i == l) for i in range(6)) for k in range(6) for l in range(6)]
    Jm = nmod_mat(n6, len(J), [1 if S6[r] == J[c] else 0 for r in range(n6) for c in range(len(J))], P)
    print(f"   B_P(y, J_6) = 0: {iz(Tb.transpose() * Hy * Jm)}")
    bad = 0
    for j in J[:12]:
        Hj = nmod_mat(n6, n6, [psi2(tuple(a + b + c for a, b, c in zip(m1, m2, j))) for m1 in S6 for m2 in S6], P)
        jv = nmod_mat(n6, 1, [1 if m == j else 0 for m in S6], P)
        if not iz(Tb.transpose() * Hj * jv):
            bad += 1
    print(f"   Q_P(j) = 0 for 12 sample j in J_6: {bad == 0}")
    # K_y
    Mmat = Tb.transpose() * Hy * Tb          # rows: P in basis of (I_tau)_6, cols: g in basis of T
    r = Mmat.rank()
    print(f"   rank of g -> (psi_2(P y g))_P on T: {r};  dim K_y = {nul - r}   (orbit of the pencil: 37)")
    # random direction in T for comparison: is NL smooth at Fermat?  (Q identically zero on T?)
    gv = Tb * nmod_mat(nul, 1, [rng.randrange(P) for _ in range(nul)], P)
    gpoly = {S6[i]: int(gv[i, 0]) for i in range(n6) if int(gv[i, 0])}
    Hg = [[0] * n6 for _ in range(n6)]
    Hgm = nmod_mat(n6, n6, P)
    flat = [0] * (n6 * n6)
    for m, c in gpoly.items():
        for i1, m1 in enumerate(S6):
            for i2, m2 in enumerate(S6):
                v = psi2(tuple(a + b + e for a, b, e in zip(m1, m2, m)))
                if v:
                    flat[i1 * n6 + i2] = (flat[i1 * n6 + i2] + c * v) % P
    Hgm = nmod_mat(n6, n6, flat, P)
    q = Tb.transpose() * Hgm * gv
    print(f"   Q_P(g) for a random g in T vanishes identically: {iz(q)}  (False => NL(tau) singular at Fermat)")
    return h, nul, r

u, v, u2, v2 = [rng.randrange(1, P) for _ in range(4)]
b1, b2 = (0, 0, 2, 3, 3, 4), (4, 4, 0, 1, 1, 2)
c1, c2 = (4, 4, 2, 1, 1, 0), (0, 0, 4, 3, 3, 2)
run({b1: u, b2: v, c1: u2, c2: v2}, "class + Galois conjugate")
run({b1: u, b2: v}, "complex eigen-class")
