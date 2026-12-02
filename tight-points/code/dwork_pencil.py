#!/usr/bin/env python3
"""
Dwork pencil of sextic fourfolds  f_psi = sum x_i^6 - 6 psi prod x_i  (6 variables, sigma = 12).

The G-eigenspace {a, a+4*1}, a = (1,1,3,4,4,5), is of type (2,2) at Fermat, hence along the whole
pencil (Prop fermat).  A class tau in it has residue functional phi on R_12 supported on one
G-isotypic piece.  In S_12 that piece is spanned by three monomials
    b1 = (0,0,2,3,3,4), b2 = (4,4,0,1,1,2), b3 = (3,3,5,0,0,1),
with the single Jacobian relation  x0^3 x1^3 x5 * d_2 f  =>  b3 = psi*b2 in R.
We compute h_tau(6) = rank of the catalecticant S_6 x S_6 -> C, (g,P) -> phi(gP),
for the complex class and for the class plus its Galois conjugate (character 5a),
and compare with the codimension 462 - 36 - 1 = 425 of the pencil (GL-orbit of a curve).
"""
import sys, random, itertools
from flint import nmod_mat
P = 32003
rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1)

def monos(n, t):
    out = []
    for c in itertools.combinations_with_replacement(range(n), t):
        e = [0] * n
        for i in c: e[i] += 1
        out.append(tuple(e))
    return out

S6 = monos(6, 6)

def isotypic(base):
    """monomials of degree 12 with exponents == base + k*(1,..,1) mod 6"""
    out = []
    for k in range(6):
        r = tuple((b + k) % 6 for b in base)
        if sum(r) == 12:
            out.append(r)
    return out

def functional(psi, pieces):
    phi = {}
    for (b1, b2, b3, rel_on, u, v) in pieces:
        phi[b1] = u
        phi[b2] = v
        phi[b3] = (psi * (v if rel_on == 'b2' else u)) % P
    return phi

def h6(phi):
    n = len(S6)
    flat = [0] * (n * n)
    for i, g in enumerate(S6):
        for j, q in enumerate(S6):
            k = tuple(a + b for a, b in zip(g, q))
            if k in phi:
                flat[i * n + j] = phi[k]
    return nmod_mat(n, n, flat, P).rank()

# piece for a = (1,1,3,4,4,5)
print("isotypic monomials (character of a):", isotypic((0, 0, 2, 3, 3, 4)))
print("isotypic monomials (character of 5a):", isotypic((4, 4, 2, 1, 1, 0)))
for psi in [0, rng.randrange(1, P), rng.randrange(1, P)]:
    u, v, u2, v2 = [rng.randrange(1, P) for _ in range(4)]
    one = [((0, 0, 2, 3, 3, 4), (4, 4, 0, 1, 1, 2), (3, 3, 5, 0, 0, 1), 'b2', u, v)]
    # conjugate piece: b1'=(4,4,2,1,1,0), b2'=(0,0,4,3,3,2), b3'=(3,3,1,0,0,5) with b3' = psi*b1'
    two = one + [((4, 4, 2, 1, 1, 0), (0, 0, 4, 3, 3, 2), (3, 3, 1, 0, 0, 5), 'b1', u2, v2)]
    h1 = h6(functional(psi, one))
    h2 = h6(functional(psi, two))
    print(f"psi = {psi:6d}:  h_tau(6) complex class = {h1},  class + conjugate = {h2},   codim of pencil = 425")
