"""Validation against known results:
 (1) single linear cycle in cubic n-fold: codim of Hodge locus = codim of 'contains a P^{n/2}' = C(n/2+3,3) - (n/2+1)^2
     (Table 1 of Movasati, column L: n=4:1, 6:4, 8:10)
 (2) two linear cycles meeting in P^m, m = n/2-3, cubic: codim V_Z vs codim T V_[Z]:
     Table 1 column M (codim V_[Z]): n=6:7, n=8:19 ; Prop 21: dim T V_[Z] = dim T V_Z + 1."""
import numpy as np
from math import comb
from hodge_locus import Fermat, rank, rowspace, intersect

def codims(n, d, a1, a2, r=1, rr=1):
    F = Fermat(n, d)
    # Hodge locus tangent (mod J): codim = rank of multiplication map
    _, M = F.hodge_tangent_matrix([(r, a1), (rr, a2)])
    codim_hodge = rank(M)
    # V_Z tangent: I(P1 ∪ P2)_d + J_d  (mod J)
    mons, I1 = F.ideal_degree_d(a1); _, I2 = F.ideal_degree_d(a2)
    I12 = intersect(I1, I2)
    red, keep = F.reduce_mod_J(mons, I12)
    dimR = len(keep)
    codim_VZ = dimR - rank(red)
    return codim_hodge, codim_VZ, dimR

# (1) single cycle
for n in (4, 6, 8):
    F = Fermat(n, 3); a = (0,)*(n//2+1)
    _, M = F.hodge_tangent_matrix([(1, a)])
    print(f"n={n}, d=3, single linear cycle: codim T V_[P] = {rank(M)};  expected C(k+3,3)-(k+1)^2 = {comb(n//2+3,3)-(n//2+1)**2}")

# (2) two cycles meeting in P^{k-3}: differ in 3 of the k+1 pairs
for n in (6, 8):
    k = n//2
    a1 = (0,)*(k+1); a2 = (1,1,1) + (0,)*(k-2)
    for (r, rr) in [(1,1), (1,-1), (1,2), (2,1), (1,3), (2,-3), (3,7)]:
        ch, cz, dimR = codims(n, 3, a1, a2, r, rr)
        print(f"n={n}, m={k-3}, (r,ř)=({r},{rr}): codim T V_[Z] = {ch}, codim T V_Z = {cz}, difference = {cz-ch}   (dim R_3 = {dimR})")
