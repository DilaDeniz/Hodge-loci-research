"""Hodge classes on a very general member of V_Z.  A class alpha that stays Hodge on all of V_Z has a period functional phi_alpha
on S_sigma killing J_sigma and S_(sigma-d) . T V_Z.  So dim (S_sigma / (J_sigma + S_(sigma-d) T V_Z)) bounds the primitive
generic Hodge classes of V_Z; the value 2 means they are spanned by Pi1, Pi2."""
import sys
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from twoplanes_d import *
from flint import nmod_mat
for arg in sys.argv[1:]:
    d, k, c = map(int, arg.split(","))
    X = TwoPlanesD(d, k, 5, None, c)
    Ps, As, M1, M2 = X.dphi_matrices()
    nA = len(As)
    st = nmod_mat(2 * M1.nrows(), nA, PR)
    for i in range(M1.nrows()):
        for j in range(nA): st[i, j] = M1[i, j]; st[M1.nrows() + i, j] = M2[i, j]
    Xk, nul = st.nullspace()
    TVZ = [{As[i]: int(Xk[i, j]) for i in range(nA) if int(Xk[i, j])} for j in range(nul)]
    sig = X.sigma; nv = X.nvar
    mons_ = monos(sig, nv); idx = {m: i for i, m in enumerate(mons_)}
    rows = []
    for P in monos(sig - d, nv):
        for A in TVZ:
            G = pmul({P: 1}, A); v = [0] * len(mons_)
            for m, cc in G.items(): v[idx[m]] = cc
            rows.append(v)
    for w in range(nv):
        dfw = pdiff(X.f, w)
        for P in monos(sig - (d - 1), nv):
            G = pmul({P: 1}, dfw); v = [0] * len(mons_)
            for m, cc in G.items(): v[idx[m]] = cc
            rows.append(v)
    A_ = nmod_mat(len(rows), len(mons_), [x for r in rows for x in r], PR)
    cod = len(mons_) - A_.rank()
    print(f"d={d} k={k} c={c}: codim TV_Z = {nA - nul}; dim S_sigma/(J + S_(sigma-d) TV_Z) = {cod}", flush=True)
