"""Where does the tangent space of NL(Pi1 + lam Pi2) exceed that of V_Z?  Two k-planes meeting in a P^(k-c) on a degree-d hypersurface.
Prints codim T V_Z, rank dPhi_lam (generic lam) and the excess."""
import sys
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from twoplanes_d import *
from flint import nmod_mat
cases = [(int(a), int(b), int(c)) for a, b, c in (s.split(",") for s in sys.argv[1:])]
for (d, k, c) in cases:
    X = TwoPlanesD(d, k, 3, None, c)
    Ps, As, M1, M2 = X.dphi_matrices()
    nA = len(As)
    st = nmod_mat(2 * M1.nrows(), nA, PR)
    Ml = nmod_mat(M1.nrows(), nA, PR)
    for i in range(M1.nrows()):
        for j in range(nA):
            st[i, j] = M1[i, j]; st[M1.nrows() + i, j] = M2[i, j]
            Ml[i, j] = (int(M1[i, j]) + 7 * int(M2[i, j])) % PR
    cz, r = st.rank(), Ml.rank()
    print(f"d={d} k={k} c={c} (planes meet in P^{k-c}): codim TV_Z = {cz}, rank dPhi = {r}, excess = {cz - r}", flush=True)
