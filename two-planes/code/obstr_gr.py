"""Decide the borderline two-plane cases on Gr(2,n) at second order (exact mod p).

For lambda in a list: excess space K_lambda = ker dPhi_lambda / T V_Z (basis A_1..A_e), cokernel directions P in
(I(Pi1) ∩ I(Pi2))_(k-1,b).  II(lambda) is the quadratic map s -> (psi_delta(P (sum s_i A_i)^2))_P.  By Lemma 13'
(no nonzero zero) NL(delta)_red = V_Z near X, and NL(delta) is nonreduced (excess > 0).
  e = 1: II != 0;  e = 2: the binary quadratic forms span a space of dimension 3, or 2 with nonzero resultant.
Also reported: the values of lambda where II(lambda) acquires a zero (roots of the 3x3 minors / of II on e = 1)."""
import sys, random
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from second_gr import *
from scan_gr import orbits
from flint import nmod_poly


def quad_forms(S, lam, Ps):
    comp, K0 = S.excess_basis(lam)
    e = len(comp)
    if e == 0: return 0, None
    vals = {}
    for i in range(e):
        vals[(i, i)] = S.II(lam, comp[i], Ps)
    for i in range(e):
        for j in range(i + 1, e):
            s = [(a + b) % PR for a, b in zip(comp[i], comp[j])]
            vij = S.II(lam, s, Ps)
            vals[(i, j)] = [(x - vals[(i, i)][t] - vals[(j, j)][t]) % PR for t, x in enumerate(vij)]   # = 2 B_ij
    return e, vals


def decide(e, vals, nP):
    """returns (no_nonzero_zero, info)"""
    if e == 1:
        nz = any(vals[(0, 0)])
        return nz, f"e=1, II != 0: {nz}"
    if e == 2:
        rows = []
        for t in range(nP):
            rows.append([vals[(0, 0)][t], vals[(0, 1)][t], vals[(1, 1)][t]])   # a s^2 + (2b) s t + c t^2
        M = nmod_mat(len(rows), 3, PR)
        for i, r in enumerate(rows):
            for j, x in enumerate(r): M[i, j] = x
        rk = M.rank()
        if rk == 3: return True, "e=2, span of the binary quadrics = 3"
        if rk <= 1: return False, f"e=2, span {rk}"
        # rank 2: resultant of two independent forms
        ind = [r for r in rows if any(r)]
        q1 = ind[0]; q2 = next(r for r in ind[1:] if nmod_mat(2, 3, q1 + r, PR).rank() == 2)
        a1, b1, c1 = q1; a2, b2, c2 = q2
        # forms a s^2 + b s t + c t^2 (b already the full middle coefficient)
        res = ((a1 * c2 - a2 * c1) ** 2 - (a1 * b2 - a2 * b1) * (b1 * c2 - b2 * c1)) % PR
        return res != 0, f"e=2, span 2, resultant {'!= 0' if res else '= 0'}"
    # e >= 3: report rank of the quadratic map's coefficient matrix only
    keys = sorted(vals)
    M = nmod_mat(nP, len(keys), PR)
    for c, kk in enumerate(keys):
        for t in range(nP): M[t, c] = vals[kk][t]
    return None, f"e={e}, coefficient rank {M.rank()} of {len(keys)}"


def run(n, degs, name, lams=(2, 3, 5, 7, 11), seed=1, nsamp=12):
    k = (2 * (n - 2) - len(degs)) // 2
    T = TwoPlanes(n, degs, orbits(n, k)[name], seed)
    S = Second(T)
    Ps = S.cokernel_P(nsamp)
    out = []
    for lam in lams:
        e, vals = quad_forms(S, lam, Ps)
        if not e:
            print(f"  lambda={lam}: excess 0", flush=True); continue
        ok, info = decide(e, vals, len(Ps))
        out.append((lam, e, ok))
        print(f"Gr(2,{n})∩{tuple(degs)} {name} lambda={lam}: {info} -> no nonzero zero: {ok}", flush=True)
    return out


if __name__ == "__main__":
    n = int(sys.argv[1]); degs = [int(t) for t in sys.argv[2].split(",")]
    lams = [int(t) for t in sys.argv[3].split(",")]
    for nm in sys.argv[4:]:
        run(n, degs, nm, lams)
