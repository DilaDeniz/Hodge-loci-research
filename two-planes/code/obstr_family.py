"""Second-order obstruction when ker dPhi / TV_Z has dimension e > 1 (e.g. cubic sixfolds with 3-planes meeting in a line).
For pairs (E1^a, E2^a), a = 1..e, with M1 E1^a = M2 E2^a, E1^a in TV_2, E2^a in TV_1, the kernel mod TV_Z is spanned by
lambda E1^a - E2^a.  II_P(s) = sum_j w_j psi_j(P A_s^2), A_s = sum_a s_a (lambda E1^a - E2^a), is lambda * Q_P(s) with Q_P a
quadratic form whose coefficients are linear in lambda.  For e = 2 and two cokernel directions, a common nonzero zero exists
iff Res(Q_P1, Q_P2) = 0, a polynomial of degree <= 4 in lambda.
usage: python3 obstr_family.py d k c seed"""
import sys, random, time
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from obstr_d import *
import sympy

def family(d, k, c, seed):
    t0 = time.time()
    X = TwoPlanesD(d, k, seed, None, c)
    Ps, As, M1, M2 = X.dphi_matrices()
    K1, K2 = kernel(M1), kernel(M2)
    nA = len(As); n1, n2 = len(K2), len(K1)
    C = nmod_mat(M1.nrows(), n1 + n2, PR)
    MK2 = [matvec(M1, v) for v in K2]; MK1 = [matvec(M2, v) for v in K1]
    for i in range(M1.nrows()):
        for a in range(n1): C[i, a] = MK2[a][i]
        for b in range(n2): C[i, n1 + b] = (-MK1[b][i]) % PR
    sols = kernel(C)
    pairs, imgs = [], []
    for s_ in sols:
        e1 = [sum(s_[a] * K2[a][j] for a in range(n1)) % PR for j in range(nA)]
        im = matvec(M1, e1)
        if not any(im): continue
        test = nmod_mat(len(imgs) + 1, M1.nrows(), [x for r in imgs + [im] for x in r], PR)
        if test.rank() == len(imgs) + 1:
            e2 = [sum(s_[n1 + b] * K1[b][j] for b in range(n2)) % PR for j in range(nA)]
            pairs.append((vec_to_poly(e1, As), vec_to_poly(e2, As))); imgs.append(im)
    e = len(pairs)
    Ml = nmod_mat(M1.nrows(), nA, PR)
    for i in range(M1.nrows()):
        for j in range(nA): Ml[i, j] = (int(M1[i, j]) + 3 * int(M2[i, j])) % PR
    cok = left_kernel(Ml)
    st = nmod_mat(2 * M1.nrows(), nA, PR)
    for i in range(M1.nrows()):
        for j in range(nA): st[i, j] = M1[i, j]; st[M1.nrows() + i, j] = M2[i, j]
    ranks = []
    for lam_ in (1, PR - 1, 2, 5):
        Mx = nmod_mat(M1.nrows(), nA, PR)
        for i in range(M1.nrows()):
            for j in range(nA): Mx[i, j] = (int(M1[i, j]) + lam_ * int(M2[i, j])) % PR
        ranks.append(Mx.rank())
    print(f"d={d} k={k} c={c} seed={seed}: codim TV_Z = {st.rank()}, rank dPhi = {Ml.rank()} (lambda=1,-1,2,5: {ranks}), "
          f"dim ker/TV_Z = {e}, dim coker = {len(cok)}", flush=True)
    # psi values: for P, plane j, pair-type (E1/E2 index), compute symmetric tensors
    out = []
    for pv in cok:
        Pp = vec_to_poly(pv, Ps)
        T = {}
        for a in range(e):
            for b in range(a, e):
                for (ta, tb) in [(0, 0), (0, 1), (1, 0), (1, 1)]:
                    Ea, Eb = pairs[a][ta], pairs[b][tb]
                    prod = pmul(Pp, pmul(Ea, Eb))
                    T[(a, b, ta, tb, 1)] = X.P1.theta1(prod)
                    T[(a, b, ta, tb, 2)] = X.P2.theta1(prod)
        out.append(T)
    print(f"   psi tensors computed ({time.time()-t0:.0f}s)", flush=True)
    lam = sympy.symbols('lam')
    def Qcoef(T, a, b):
        # coefficient of s_a s_b in II/lambda (symmetrised): II = sum_ab s_a s_b [psi_1(P A_a A_b) + lam psi_2(P A_a A_b)],
        # A_a = lam E1^a - E2^a
        def ps(j):
            return (lam**2 * T[(a, b, 0, 0, j)] - lam * (T[(a, b, 0, 1, j)] + T[(a, b, 1, 0, j)]) + T[(a, b, 1, 1, j)])
        expr = sympy.expand(ps(1) + lam * ps(2))
        return expr
    Qs = []
    for T in out:
        Qm = {}
        for a in range(e):
            for b in range(a, e):
                Qm[(a, b)] = sympy.Poly(Qcoef(T, a, b), lam, modulus=PR)
        Qs.append(Qm)
    for idx, Qm in enumerate(Qs):
        print(f"   P{idx}: ", {ab: str(q.as_expr()) for ab, q in Qm.items()}, flush=True)
    if e == 2 and len(Qs) >= 2:
        def coeffs(Qm):
            a = Qm[(0, 0)]; b = Qm[(0, 1)] * 2; c_ = Qm[(1, 1)]
            return a, b, c_
        a1, b1, c1 = coeffs(Qs[0]); a2, b2, c2 = coeffs(Qs[1])
        res = (a1 * c2 - a2 * c1) ** 2 - (a1 * b2 - a2 * b1) * (b1 * c2 - b2 * c1)
        res = sympy.Poly(res.as_expr(), lam, modulus=PR)
        print("   Res(Q_P0, Q_P1)(lambda) =", res.as_expr(), flush=True)
        # divide by lambda^4 (lambda+1)^4 if possible
        base = sympy.Poly((lam**4) * (lam + 1)**4, lam, modulus=PR)
        q, r = sympy.div(res, base)
        print("   Res / (lambda^4 (lambda+1)^4) =", q.as_expr(), " remainder", r.as_expr(), flush=True)
    return X, Qs

if __name__ == "__main__":
    d, k, c, seed = map(int, sys.argv[1:5])
    family(d, k, c, seed)
