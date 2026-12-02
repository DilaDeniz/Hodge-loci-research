"""The excess formula for two linear k-spaces on a hypersurface of degree d (exact mod p).

Pi1, Pi2 meet in L = P^(k-c);  Lambda_L = C[L] / (Q_rho|L)  (m = k+1-c forms of degree d-1 in m variables, socle (d-2)m),
M|L = (L_ab|L) the c x c matrix,  e = d - c(d-2),  delta = c(d-2),  lambda_c = (-1)^(c+1).
Theorem E:  dim T NL(delta) - dim T V_Z = dim ker( det(M|L) : Lambda_L,e -> Lambda_L,e+delta )   for lambda not in {0, lambda_c},
            and = dim Lambda_L,e at lambda = lambda_c.
With the strong Lefschetz property of monomial complete intersections this is max(0, h(e) - h(e+delta)), h the Hilbert
function of Lambda_L.  The program
  (1) lists every (d, k, c) with d <= 60, k <= 60 and positive predicted excess;
  (2) for the given cases compares: the formula from the Hilbert function, the kernel of det(M|L) on Lambda_L for the actual
      random hypersurface, and rank dPhi computed from the period functionals (twoplanes_d.py), at lambda = 7 and lambda_c.
usage: python3 excess_formula.py d,k,c ...        (no arguments: the default list)"""
import sys, itertools
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from twoplanes_d import *
from flint import nmod_mat


def hilb(d, m, j):
    """Hilbert function of a complete intersection of m forms of degree d-1 in m variables"""
    if j < 0: return 0
    poly = [1] + [0] * j                      # truncated at degree j
    for _ in range(m):
        new = [0] * (j + 1)
        for i, a in enumerate(poly):
            if a:
                for t in range(min(d - 1, j + 1 - i)): new[i + t] += a
        poly = new
    return poly[j]


def predicted(d, k, c):
    m = k + 1 - c; e = d - c * (d - 2); delta = c * (d - 2)
    if e < 0: return 0, 0
    he = hilb(d, m, e)
    ex = max(0, he - hilb(d, m, e + delta))
    return ex, he


def restrict_L(p, X):
    """restrict a polynomial to L = span(C): set x_A, x_B, x_R = 0; return poly on the C-variables"""
    out = {}
    for mono, v in p.items():
        if any(mono[i] for i in X.A + X.B + X.R): continue
        mm = tuple(mono[i] for i in X.C)
        out[mm] = (out.get(mm, 0) + v) % PR
    return {a: b for a, b in out.items() if b}


def kernel_on_Lambda(X):
    """dim ker(det(M|L): Lambda_e -> Lambda_(e+delta)) for the actual hypersurface"""
    d, k, c = X.d, X.k, X.c
    m = len(X.C); e = d - c * (d - 2); delta = c * (d - 2)
    if e < 0: return 0
    if m == 0: return 1 if e == 0 else 0
    Ms = [[restrict_L(X.L[(a, b)], X) for b in X.B] for a in X.A]
    F = {}
    for perm in itertools.permutations(range(c)):
        t = {tuple([0] * m): 1}
        for i in range(c): t = pmul(t, Ms[i][perm[i]])
        sgn = 1
        for i in range(c):
            for j in range(i + 1, c):
                if perm[i] > perm[j]: sgn = -sgn
        F = padd(F, t, sgn)
    Qs = [restrict_L(X.Qd[r], X) for r in X.R]
    def ideal_span(deg):
        rows = []
        if deg - (d - 1) < 0: return rows
        for q in Qs:
            for mm in monos(deg - (d - 1), m): rows.append(pmul(q, {mm: 1}))
        return rows
    tgt = monos(e + delta, m); tix = {mm: i for i, mm in enumerate(tgt)}
    src = monos(e, m)
    Iq = ideal_span(e + delta)
    # columns: images F*h for h in src, then generators of (Q)_(e+delta)
    cols = [pmul(F, {h: 1}) for h in src] + Iq
    A = nmod_mat(len(tgt), max(len(cols), 1), PR)
    for j, p in enumerate(cols):
        for mm, v in p.items(): A[tix[mm], j] = v
    # dim {h : F h in (Q)} = (#src + #Iq - rank) ... via kernel of [F*src | Iq]: kernel dimension minus kernel of Iq alone
    Bm = nmod_mat(len(tgt), max(len(Iq), 1), PR)
    for j, p in enumerate(Iq):
        for mm, v in p.items(): Bm[tix[mm], j] = v
    dim_pre = len(src) + len(Iq) - A.rank() - (len(Iq) - (Bm.rank() if Iq else 0))
    # dim (Q)_e
    Ie = ideal_span(e)
    if Ie:
        tg2 = {mm: i for i, mm in enumerate(src)}
        C2 = nmod_mat(len(src), len(Ie), PR)
        for j, p in enumerate(Ie):
            for mm, v in p.items(): C2[tg2[mm], j] = v
        dq = C2.rank()
    else:
        dq = 0
    return dim_pre - dq


def computed(d, k, c, seed=3):
    X = TwoPlanesD(d, k, seed, None, c)
    Ps, As, M1, M2 = X.dphi_matrices()
    nA, nP = len(As), M1.nrows()
    st = nmod_mat(2 * nP, nA, PR)
    for i in range(nP):
        for j in range(nA): st[i, j] = M1[i, j]; st[nP + i, j] = M2[i, j]
    cz = st.rank()
    lc = (-1) ** (c + 1)
    out = {}
    for lam in (7, lc):
        Ml = nmod_mat(nP, nA, PR)
        for i in range(nP):
            for j in range(nA): Ml[i, j] = (int(M1[i, j]) + lam * int(M2[i, j])) % PR
        out[lam] = cz - Ml.rank()
    return X, cz, out


if __name__ == "__main__":
    print("(1) all (d, k, c) with d <= 60, k <= 60 and positive predicted excess  [excess, excess at lambda_c]:")
    for d in range(3, 61):
        for k in range(1, 61):
            for c in range(1, k + 2):
                ex, he = predicted(d, k, c)
                if ex > 0: print(f"   d={d} k={k} c={c}: {ex}, {he}")
    cases = [tuple(int(t) for t in s.split(",")) for s in sys.argv[1:]] or [
        (3, 2, 1), (3, 2, 2), (3, 2, 3), (3, 3, 1), (3, 3, 2), (3, 3, 3), (3, 3, 4), (3, 4, 1), (3, 4, 2), (3, 4, 3), (3, 4, 4),
        (3, 5, 1), (3, 5, 2), (3, 5, 3), (3, 5, 4), (4, 1, 1), (4, 1, 2), (4, 2, 1), (4, 2, 2), (4, 2, 3), (4, 3, 1), (4, 3, 2),
        (4, 3, 3), (5, 1, 1), (5, 2, 1), (5, 2, 2), (6, 1, 1), (6, 2, 1), (7, 1, 1), (7, 2, 1)]
    print("(2) formula vs computation   [predicted excess / at lambda_c]  [ker det(M|L) on Lambda_L]  [computed excess at lambda=7 / at lambda_c]")
    for (d, k, c) in cases:
        ex, he = predicted(d, k, c)
        X, cz, comp = computed(d, k, c)
        kern = kernel_on_Lambda(X)
        lc = (-1) ** (c + 1)
        ok = (ex == kern == comp[7]) and (he if d - c * (d - 2) >= 0 else 0) == comp[lc]
        print(f"   d={d} k={k} c={c}: codim TV_Z={cz}; formula {ex} / {he if d - c*(d-2) >= 0 else 0};  kernel {kern};"
              f"  computed {comp[7]} / {comp[lc]} (lambda_c={lc})   agree: {ok}", flush=True)
