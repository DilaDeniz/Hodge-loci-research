"""Fit the x_a·ℓ components (a ∈ {8,9}, ℓ ∈ {x6,x7}) of the n=8 obstruction against binary covariants.
Known: depends only on M(t) = s M6 + u M7 (through C = det M(t), degree 1), q8, q9 (q-degree 5), linear in ℓ.
A linear covariant V gives κ(x_a ℓ) = <V, ℓ> = V_s ℓ_u - V_u ℓ_s  (x6 <-> s, x7 <-> u)."""
import numpy as np, sympy as sp, re, itertools
from math import comb, factorial
N = 10
s, u = sp.symbols('s u')
def fm(D, n=N):
    if n == 1: return [(D,)]
    return [(e,) + r for e in range(D, -1, -1) for r in fm(D - e, n - 1)]
def data(seed):
    rng = np.random.default_rng(seed)
    Lint = rng.integers(-4, 5, size=(3, 3, 8))
    Q8 = {m: int(rng.integers(-4, 5)) for m in fm(2)}; Q9 = {m: int(rng.integers(-4, 5)) for m in fm(2)}
    M = sp.Matrix(3, 3, lambda i, j: int(Lint[i, j, 6]) * s + int(Lint[i, j, 7]) * u)
    b = lambda Q: Q[tuple(2*int(k==6) for k in range(N))]*s**2 + Q[tuple(int(k in (6,7)) for k in range(N))]*s*u + Q[tuple(2*int(k==7) for k in range(N))]*u**2
    return sp.expand(M.det()), b(Q8), b(Q9)
def tv(f, g, k):
    """k-th transvectant (f,g)^(k) (unnormalised)."""
    return sp.expand(sum((-1)**i * comb(k, i) * sp.diff(f, s, k - i, u, i) * sp.diff(g, s, i, u, k - i) for i in range(k + 1)))
def lin_pair(V, which):     # <V, s> or <V, u>
    P = sp.Poly(V, s, u); Vs, Vu = P.coeff_monomial(s), P.coeff_monomial(u)
    return -Vu if which == "x6" else Vs

def library(C, q8, q9, a):
    qa = q8 if a == "8" else q9; qb = q9 if a == "8" else q8
    J = tv(q8, q9, 1)                      # Jacobian
    I = lambda x, y: tv(x, y, 2)            # apolar-type scalar of two quadrics
    lib = {}
    for nm, q in (("qa", qa), ("qb", qb)):
        T = tv(C, q, 2)                     # linear form, q-degree 1
        for (x, y), (z, w) in itertools.combinations_with_replacement(itertools.combinations_with_replacement([("8", q8), ("9", q9)], 2), 2):
            lib[f"(C,{nm})2*<{x[0]}{y[0]}><{z[0]}{w[0]}>"] = T * I(x[1], y[1]) * I(z[1], w[1])
        lib[f"(C,{nm})2*<JJ>"] = T * I(J, J)
    for nm, q in (("qa", qa), ("qb", qb)):
        lib[f"(C,J)2*(J,{nm})2"] = tv(C, J, 2) * tv(J, q, 2)
        lib[f"(CJJ,{nm})4"] = tv(sp.expand(C * J * J), q, 4)
        lib[f"((C,J)1,(J,{nm})1)2"] = tv(tv(C, J, 1), tv(J, q, 1), 2)
    return lib

blocks = {0: open('../results/70_n8_law_s0.log').read()}
for line in open('../results/71_n8_law_more.log'):
    m = re.match(r"\[seed (\d+)\] (.*)", line)
    if m: blocks.setdefault(int(m.group(1)), ""); blocks[int(m.group(1))] += m.group(2) + "\n"
for a in ("8", "9"):
    rows, rhs, names = [], [], None
    for sd, blk in sorted(blocks.items()):
        kap = {mm.group(1): float(mm.group(2)) for mm in re.finditer(r"κ_P\s+P = (\S+)\s+([+-][\d.]+)", blk)}
        if not any(k.endswith("x" + a) for k in kap): continue
        C, q8, q9 = data(sd)
        lib = library(C, q8, q9, a)
        names = list(lib)
        for ell in ("x6", "x7"):
            rows.append([float(lin_pair(lib[n], ell)) for n in names]); rhs.append(kap.get(f"{ell}·x{a}", 0.0))
    A, b = np.array(rows), np.array(rhs)
    # sparse-ish search: try all subsets of size <= 2 of library terms, report exact fits
    best = []
    for r in (1, 2, 3):
        for sub in itertools.combinations(range(len(names)), r):
            As = A[:, sub]
            sol, *_ = np.linalg.lstsq(As, b, rcond=None)
            res = np.linalg.norm(As @ sol - b) / np.linalg.norm(b)
            if res < 1e-8: best.append((r, res, [names[i] for i in sub], sol))
        if best: break
    print(f"a = x{a}: {len(b)} equations, {len(names)} library terms")
    for r, res, nm, sol in best[:8]:
        print(f"   EXACT FIT ({r} terms, residual {res:.1e}):", "  +  ".join(f"{c:+.6f}·{n}" for c, n in zip(sol, nm)))
    if not best:
        sol, *_ = np.linalg.lstsq(A, b, rcond=None)
        print("   no sparse exact fit; full-library residual", np.linalg.norm(A @ sol - b) / np.linalg.norm(b))
