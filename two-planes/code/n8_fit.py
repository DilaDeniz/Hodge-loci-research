"""Fit the n=8 obstruction components against binary invariants on the intersection line.
Data: κ_P (canonical normalisation F = <J,.>) printed by n8_law.py for seeds 0..3.
Ansatz:  κ_{x_i x_{3+j}} = c0 * F(adj M(t))_{ji}
         κ_{x_a ℓ} = Σ_{b<=c} α^a_{bc} <C·ℓ, q_b q_c>_4     (a ∈ {8,9}, ℓ ∈ {x6, x7})"""
import numpy as np, sympy as sp, re, sys
from math import comb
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
    return M, b(Q8), b(Q9)
def coeffs(expr, d):
    P = sp.Poly(sp.expand(expr), s, u); return [P.coeff_monomial(s**(d-k)*u**k) for k in range(d+1)]
def pair(A, B, d):
    a, b = coeffs(A, d), coeffs(B, d)
    return sum(sp.Rational((-1)**k, comb(d, k)) * a[k] * b[d-k] for k in range(d+1))

txt = open('../results/70_n8_law_s0.log').read() + "\n" + open('../results/71_n8_law_more.log').read()
blocks = {0: open('../results/70_n8_law_s0.log').read()}
for sd in (1, 2, 3):
    blocks[sd] = "\n".join(l.split("] ", 1)[1] for l in open('../results/71_n8_law_more.log') if l.startswith(f"[seed {sd}]"))
rows8, rhs8, rows9, rhs9, ratios = [], [], [], [], []
for sd, blk in blocks.items():
    kap = {}
    for m in re.finditer(r"κ_P\s+P = (\S+)\s+([+-][\d.]+)", blk):
        kap[m.group(1)] = float(m.group(2))
    if not kap: print("no data for seed", sd); continue
    M, q8, q9 = data(sd)
    J = sp.expand(sp.diff(q8, s)*sp.diff(q9, u) - sp.diff(q8, u)*sp.diff(q9, s))
    F = lambda Q: pair(J, Q, 2)
    adj = M.adjugate(); C = sp.expand(M.det())
    for i in range(3):
        for j in range(3):
            key = f"x{i}·x{3+j}"
            discJ = coeffs(J, 2)[1]**2 - 4*coeffs(J, 2)[0]*coeffs(J, 2)[2]
            pred = -sp.Rational(1, 40) * discJ * F(adj[j, i])
            if key in kap and pred != 0: ratios.append(kap[key] / float(pred))
            elif (key in kap) != (pred != 0): ratios.append(np.nan)
    qs = {"88": q8*q8, "89": q8*q9, "99": q9*q9}
    for a, rows, rhs in (("8", rows8, rhs8), ("9", rows9, rhs9)):
        for ell, lsym in (("x6", s), ("x7", u)):
            key = f"{ell}·x{a}"
            discJ = coeffs(J, 2)[1]**2 - 4*coeffs(J, 2)[0]*coeffs(J, 2)[2]
            rows.append([float(discJ * pair(C*lsym, qs[k], 4)) for k in ("88", "89", "99")]); rhs.append(kap.get(key, 0.0))
print("x_i x_{3+j} block:  κ / [-(disc J/40)·F(adj)_{ji}]  =", np.round(ratios, 6))
for a, rows, rhs in (("8", rows8, rhs8), ("9", rows9, rhs9)):
    A, b = np.array(rows), np.array(rhs)
    sol, res, rk, sv = np.linalg.lstsq(A, b, rcond=None)
    print(f"x{a}·ℓ components: α(88,89,99) = {np.round(sol, 6)},  fit residual {np.linalg.norm(A @ sol - b) / np.linalg.norm(b):.2e},  rank {rk}, #eqs {len(b)}")
