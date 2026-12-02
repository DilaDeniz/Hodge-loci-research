"""Out-of-sample test of the closed n=8 formula (fitted on seeds 0-3) on new seeds.
  κ_{x_i x_{3+j}} = -(1/40) disc(J) <J, adj M(t)_{ji}>_2
  κ_{x8 ℓ} = -W(q9)(ℓ),  κ_{x9 ℓ} = +W(q8)(ℓ),
  W(q)(ℓ) = (1/96) (J,J)^(2) <(C,q)^(2), ℓ> + (1/240) <((C,J)^(1),(J,q)^(1))^(2), ℓ>"""
import sys, re, numpy as np, sympy as sp
sys.path.insert(0, '.')
from n8_fit2 import data, tv, lin_pair, s, u, N
from n8_fit import pair, coeffs, fm
import numpy as np
def data_full(seed):
    rng = np.random.default_rng(seed)
    Lint = rng.integers(-4, 5, size=(3, 3, 8))
    Q8 = {m: int(rng.integers(-4, 5)) for m in fm(2)}; Q9 = {m: int(rng.integers(-4, 5)) for m in fm(2)}
    M = sp.Matrix(3, 3, lambda i, j: int(Lint[i, j, 6]) * s + int(Lint[i, j, 7]) * u)
    b = lambda Q: Q[tuple(2*int(k==6) for k in range(N))]*s**2 + Q[tuple(int(k in (6,7)) for k in range(N))]*s*u + Q[tuple(2*int(k==7) for k in range(N))]*u**2
    return M, b(Q8), b(Q9)
blocks = {}
for line in open('../results/71_n8_law_more.log'):
    m = re.match(r"\[seed (\d+)\] (.*)", line)
    if m: blocks.setdefault(int(m.group(1)), ""); blocks[int(m.group(1))] += m.group(2) + "\n"
worst = 0.0; count = 0
for sd in sorted(blocks):
    if sd < 4: continue
    kap = {mm.group(1): float(mm.group(2)) for mm in re.finditer(r"κ_P\s+P = (\S+)\s+([+-][\d.]+)", blocks[sd])}
    if not kap: continue
    M, q8, q9 = data_full(sd); C = sp.expand(M.det())
    J = sp.expand(sp.diff(q8, s)*sp.diff(q9, u) - sp.diff(q8, u)*sp.diff(q9, s))
    jc = coeffs(J, 2); disc = jc[1]**2 - 4*jc[0]*jc[2]
    adj = M.adjugate()
    pred = {}
    for i in range(3):
        for j in range(3):
            pred[f"x{i}·x{3+j}"] = -sp.Rational(1, 40) * disc * pair(J, adj[j, i], 2)
    W = lambda q: sp.Rational(1, 96) * tv(J, J, 2) * tv(C, q, 2) + sp.Rational(1, 240) * tv(tv(C, J, 1), tv(J, q, 1), 2)
    for ell in ("x6", "x7"):
        pred[f"{ell}·x8"] = -lin_pair(sp.expand(W(q9)), ell); pred[f"{ell}·x9"] = lin_pair(sp.expand(W(q8)), ell)
    errs = []
    for k, v in pred.items():
        obs = kap.get(k, 0.0); v = float(v)
        errs.append(abs(obs - v) / max(1.0, abs(v))); count += 1
    worst = max(worst, max(errs))
    print(f"seed {sd}: 13 nonzero comps observed: {len(kap)},  max rel. error of closed formula over all 13 components = {max(errs):.1e}")
print(f"TOTAL: {count} component predictions, worst relative error {worst:.1e}")
