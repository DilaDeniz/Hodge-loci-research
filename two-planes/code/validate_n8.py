"""Independent check for n = 8 (cubic eightfold, two 4-planes meeting in a line):
pole-5 period functional of Π1 at X_eps = F + eps g from the Fermat Taylor series (floating point, general N)
versus the Artin–Gorenstein residue functional (ag_locus.py) at the same X_eps."""
import numpy as np, itertools
from math import comb, factorial
from functools import lru_cache
from ag_locus import AG, Poly

n = 8; k = n // 2; N = n + 2; K0 = k + 1; SIG = k + 1
om = np.exp(1j * np.pi / 3)
SHIFT = (np.int64(1) << (6 * np.arange(N, dtype=np.int64)))
code = lambda E: (np.asarray(E, dtype=np.int64) * SHIFT).sum(-1)
UNIT = lambda i: tuple(int(j == i) for j in range(N))

@lru_cache(maxsize=None)
def _monos(D, m):
    if m == 1: return np.array([[D]], dtype=np.int16)
    return np.vstack([np.hstack([np.full((len(s), 1), e, dtype=np.int16), s])
                      for e in range(D, -1, -1) for s in [_monos(D - e, m - 1)]])
@lru_cache(maxsize=None)
def basis(D):
    E = _monos(D, N); c = code(E); o = np.argsort(c); return E[o], c[o]

def pmul(a, b):
    out = {}
    for ea, ca in a.items():
        for eb, cb in b.items():
            e = tuple(x + y for x, y in zip(ea, eb)); out[e] = out.get(e, 0) + ca * cb
    return out
def padd(a, b, s=1):
    out = dict(a)
    for e, c in b.items(): out[e] = out.get(e, 0) + s * c
    return out
def lin(cf): return {UNIT(i): c for i, c in enumerate(cf) if c != 0}

a1 = (0,) * (k + 1); a2 = (1, 1, 1) + (0,) * (k - 2)
def lforms(a):
    out = []
    for e in range(k + 1):
        cf = [0] * N; cf[2 * e] = 1; cf[2 * e + 1] = -om ** (1 + 2 * a[e]); out.append(lin(cf))
    return out
L1, L2 = lforms(a1), lforms(a2)
rng = np.random.default_rng(0)
eis = lambda: complex(rng.integers(-3, 4) + rng.integers(-3, 4) * om)
hs = []
for e in range(k + 1):
    al = om ** (1 + 2 * a1[e]); x, y = 2 * e, 2 * e + 1
    hs.append({tuple(2 * int(j == x) for j in range(N)): 1, tuple(int(j in (x, y)) for j in range(N)): al,
               tuple(2 * int(j == y) for j in range(N)): al ** 2})
dh = [dict() for _ in range(k + 1)]
g = {}
for c in range(3, k + 1):
    q = {tuple(int(v) for v in e): eis() for e in basis(2)[0]}
    dh[c] = padd(dh[c], q); g = padd(g, pmul(L1[c], q))
for e in range(3):
    for e2 in range(3):
        m = {tuple(int(v) for v in u): eis() for u in basis(1)[0]}
        t = pmul(L2[e2], m); dh[e] = padd(dh[e], t); g = padd(g, pmul(L1[e], t))
gc = code(np.array(list(g))); gv = np.array(list(g.values()))

H = np.zeros((3, 40))
for r in range(2):
    for q in range(40): H[r, q] = np.prod([3 * l + r - 2 for l in range(1, q + 1)]) if q else 1.0
def Psi(K, E, a):
    E = E.astype(np.int64); r = E % 3; q = E // 3
    ok = ~(r == 2).any(1)
    for e in range(k + 1): ok &= (r[:, 2 * e] + r[:, 2 * e + 1] == 1)
    rr = np.where(r == 2, 0, r); coef = np.ones(len(E))
    for i in range(N): coef *= H[rr[:, i], q[:, i]]
    den = 3.0 ** (K - K0) * factorial(K - 1) / factorial(K0 - 1)
    ph = np.zeros(len(E), dtype=np.int64)
    for e in range(k + 1): ph += (r[:, 2 * e] + 1) * (1 + 2 * a[e])
    return np.where(ok, coef / den * om ** (ph % 6), 0)
def transfer(T, D_lo):
    ch, cl = basis(D_lo + 3)[1], basis(D_lo)[1]
    out = np.zeros(len(cl), complex)
    for cb, gb in zip(gc, gv): out += gb * T[np.searchsorted(ch, cl + cb)]
    return out
M = 3
phis = []
for m in range(M + 1):
    T = Psi(K0 + m, basis(SIG + 3 * m)[0], a1)
    for j in range(m): T = transfer(T, SIG + 3 * (m - j - 1))
    phis.append((-1) ** m * comb(K0 - 1 + m, m) * T)

ag = AG(N, SIG)
mons = ag.B(SIG)[0]
perm = np.searchsorted(basis(SIG)[1], code(np.array(mons)))
for eps in [0.0, 0.002, 0.005]:
    hh = [padd(hs[e], dh[e], eps) for e in range(k + 1)]
    rows = []
    for pp in L1 + hh: rows += ag.multiples(pp, SIG)
    _, sv, vh = np.linalg.svd(np.array(rows))
    rk = int((sv > 1e-9 * sv[0]).sum()); assert vh.shape[0] - rk == 1, "socle dim != 1"
    phiAG = vh[-1].conj()                     # null functional of the AG ideal (unnormalised)
    for upto in ([0] if eps == 0 else range(M + 1)):
        ser = sum(eps ** t * phis[t] for t in range(upto + 1))[perm]
        i0 = np.argmax(np.abs(ser)); ratio = phiAG[i0] / ser[i0]
        err = np.abs(phiAG - ratio * ser).max() / np.abs(phiAG).max()
        print(f"eps={eps:<6} order≤{upto}: ratio {ratio.real:+.6f}{ratio.imag:+.6f}i   rel. mismatch {err:.2e}", flush=True)
