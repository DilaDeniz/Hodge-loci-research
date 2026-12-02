"""Nodes of the hyperplane section Y0 = X ∩ {x7=0} = {x^T L y = 0} ⊂ P^6, and how the extra directions act on them.
On Π1 (x=0): singular iff L(0,y,x6)·y = 0 (3 quadrics in P^3) -> 8 points incl. p=e6.  Same on Π2.
A deformation G keeps node q to first order iff G(q) = 0 (modulo moving the hyperplane: J-directions x_m*∂7 f)."""
import numpy as np, sympy as sp, itertools, sys
from ag_locus import AG, Poly, lin, det_poly, monos, rank

seed = int(sys.argv[1]) if len(sys.argv) > 1 else 0
rng = np.random.default_rng(seed)
N, sigma, d = 8, 4, 3
Lint = rng.integers(-4, 5, size=(3, 3, 7))            # L_ij coefficients on x0..x6 (integers -> exact node solving)
Q7int = {m: int(rng.integers(-4, 5)) for m in monos(N, 2)}

# ---- exact node computation on Π1 and Π2 with sympy
xs = sp.symbols("x0:8")
Lsym = [[sum(int(Lint[i, j, k]) * xs[k] for k in range(7)) for j in range(3)] for i in range(3)]
def nodes_on(plane):
    if plane == 1:   # x0=x1=x2=x7=0, coordinates y=(x3,x4,x5), x6=1
        sub = {xs[0]: 0, xs[1]: 0, xs[2]: 0, xs[7]: 0, xs[6]: 1}
        eqs = [sp.expand(sum(xs[3+j] * Lsym[i][j] for j in range(3)).subs(sub)) for i in range(3)]
        unk = [xs[3], xs[4], xs[5]]
    else:            # y=0: x^T L = 0
        sub = {xs[3]: 0, xs[4]: 0, xs[5]: 0, xs[7]: 0, xs[6]: 1}
        eqs = [sp.expand(sum(xs[i] * Lsym[i][j] for i in range(3)).subs(sub)) for j in range(3)]
        unk = [xs[0], xs[1], xs[2]]

    G = sp.groebner(eqs, *unk, order="lex")
    polys = list(G)
    # shape-lemma style back substitution with numerical roots
    def backsolve(polys, unk, fixed):
        if not unk:
            return [dict(fixed)]
        last = unk[-1]
        cand = [sp.Poly(sp.expand(pp.subs(fixed)), *unk) for pp in polys]
        cand = [c for c in cand if not c.is_zero]
        uni = [c for c in cand if set(c.free_symbols) <= {last} and c.degree(last) > 0]
        if not uni:
            return []
        g = uni[0].as_expr()
        for c in uni[1:]:
            g = sp.gcd(g, c.as_expr()) if g.free_symbols else g
        roots = sp.Poly(g, last).nroots(n=30, maxsteps=200)
        out = []
        for r in roots:
            fx = dict(fixed); fx[last] = r
            rest = [sp.expand(pp.subs({last: r})) for pp in polys]
            rest = [pp for pp in rest if abs(complex(sp.N(pp))) > 1e-12 or pp.free_symbols] if False else rest
            out += backsolve(polys, unk[:-1], fx)
        return out
    sols = backsolve(polys, list(unk), {})
    pts = []
    for s in sols:
        pt = [0j] * 8; pt[6] = 1
        for u in unk: pt[xs.index(u)] = complex(s[u])
        pt = np.array(pt)
        # verify
        res = max(abs(complex(sp.N(e.subs({u: s[u] for u in unk})))) for e in eqs)
        if res < 1e-8 and not any(np.linalg.norm(pt - q) < 1e-8 for q in pts):
            pts.append(pt)
    return pts

n1 = nodes_on(1); n2 = nodes_on(2)
p = np.zeros(8, complex); p[6] = 1
others1 = [q for q in n1 if np.linalg.norm(q - p) > 1e-8]; others2 = [q for q in n2 if np.linalg.norm(q - p) > 1e-8]
print(f"nodes on Π1: {len(n1)} (incl. p) ; on Π2: {len(n2)} (incl. p)  -> total distinct = {len(others1)+len(others2)+1}")

# ---- AG data for the same X
X = lambda i: lin(N, [1 if j == i else 0 for j in range(N)])
L = [[lin(N, list(Lint[i, j]) + [0]) for j in range(3)] for i in range(3)]
Q7 = {m: complex(c) for m, c in Q7int.items()}
ag = AG(N, sigma)
h1 = [{} for _ in range(3)]; h2 = [{} for _ in range(3)]
for i in range(3):
    for j in range(3):
        h1[i] = Poly.add(h1[i], Poly.mul(X(3+j), L[i][j])); h2[j] = Poly.add(h2[j], Poly.mul(X(i), L[i][j]))
phi1 = ag.functional([X(0), X(1), X(2), X(7)], h1 + [Q7])
phi2 = ag.functional([X(3), X(4), X(5), X(7)], h2 + [Q7])
C1 = ag.tangent_conditions(phi1, d); C2 = ag.tangent_conditions(phi2, d)
mons1 = ag.B(1)[0]; m6 = mons1.index(tuple(int(j == 6) for j in range(8)))
def solve(Ca, Cb):
    t = np.zeros(2*len(Ca), complex); t[m6] = 1
    x, *_ = np.linalg.lstsq(np.vstack([Ca, Cb]), t, rcond=None); return x
E1 = solve(C1, C2); E2 = solve(C2, C1)
both = np.vstack([C1, C2])

mons3 = ag.B(3)[0]
def ev(vec, q):   # evaluate cubic (coefficient vector) at point q
    return sum(c * np.prod(q ** np.array(m)) for c, m in zip(vec, mons3))
nodes = [p] + others1 + others2
labels = ["p"] + [f"Π1-{i}" for i in range(len(others1))] + [f"Π2-{i}" for i in range(len(others2))]

# ambiguity: adding elements of T V_Z changes node values only through x_m * Q7 (moving the hyperplane)
Q7v = lambda q: sum(c * np.prod(q ** np.array(m)) for m, c in Q7.items())
Amb = np.array([[q[m] * Q7v(q) for q in nodes] for m in range(8)])          # 8 x 15
P_amb = Amb.T @ np.linalg.pinv(Amb.T)
def node_profile(vec):
    v = np.array([ev(vec, q) for q in nodes])
    r = v - P_amb @ v                      # remove hyperplane-moving part
    return v, r
Dv = ag.vec(det_poly(L), 3)
v, r = node_profile(Dv)
print("det(L) at nodes:", dict(zip(labels, np.round(np.abs(v), 6))))
print("T V_Z sanity (random element of ker(both) at nodes, after removing hyperplane moves):",
      np.round(np.abs(node_profile(np.linalg.svd(both)[2][-1].conj())[1]).max(), 8))
for lam in [1, -1, 2, 0.5, -3]:
    A = lam * E1 - E2
    v, r = node_profile(A)
    print(f"λ={lam}: |A_λ| at nodes after removing hyperplane moves:", dict(zip(labels, np.round(np.abs(r) / np.abs(r).max(), 4))))
