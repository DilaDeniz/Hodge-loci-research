"""Close the ker(i_*) gap.  Y0 = X ∩ {x7=0}, 15 nodes.
1) defect of Y0 = #nodes - rank(nodes on quadrics of P^6)   (Dimca/Cynk: degree (k+1)d-2k-3 = 2 for n=5, d=3)
2) each node ordinary (Hessian rank 6) ; at p the tangent cone is x^T M y, Π1={x=0}, Π2={y=0} -> opposite rulings
3) Gram matrix of h^3, Π1, Π2 in H^6(X) -> i_* injective on H_6(Y0;Q) = <h, Π1, Π2>"""
import numpy as np, sympy as sp, sys, itertools
src = open('nodes.py').read().split('# ---- AG data')[0]
for seed in [0, 1, 2]:
    sys.argv = ['x', str(seed)]
    g = {}
    exec(src, g)
    p, o1, o2 = g['p'], g['others1'], g['others2']
    nodes = [p] + o1 + o2
    quad = [m for m in itertools.product(range(3), repeat=7) if sum(m) == 2]
    Ev = np.array([[np.prod(q[:7] ** np.array(m)) for m in quad] for q in nodes])
    s = np.linalg.svd(Ev, compute_uv=False)
    rk = int((s > 1e-9 * s[0]).sum())
    # ordinary nodes: Hessian of F = x^T L y in affine chart x6=1 (vars x0..x5)
    Lint = g['Lint']; xs = sp.symbols('x0:8')
    F = sum(xs[i] * xs[3 + j] * sum(int(Lint[i, j, k]) * xs[k] for k in range(7)) for i in range(3) for j in range(3))
    Fa = F.subs(xs[6], 1)
    H = sp.hessian(Fa, xs[:6])
    Hf = sp.lambdify(xs[:6], H, 'numpy')
    hr = [np.linalg.matrix_rank(np.array(Hf(*q[:6]), complex), tol=1e-7) for q in nodes]
    M = np.array([[Lint[i, j, 6] for j in range(3)] for i in range(3)])
    print(f"seed {seed}: nodes={len(nodes)}  rank on quadrics={rk}  defect={len(nodes)-rk}  "
          f"Hessian ranks={sorted(set(hr))}  det M (tangent cone at p) = {round(np.linalg.det(M))}")

# Gram matrix in H^6 of a cubic sixfold
h = sp.symbols('h')
c = sp.series((1 + h)**4 / (1 + 3*h), h, 0, 4).removeO()
self_int = c.coeff(h, 3)
G = sp.Matrix([[3, 1, 1], [1, self_int, 1], [1, 1, self_int]])
print("Π^2 =", self_int, " Gram(h^3,Π1,Π2) =", G.tolist(), " det =", G.det())
