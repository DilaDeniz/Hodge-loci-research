import numpy as np, sys
src = open("nodes.py").read().split("Dv = ag.vec(det_poly(L), 3)")[0]
ns = {"__name__": "x"}; sys.argv = ["nodes.py", sys.argv[1] if len(sys.argv) > 1 else "0"]; exec(src, ns)
ag, E1, E2, nodes, labels, Amb, ev, det_poly, L = (ns[k] for k in ["ag","E1","E2","nodes","labels","Amb","ev","det_poly","L"])
rkJ = np.linalg.matrix_rank(Amb, tol=1e-8)
print(f"rank of hyperplane-move ambiguity on the 15 nodes: {rkJ}  -> quotient dimension {15 - rkJ}")
def in_span(vec, U):
    cols = [Amb[m] for m in range(8)] + [np.eye(15)[labels.index(u)] for u in U]
    M = np.array(cols).T
    x, *_ = np.linalg.lstsq(M, vec, rcond=None)
    return np.linalg.norm(M @ x - vec) / np.linalg.norm(vec)
P1 = [l for l in labels if l.startswith("Π1")]; P2 = [l for l in labels if l.startswith("Π2")]
cands = {"{p}": ["p"], "{p}+Π1-nodes": ["p"] + P1, "{p}+Π2-nodes": ["p"] + P2, "Π1∪Π2 except p": P1 + P2, "all 15": labels}
Dv = ag.vec(det_poly(L), 3)
print("det(L):", {k: f"{in_span(np.array([ev(Dv, q) for q in nodes]), U):.1e}" for k, U in cands.items()})
for lam in [1, -1, 2, 0.5, -3, 7]:
    v = np.array([ev(lam * E1 - E2, q) for q in nodes])
    print(f"λ={lam}:", {k: f"{in_span(v, U):.1e}" for k, U in cands.items()})
# E1 and E2 separately
for name, E in [("E1", E1), ("E2", E2)]:
    v = np.array([ev(E, q) for q in nodes])
    print(name + ":", {k: f"{in_span(v, U):.1e}" for k, U in cands.items()})
