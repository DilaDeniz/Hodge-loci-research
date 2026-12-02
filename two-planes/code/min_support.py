import numpy as np, sys, itertools
src = open("nodes.py").read().split("Dv = ag.vec(det_poly(L), 3)")[0]
ns = {"__name__": "x"}; sys.argv = ["nodes.py", sys.argv[1] if len(sys.argv) > 1 else "0"]; exec(src, ns)
ag, E1, E2, nodes, labels, Amb, ev, det_poly, L = (ns[k] for k in ["ag","E1","E2","nodes","labels","Amb","ev","det_poly","L"])
# quotient map C^15 -> C^15 / rowspace(Amb)
u, s, vh = np.linalg.svd(Amb)
r = int((s > 1e-9 * s[0]).sum())
Qm = vh[r:].conj()          # (15-r) x 15 : coordinates on quotient
def min_support(vec, maxk=8):
    target = Qm @ vec
    if np.linalg.norm(target) < 1e-10 * max(1, np.linalg.norm(vec)): return 0, [()]
    for k in range(1, maxk + 1):
        hits = []
        for U in itertools.combinations(range(15), k):
            M = Qm[:, U]
            x, *_ = np.linalg.lstsq(M, target, rcond=None)
            if np.linalg.norm(M @ x - target) < 1e-9 * np.linalg.norm(target):
                hits.append(tuple(labels[i] for i in U))
        if hits: return k, hits
    return None, []
vecs = {"det(L)": ag.vec(det_poly(L), 3), "E1 (keeps Π2)": E1, "E2 (keeps Π1)": E2}
for lam in [-1, 2, 0.5]: vecs[f"A_λ, λ={lam}"] = lam * E1 - E2
for name, v in vecs.items():
    k, hits = min_support(np.array([ev(v, q) for q in nodes]))
    summ = [("p" in h, sum(x.startswith("Π1") for x in h), sum(x.startswith("Π2") for x in h)) for h in hits]
    from collections import Counter
    print(f"{name:16s}: minimal # smoothed nodes = {k}; #minimal sets = {len(hits)}; (contains p, #Π1, #Π2) patterns: {dict(Counter(summ))}")
