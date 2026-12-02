"""Validation of the complete-intersection period functionals (ci_planes.py) against the hypersurface code (twoplanes_d.py):
for r = 1 the toric residue on P(E|Pi), normalised by the CCD element Delta_sigma, equals the Grothendieck residue on the plane
normalised by phi(sgn det dhbar/du) = (d-1)^(k+1)  (ratio printed: +-1, the same for both planes)."""
import sys, random
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import twoplanes_d as T
import ci_planes as C
assert T.PR == C.PR
for (d, k, c) in ((3, 3, 3), (3, 3, 2), (3, 2, 2), (4, 2, 2), (3, 4, 2), (3, 4, 3), (5, 2, 2)):
    for seed in (5, 6):
        X = T.TwoPlanesD(d, k, seed, None, c)
        f = {m + (0,): v for m, v in X.f.items()}
        ratios = []
        for (pl, W, a) in ((X.P1, X.A + X.R, X.C[0]), (X.P2, X.B + X.R, X.C[0])):
            cp = C.CIPlane([f], [d], X.nvar, W, k, 'cone', a)
            rng = random.Random(seed)
            rr = set()
            for _ in range(4):
                H = T.random_poly(X.sigma, X.nvar, rng)
                rr.add(pl.phi(H) * pow(cp.phi({m + (k,): v for m, v in H.items()}), T.PR - 2, T.PR) % T.PR)
            assert len(rr) == 1
            ratios.append(rr.pop())
        r = ratios[0] if ratios[0] < T.PR // 2 else ratios[0] - T.PR
        print(f"d={d} k={k} c={c} seed={seed}: hypersurface / toric functional = {r} on both planes: {ratios[0] == ratios[1]}", flush=True)
