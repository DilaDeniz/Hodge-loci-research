"""Check of the jet reduction in any degree: theta_L(C d_m f) = theta_{L-1}(d_m C)/(k+L) for normal AND tangential m
(the reduction only uses normal m, so the tangential cases are an independent test).  Quartic fourfold, L = 1, 2, 3."""
import sys, random
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from twoplanes_d import *
X = TwoPlanesD(4, 2, 3)
rng = random.Random(1)
ok = True
for pl, name in ((X.P1, "Pi1"), (X.P2, "Pi2")):
    for L in (1, 2, 3):
        for m in range(6):
            C = random_poly(X.sigma + 4 * L - 3, 6, rng)
            lhs = pl.theta(L, pmul(C, pdiff(X.f, m)))
            rhs = pl.theta(L - 1, pdiff(C, m)) * pow(X.k + L, PR - 2, PR) % PR
            kind = "normal" if m in pl.W else "tangential"
            print(f"{name} L={L} m={m} ({kind}): {lhs == rhs}", flush=True)
            ok &= lhs == rhs
print("all identities hold:", ok)
