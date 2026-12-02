"""kappa_{x4x5} vanishes when det M_p = 0 and not otherwise (random rank-1 and rank-2 tangent-cone matrices)."""
import sys, random
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from quartic_kappa import kappas
rng = random.Random(7)
for seed in range(200, 206):
    a, b, c = (rng.randrange(1, 1000) for _ in range(3))
    M1 = {(0, 2): a, (0, 3): b, (1, 2): a * c, (1, 3): b * c}          # rank 1
    M2 = {(0, 2): a, (0, 3): b, (1, 2): c, (1, 3): a + b + c}          # rank 2
    k1, k2 = kappas(seed, M1), kappas(seed, M2)
    print(f"seed {seed}: rank 1 -> kappa_x4x5 = {k1['x5x4']}, adj part nonzero: {any(k1[f'x{i}x{j}'] for i in (0,1) for j in (2,3))};"
          f"  rank 2 -> kappa_x4x5 = {k2['x5x4']}", flush=True)
