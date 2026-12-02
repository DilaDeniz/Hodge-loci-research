"""Key geometric input of the cylinder argument (exact mod p).
n = 2m, X0 a random cubic containing an m-plane Pi; Lam ⊂ Pi a random (m-1)-plane.
T_Lam F_{m-1}(X0) = {(a_v) in S_1(Lam)^{m+2} : sum a_v dF/dg_v |_Lam = 0}; one of the forms g_v cuts Lam inside Pi and has dF/dg_v|_Lam = 0.
Smoothness of F_{m-1}(X0) at Lam with the expected dimension  <=>  dim T = expected dim = m(m+2) - C(m+2,3).
Checked for m = 3 (cubic sixfolds, planes) and m = 4 (cubic eightfolds, 3-planes), at several Lam of a pencil."""
import itertools, random, flint
p = 1000003
def mons(n, D): return [m for m in itertools.product(range(D+1), repeat=n) if sum(m) == D]
from math import comb
for m, trials in ((3, 6), (4, 6)):
    N = 2*m + 2                      # P^{2m+1}
    rnd = random.Random(m)
    # Pi = V(x_0..x_m) (an m-plane, coordinates x_{m+1}..x_{2m+1});  F = sum_{v<=m} x_v h_v
    h = [{e: rnd.randrange(p) for e in mons(N, 2)} for v in range(m+1)]
    expected = m*(m+2) - comb(m+2, 3)
    ok = 0
    for t in range(trials):
        # Lam ⊂ Pi: a random hyperplane of Pi, written as x_{m+1} = sum c_j x_j (j >= m+2), coordinates y = x_{m+2}..x_{2m+1}
        c = [rnd.randrange(p) for _ in range(m)]
        k = m                          # number of coordinates on Lam
        def restrict(Q):               # quadric on P^{2m+1} -> quadric in y (x_v = 0 for v <= m, x_{m+1} = c·y)
            out = {}
            for e, a in Q.items():
                if any(e[v] for v in range(m+1)): continue
                # expand x_{m+1}^{e[m+1]} = (c·y)^{e[m+1]}
                terms = {tuple(0 for _ in range(k)): a}
                for _ in range(e[m+1]):
                    new = {}
                    for ee, aa in terms.items():
                        for j in range(k):
                            f = list(ee); f[j] += 1; f = tuple(f)
                            new[f] = (new.get(f, 0) + aa * c[j]) % p
                    terms = new
                for ee, aa in terms.items():
                    f = tuple(ee[j] + e[m+2+j] for j in range(k))
                    out[f] = (out.get(f, 0) + aa) % p
            return out
        hb = [restrict(Q) for Q in h]
        B1, B3 = mons(k, 1), mons(k, 3); i3 = {e: i for i, e in enumerate(B3)}
        rows = []
        for Q in hb:                    # columns of the map S_1^{m+1} -> S_3
            for l in B1:
                v = [0]*len(B3)
                for e, a in Q.items(): v[i3[tuple(x+y for x, y in zip(e, l))]] = (v[i3[tuple(x+y for x, y in zip(e, l))]] + a) % p
                rows.append(v)
        rk = flint.nmod_mat(rows, p).rank()
        dimT = k + (len(rows) - rk)    # a_g free for the form cutting Lam in Pi (k dims) + linear syzygies
        ok += (dimT == expected)
        print(f"m = {m}: Lam #{t}: dim T_Lam F = {dimT}  (expected dimension {expected})")
    print(f"m = {m}: smooth of expected dimension at {ok}/{trials} planes of Pi\n")
# the pairing [Pi].([Pi] - h^m/3) with Pi^2 = c_m(N_{Pi/X}), c(N) = (1+h)^{m+1}/(1+3h)
for m in (3, 4):
    cm = sum(comb(m+1, j) * (-3)**(m-j) for j in range(m+1))   # c(N) = (1+h)^(m+1)/(1+3h)
    print(f"m = {m}: Pi^2 = {cm},  [Pi].([Pi] - h^m/3) = {cm} - 1/3 != 0")
