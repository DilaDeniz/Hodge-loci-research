"""Hodge loci of rational Hodge classes on the Fermat hypersurface X = {sum x_i^d = 0} subset P^{2m+1}.
R = C[x]/(x_i^{d-1}); H^{m,m}_prim has basis x^{a-1}, a in [1,d-1]^N, sum a = d(m+1) (N = 2m+2).
Hodge characters (Shioda): |t a| = m+1 for every t in (Z/d)^*.  A rational class supported on a Galois-stable set T
of characters has period functional phi(x^{a-1}) = c_a; for the tangent space only the C-span matters, so we take
the c_a generic (random mod p).  dim A_d = rank of S_d x S_{sigma-d} -> C; the Hodge locus of the class has
tangent dimension dim R_d - dim A_d in the moduli space, and the class is isolated (Hodge locus = one point of
moduli, smooth and reduced) iff dim A_d = dim R_d.
usage: python3 fermat_isolated.py d m"""
import sys, itertools, random
from math import gcd
from flint import nmod_mat
PR = 1000003

def chars(d, m):
    N = 2 * m + 2; units = [t for t in range(1, d) if gcd(t, d) == 1]
    out = []
    for ms in itertools.combinations_with_replacement(range(1, d), N):
        if sum(ms) != d * (m + 1): continue
        if all(sum((t * x) % d for x in ms) == d * (m + 1) for t in units):
            for p in set(itertools.permutations(ms)): out.append(p)
    return sorted(set(out)), units

def decomposable(a, d):
    """a splits into pairs (x, d-x) -> lies in the span of linear cycle classes (Ran, Shioda)."""
    a = list(a)
    if not a: return True
    x = a[0]
    for j in range(1, len(a)):
        if a[j] == d - x:
            return decomposable(a[1:j] + a[j + 1:], d)
    return False

def standard(a, d):
    """Aoki's standard triples/quadruples are not tested here; we only separate pair-decomposable characters."""
    return decomposable(a, d)

def monos(N, deg, cap):
    out = []
    def rec(i, left, cur):
        if i == N - 1:
            if left <= cap: out.append(tuple(cur + [left]))
            return
        for e in range(min(cap, left) + 1): rec(i + 1, left - e, cur + [e])
    rec(0, deg, []); return out

def rankA(d, m, T, t, seed=0):
    N = 2 * m + 2; sigma = (d - 2) * (m + 1)
    rng = random.Random(seed); c = {a: rng.randrange(1, PR) for a in T}
    U = monos(N, t, d - 2); V = monos(N, sigma - t, d - 2)
    M = nmod_mat(len(U), len(V), PR)
    for i, u in enumerate(U):
        for j, v in enumerate(V):
            w = tuple(x + y + 1 for x, y in zip(u, v))
            if w in c: M[i, j] = c[w]
    return M.rank(), len(U)

if __name__ == "__main__":
    d, m = int(sys.argv[1]), int(sys.argv[2])
    N = 2 * m + 2; sigma = (d - 2) * (m + 1)
    B, units = chars(d, m)
    dec = [a for a in B if decomposable(a, d)]; exc = [a for a in B if not decomposable(a, d)]
    Rd = len(monos(N, d, d - 2))
    print(f"Fermat d={d} 2m={2*m}: sigma={sigma}, level={2*(sigma//d)}, dim R_d = {Rd} (= dim of moduli), "
          f"Hodge characters: {len(B)} ({len(dec)} pair-decomposable, {len(exc)} exceptional)")
    # Galois x S_N orbit types of exceptional characters
    types = {}
    for a in exc:
        key = min(tuple(sorted(((t * x) % d) for x in a)) for t in units)
        types.setdefault(key, []).append(a)
    for key, members in sorted(types.items()):
        # one Galois orbit (single character and its conjugates)
        a0 = members[0]; orb = sorted(set(tuple((t * x) % d for x in a0) for t in units))
        r1, _ = rankA(d, m, orb, d)
        rt, _ = rankA(d, m, members, d)
        print(f"  exceptional type {key}: {len(members)} characters; one Galois orbit: dim A_d = {r1} "
              f"(Hodge locus tangent dim {Rd - r1}); all permutations: dim A_d = {rt} (tangent dim {Rd - rt})", flush=True)
    for name, T in [("all pair-decomposable", dec), ("all exceptional", exc), ("all Hodge classes", B)]:
        if not T: continue
        r, _ = rankA(d, m, T, d)
        print(f"  generic class in span of {name}: dim A_d = {r}, Hodge locus tangent dim = {Rd - r}"
              + ("  -> ISOLATED" if r == Rd else ""), flush=True)
    if dec:
        # a single linear cycle class: pairs (0,1),(2,3),...: characters with a_{2i}+a_{2i+1}=d
        lin = [a for a in dec if all(a[2 * i] + a[2 * i + 1] == d for i in range(m + 1))]
        r, _ = rankA(d, m, lin, d)
        print(f"  span of linear cycles of pair type (01)(23)..: dim A_d = {r}", flush=True)
