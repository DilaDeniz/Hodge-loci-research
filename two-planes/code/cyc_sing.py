"""Cycle criterion (Lemma cycle) for an arbitrary m-dimensional Z in P^{2m+1} given by equations, via Singular
(passagemath-singular).  f is a random element of I(Z)_d, B = C[z]/(I(Z) + J_f).  We print the Hilbert function
of B up to sigma+1 and, when dim B_sigma = 1, the Hilbert function of the Gorenstein algebra A of [Z]:
   A_t = B_t - dim K_t,  K_t = ((I_B : m^(sigma-t)) / I_B)_t,
since b in B_t lies in the kernel of B -> A iff b * B_(sigma-t) = 0 (B vanishes above sigma).
codim T_X V_Z = dim B_d, codim T_X NL([Z]) = dim A_d.  [Z]_prim != 0 must be checked separately (Chern classes).
Usage (as a module): run(d, m, gens_fn, name, tlist=None) where gens_fn(R) returns the generators of I(Z)."""
import random, sys, itertools, time
from sage.all__sagemath_singular import GF, PolynomialRing, ideal, matrix

P = 32003

def random_in_ideal_degree(R, gens, d, rng):
    x = R.gens(); f = R(0)
    for g in gens:
        e = d - g.degree()
        if e < 0: continue
        for mon in itertools.combinations_with_replacement(range(len(x)), e):
            mm = R(1)
            for i in mon: mm *= x[i]
            f += rng.randrange(1, P) * mm * g
    return f

def hilb_upto(I, top):
    """Hilbert function of R/I for degrees 0..top from a standard basis (I homogeneous)."""
    R = I.ring(); n = R.ngens()
    G = I.groebner_basis()
    lead = [g.lm() for g in G]
    # count standard monomials degree by degree via Hilbert series numerator
    hs = I.hilbert_numerator()
    # hilbert_numerator gives Q(t) with HS = Q(t)/(1-t)^n
    from sage.all__sagemath_singular import ZZ
    T = hs.parent().gen()
    out = []
    # expand Q(t)/(1-t)^n up to t^top
    coeffs = [hs[i] for i in range(hs.degree() + 1)]
    from math import comb
    for t in range(top + 1):
        out.append(sum(coeffs[i] * comb(t - i + n - 1, n - 1) for i in range(min(t, len(coeffs) - 1) + 1)))
    return out, G

def run(d, m, gens_fn, name, tlist=None, seed=1, full=False):
    N = 2 * m + 2; sigma = (d - 2) * (m + 1)
    R = PolynomialRing(GF(P), 'z', N, order='degrevlex')
    rng = random.Random(seed)
    IZ = gens_fn(R)
    f = random_in_ideal_degree(R, IZ, d, rng)
    J = [f.derivative(v) for v in R.gens()]
    t0 = time.time()
    IB = R.ideal(list(IZ) + J)
    hf, G = hilb_upto(IB, sigma + 1)
    msg = f"d={d} 2m={2*m} {name}: B = {hf[:sigma+1]}, dim B_(sigma+1) = {hf[sigma+1]}"
    if hf[sigma] != 1 or hf[sigma + 1] != 0:
        print(msg + " -> criterion not applicable", flush=True); return hf, None
    ts = tlist if tlist is not None else (range(sigma + 1) if full else [d])
    from sage.libs.singular.function import singular_function
    red = singular_function('reduce')
    from flint import nmod_mat
    Gstd = R.ideal(G)
    s0 = IB.normal_basis(degree=sigma)[0]
    A = {}
    cache = {}
    for t in ts:
        if t == 0 or t == sigma: A[t] = 1; continue
        ka = IB.normal_basis(degree=t); kb = IB.normal_basis(degree=sigma - t)
        prods = {}
        for u in ka:
            for v in kb:
                w = u * v
                if w not in cache: prods[w] = None
        todo = list(prods)
        for i in range(0, len(todo), 20000):
            chunk = todo[i:i + 20000]
            rr = list(red(R.ideal(chunk), Gstd)); assert len(rr) == len(chunk), (len(rr), len(chunk))
            for w, r in zip(chunk, rr): cache[w] = int(r.monomial_coefficient(s0)) if r != 0 else 0
        M = nmod_mat(len(ka), len(kb), P)
        for i, u in enumerate(ka):
            for j, v in enumerate(kb):
                M[i, j] = cache[u * v] % P
        A[t] = M.rank()
    verdict = ""
    if d in A:
        verdict = "COMPONENT" if A[d] == hf[d] else f"T NL bigger by {hf[d] - A[d]}"
    print(msg + f"; A_t for t in {sorted(A)} = {[A[t] for t in sorted(A)]}; codim T V_Z = {hf[d]}, codim T NL = {A.get(d)} -> {verdict}  [{time.time()-t0:.0f}s]", flush=True)
    return hf, A

# ---------------------------------------------------------------- ideals
def minors2(R, rows):
    out = []
    n = len(rows[0])
    for i in range(len(rows)):
        for k in range(i + 1, len(rows)):
            for a in range(n):
                for b in range(a + 1, n):
                    out.append(rows[i][a] * rows[k][b] - rows[i][b] * rows[k][a])
    return out

def scroll_ideal(av):
    def g(R):
        z = R.gens(); r1 = []; r2 = []; c = 0
        for a in av:
            cols = z[c:c + a + 1]; c += a + 1
            for i in range(a):
                r1.append(cols[i]); r2.append(cols[i + 1])
        return minors2(R, [r1, r2])
    return g

def veronese_surface(R):
    z = R.gens()
    M = [[z[0], z[1], z[2]], [z[1], z[3], z[4]], [z[2], z[4], z[5]]]
    out = []
    for (i, j) in [(0, 1), (0, 2), (1, 2)]:
        for (k, l) in [(0, 1), (0, 2), (1, 2)]:
            out.append(M[i][k] * M[j][l] - M[i][l] * M[j][k])
    return list(set(out))

def segre_ideal(a, b):
    def g(R):
        z = R.gens()
        M = [[z[i * (b + 1) + j] for j in range(b + 1)] for i in range(a + 1)]
        return minors2(R, M)
    return g

def p1_times_quadric(k):
    """P^1 x Q^k in P^{2k+3}: rows r1, r2 in C^{k+2}, rank <= 1, q(r1)=q(r2)=B(r1,r2)=0, q = y0y1+y2y3+... (+y^2)."""
    def g(R):
        z = R.gens(); n = k + 2
        r1 = list(z[:n]); r2 = list(z[n:2 * n])
        def B(u, v):
            s = 0; i = 0
            while i + 1 < n:
                s += u[i] * v[i + 1] + u[i + 1] * v[i]; i += 2
            if n % 2: s += 2 * u[n - 1] * v[n - 1]
            return s
        return minors2(R, [r1, r2]) + [B(r1, r1), B(r2, r2), B(r1, r2)]
    return g

def freudenthal(kind):
    """Legendrian variety {(a, X, Y, b)} of the cubic Jordan algebra J: closure of (1, X, X^#, N(X)).
    kind = 'R' (Sym 3x3, LG(3,6), m=6) or 'C' (3x3, Gr(3,6), m=9).  Equations: aY - X^#, bX - Y^#, XY - ab*I."""
    def g(R):
        z = list(R.gens())
        if kind == 'R':
            a = z[0]; xs = z[1:7]; ys = z[7:13]; b = z[13]
            def sym(v): return matrix(R, 3, 3, [v[0], v[1], v[2], v[1], v[3], v[4], v[2], v[4], v[5]])
            X = sym(xs); Y = sym(ys)
        else:
            a = z[0]; X = matrix(R, 3, 3, z[1:10]); Y = matrix(R, 3, 3, z[10:19]); b = z[19]
        Xs = X.adjugate(); Ys = Y.adjugate()
        eqs = list((a * Y - Xs).list()) + list((b * X - Ys).list()) + list((X * Y - a * b * matrix.identity(R, 3)).list())
        if kind == 'C': eqs += list((Y * X - a * b * matrix.identity(R, 3)).list())
        return list(set([e for e in eqs if e != 0]))
    return g

if __name__ == "__main__":
    pass
