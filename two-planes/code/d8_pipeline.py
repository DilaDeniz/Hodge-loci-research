"""n = 8: the pipeline of Theorem E at points of the three components of D8 = {κ = 0} (exact mod p).
D8: det M(t) ≡ 0 on ℓ and every entry of adj M(t) apolar to J. Coordinates on ℓ with q8 = a s²+b u², q9 = c s²+d u² (J ∝ su),
so apolarity to J means: zero su-coefficient.  Types:
  K  common kernel:   M(t) = [N(t) | 0]·G,  mixed 2x2 minors of the 3x2 pencil N have zero su-coefficient
  I  common cokernel: M(t) = G·[R(t); 0],   same for the 2x3 pencil R
  P  compression:     M(t) = G1·[[α(s+u), β(s+u), c(t)], [0, 0, δ(s-u)], [0, 0, ε(s-u)]]·G2
  generic: no condition (control)
Reports: smoothness along Π1, Π2 (Artinian complete intersections), rank dΦ, all 28 components of κ.
usage: python3 d8_pipeline.py PRIME SEED TYPE"""
import sys, numpy as np
typ = sys.argv[3]
src = open("exact_n8_identity.py").read()
anchor = "Q8 = {m: R() for m in B[2]}; Q9 = {m: R() for m in B[2]}\n"
assert src.count(anchor) == 1
hook = anchor + "Lc, Q8, Q9 = HOOK(Lc, Q8, Q9, R)\n"
src = src.replace(anchor, hook)
sys.argv = sys.argv[:3]
def HOOK(Lc, Q8, Q9, R):
    import numpy as np
    p = P_
    inv = lambda x: pow(int(x) % p, p - 2, p)
    N = 10
    x6x7 = tuple(int(k in (6, 7)) for k in range(N))
    Q8[x6x7] = 0; Q9[x6x7] = 0
    def matmul(A, B): return [[sum(A[i][k] * B[k][j] for k in range(len(B))) % p for j in range(len(B[0]))] for i in range(len(A))]
    def rand_inv():
        while True:
            G = [[R() for _ in range(3)] for _ in range(3)]
            d = (G[0][0]*(G[1][1]*G[2][2]-G[1][2]*G[2][1]) - G[0][1]*(G[1][0]*G[2][2]-G[1][2]*G[2][0]) + G[0][2]*(G[1][0]*G[2][1]-G[1][1]*G[2][0])) % p
            if d: return G
    def solve_lin(A, b):              # small dense solve mod p
        n = len(A); M = [row[:] + [b[i]] for i, row in enumerate(A)]
        for c in range(n):
            r = next(r for r in range(c, n) if M[r][c] % p)
            M[c], M[r] = M[r], M[c]; iv = inv(M[c][c]); M[c] = [x * iv % p for x in M[c]]
            for r2 in range(n):
                if r2 != c and M[r2][c]:
                    f = M[r2][c]; M[r2] = [(x - f * y) % p for x, y in zip(M[r2], M[c])]
        return [M[i][n] for i in range(n)]
    def pencil_32():
        """3x2 pencils N6, N7 whose three 2x2 minors have zero su-coefficient (linear in N6 for fixed N7)"""
        N7 = [[R() for _ in range(2)] for _ in range(3)]
        idx = [(r, c) for r in range(3) for c in range(2)]
        rows, rhs = [], []
        for r1, r2 in [(0, 1), (0, 2), (1, 2)]:
            # su-coeff = N6[r1][0]N7[r2][1] + N7[r1][0]N6[r2][1] - N6[r1][1]N7[r2][0] - N7[r1][1]N6[r2][0]
            row = [0] * 6
            row[idx.index((r1, 0))] += N7[r2][1]; row[idx.index((r2, 1))] += N7[r1][0]
            row[idx.index((r1, 1))] -= N7[r2][0]; row[idx.index((r2, 0))] -= N7[r1][1]
            rows.append([x % p for x in row]); rhs.append(0)
        # rref, free variables random
        M = [rows[i] + [rhs[i]] for i in range(3)]; piv = []; r = 0
        for c in range(6):
            k = next((k for k in range(r, 3) if M[k][c] % p), None)
            if k is None: continue
            M[r], M[k] = M[k], M[r]; iv = inv(M[r][c]); M[r] = [x * iv % p for x in M[r]]
            for k2 in range(3):
                if k2 != r and M[k2][c]:
                    f = M[k2][c]; M[k2] = [(x - f * y) % p for x, y in zip(M[k2], M[r])]
            piv.append(c); r += 1
            if r == 3: break
        x = [0] * 6
        for c in range(6):
            if c not in piv: x[c] = R()
        for i, c in enumerate(piv): x[c] = (M[i][6] - sum(M[i][c2] * x[c2] for c2 in range(6) if c2 not in piv)) % p
        N6 = [[x[idx.index((r, c))] for c in range(2)] for r in range(3)]
        return N6, N7
    if typ == "K":
        N6, N7 = pencil_32(); G = rand_inv()
        M6 = matmul([r + [0] for r in N6], G); M7 = matmul([r + [0] for r in N7], G)
    elif typ == "I":
        N6, N7 = pencil_32(); G = rand_inv()
        T = lambda X: [[X[i][j] for i in range(3)] for j in range(2)]
        M6 = matmul(G, T(N6) + [[0, 0, 0]]); M7 = matmul(G, T(N7) + [[0, 0, 0]])
    elif typ == "P":
        al, be, de, ep = R(), R(), R(), R(); c6, c7 = R(), R()
        A6 = [[al, be, c6], [0, 0, de], [0, 0, ep]]
        A7 = [[al, be, c7], [0, 0, (-de) % p], [0, 0, (-ep) % p]]
        G1, G2 = rand_inv(), rand_inv()
        M6 = matmul(matmul(G1, A6), G2); M7 = matmul(matmul(G1, A7), G2)
    else:
        return Lc, Q8, Q9
    for i in range(3):
        for j in range(3): Lc[i][j][6] = M6[i][j]; Lc[i][j][7] = M7[i][j]
    return Lc, Q8, Q9
P_ = int(sys.argv[1])
g = {"__name__": "d8", "HOOK": HOOK}
exec(compile(src, "exact_n8_identity.py", "exec"), g)
# smoothness along the planes, binary data, rank dΦ
p, B, IDX, hs, forms, N = g["p"], g["B"], g["IDX"], g["hs"], g["forms"], g["N"]
mons, rref = g["mons"], g["rref"]
for j in range(2):
    comp = [v for v in range(N) if v not in forms[j]]
    B6 = mons(6, 5); i6 = {m: k for k, m in enumerate(B6)}
    rows = []
    for hh in hs[j]:
        hr = {tuple(e[v] for v in comp): c for e, c in hh.items() if all(e[v] == 0 for v in forms[j])}
        for m in mons(4, 5):
            v = np.zeros(len(B6), dtype=np.int64)
            for e, c in hr.items(): v[i6[tuple(a + b for a, b in zip(e, m))]] = (v[i6[tuple(a + b for a, b in zip(e, m))]] + c) % p
            rows.append(v)
    _, piv = rref(np.array(rows))
    print(f"   X smooth along Π{j+1} (complete intersection Artinian, (S/(h))_6 = 0): {len(piv) == len(B6)}")
sp, s, u, Mt, Jb, pair = g["sp"], g["s"], g["u"], g["Mt"], g["Jb"], g["pair"]
C3 = sp.expand(Mt.det()); adjM = Mt.adjugate()
print(f"   det M(t) mod p ≡ 0: {all(int(sp.Rational(c).p) % p == 0 for c in sp.Poly(C3, s, u).coeffs()) if C3 != 0 else True};"
      f"  <J, adj M_ji> ≡ 0 mod p for all i,j: {all(g['modp'](pair(Jb, adjM[j, i], 2)) == 0 for i in range(3) for j in range(3))}")
D = g["D"]
for lam in (2, -1):
    Mx = (D[0] + lam * D[1]) % p
    _, piv = rref(Mx)
    print(f"   rank dΦ (λ = {lam}) = {len(piv)}")
