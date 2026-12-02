"""Localisation of φ_j, ψ_j and κ at the nodes of Y0 = X ∩ {x7 = 0}  (exact rational arithmetic).
We build X ⊃ Π1 ∪ Π2 whose 15 nodes on Y0 are rational: on Π1 the three quadrics h̄_i = Σ_j y_j L_ij(0,y,z) span the net
<ℓ_k ℓ'_k> of reducible quadrics through p, whose 8 base points are intersections of planes; same on Π2.
Checks (all exact over Q):
  (N1) φ1(P) = Σ_{q ∈ Z8} P(v_q) / (Q7(v_q) c1(v_q))  for random P ∈ S_4, where ∇h̄0 × ∇h̄1 × ∇h̄2 = c1(v)·v;
       φ2(P) = −Σ_{q ∈ Z8'} P(v_q) / (Q7(v_q) c2(v_q))   (the sign is the orientation convention of the code);
  (N2) ψ1(x7 G) = ¼ Σ_{q ∈ Z8} w_q G(v_q)/Q7(v_q) for random G ∈ S_6 (w_q the weights of N1), same for ψ2;
  (N3) κ = −1/(4 w_p Q7(p)) = −c1(p)/4 = −det(M_p)/4.
usage: python3 node_check.py SEED"""
import sys, random, itertools
from flint import fmpz_mat, fmpq_mat, fmpq
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
rnd = random.Random(seed); ri = lambda a=-3, b=3: rnd.randint(a, b)
def nz():
    while True:
        v = ri()
        if v: return v

# ---------- plane data in local coordinates w = (u0,u1,u2,z):  Π1: u = y = (x3,x4,x5), Π2: u = x = (x0,x1,x2); z = x6
def net(seed_shift):
    """three reducible quadrics n_k = (a_k·u)(b_k·u + β_k z) through p = e_z; returns coefficient data and the 8 base points"""
    while True:
        a = [[ri() for _ in range(3)] for _ in range(3)]
        b = [[ri() for _ in range(3)] + [nz()] for _ in range(3)]
        if fmpz_mat(a).det() == 0: continue
        R = [[a[k][j] * b[k][3] for j in range(3)] for k in range(3)]     # coefficient of u_j z in n_k
        if fmpz_mat(R).det() == 0: continue
        pts = []
        ok = True
        for s in itertools.product((0, 1), repeat=3):
            rows = [(a[k] + [0]) if s[k] == 0 else b[k] for k in range(3)]
            K, nul = fmpz_mat(rows).nullspace()
            if nul != 1: ok = False; break
            v = [int(K[i, 0]) for i in range(4)]
            pts.append(v)
        if ok and len({tuple(v) for v in pts}) == 8: return a, b, R, pts

def quad_of_net(a, b, coeffs):
    """Σ_k coeffs[k] (a_k·u)(b_k·u + β_k z) as dict over exponents of (u0,u1,u2,z)"""
    out = {}
    for k in range(3):
        for i in range(3):
            for j in range(4):
                e = [0, 0, 0, 0]; e[i] += 1; e[j] += 1
                out[tuple(e)] = out.get(tuple(e), 0) + coeffs[k] * a[k][i] * b[k][j]
    return {e: c for e, c in out.items() if c}

a1, b1, R1, Z1 = net(0)
a2, b2, R2, Z2 = net(1)
M0 = [[ri() for _ in range(3)] for _ in range(3)]
while fmpz_mat(M0).det() == 0: M0 = [[ri() for _ in range(3)] for _ in range(3)]
d1, d2 = fmpz_mat(R1).det(), fmpz_mat(R2).det()
M = [[int(M0[i][j] * d1 * d2) for j in range(3)] for i in range(3)]
def adj(Mx):
    Mi = fmpq_mat(Mx).inv(); d = fmpz_mat(Mx).det()
    return [[int(Mi[i, j] * d) for j in range(3)] for i in range(3)]
A = (fmpz_mat(M0) * fmpz_mat(adj(R1))) * int(d2)            # q_i = Σ_k A_ik n_k   ->  z-part matrix = M
B = (fmpz_mat(M0).transpose() * fmpz_mat(adj(R2))) * int(d1)  # q'_j = Σ_k B_jk n'_k ->  coeff of x_i z in q'_j = M_ij
q1 = [quad_of_net(a1, b1, [int(A[i, k]) for k in range(3)]) for i in range(3)]
q2 = [quad_of_net(a2, b2, [int(B[j, k]) for k in range(3)]) for j in range(3)]
for i in range(3):
    for j in range(3):
        ej = [0, 0, 0, 1]; ej[j] += 1
        assert q1[i].get(tuple(ej), 0) == M[i][j] and q2[j].get(tuple([1 if t == i else 0 for t in range(3)] + [1]), 0) == M[i][j]
    assert q1[i].get((0, 0, 0, 2), 0) == 0
# L_ij(x, y, z) = M_ij z + b_ij(y) + c_ij(x):  q_i = Σ_j y_j (M_ij z + b_ij(y)),  q'_j = Σ_i x_i (M_ij z + c_ij(x))
Lint = [[[0] * 7 for _ in range(3)] for _ in range(3)]
for i in range(3):
    for j in range(3): Lint[i][j][6] = M[i][j]
for i in range(3):
    for e, c in q1[i].items():
        if e[3]: continue
        us = [t for t in range(3) for _ in range(e[t])]; j, other = us[0], us[1]
        Lint[i][j][3 + other] += c                          # y_j · y_other
for j in range(3):
    for e, c in q2[j].items():
        if e[3]: continue
        us = [t for t in range(3) for _ in range(e[t])]; i, other = us[0], us[1]
        Lint[i][j][other] += c                              # x_i · x_other
N = 8
mons = lambda D: [m for m in itertools.product(range(D + 1), repeat=N) if sum(m) == D]
def emb(w, plane):
    v = [0] * 8; us = (3, 4, 5) if plane == 1 else (0, 1, 2)
    for t in range(3): v[us[t]] = w[t]
    v[6] = w[3]; return v
def evi(poly, v):
    s = 0
    for e, c in poly.items():
        t = c
        for k in range(8): t *= v[k] ** e[k]
        s += t
    return s
while True:
    Q7 = {m: ri() for m in mons(2)}
    Q7[(0, 0, 0, 0, 0, 0, 2, 0)] = nz()
    if all(evi(Q7, emb(w, 1)) != 0 for w in Z1) and all(evi(Q7, emb(w, 2)) != 0 for w in Z2): break
print("nodes Π1:", Z1); print("nodes Π2:", Z2)

# ---------- run the exact pipeline of certify_exact.py on this cubic
src = open("certify_exact.py").read()
start = src.index("Lint = [[[rnd.randint"); stop = src.index("scal = [1] * N")
src = src[:start] + src[stop:]
sys.argv = ["certify_exact.py", str(seed), "generic"]
g = {"Lint": Lint, "Q7": Q7, "__name__": "node"}
exec(compile(src, "certify_exact.py", "exec"), g)
phi, psis, E1, E2, kappa, f = g["phi"], g["psis"], g["E1"], g["E2"], g["kappa"], g["f"]
basis, IDX, add, U, psival = g["basis"], g["IDX"], g["add"], g["U"], g["psival"]

# ---------- node data
def ev(poly, v):            # evaluate a dict polynomial at an 8-vector v
    s = fmpq(0)
    for e, c in poly.items():
        t = fmpq(c)
        for k in range(N):
            if e[k]: t *= fmpq(v[k]) ** e[k]
        s += t
    return s
def embed(w, plane):        # local coords (u0,u1,u2,z) -> P^7
    v = [0] * 8
    us = (3, 4, 5) if plane == 1 else (0, 1, 2)
    for t in range(3): v[us[t]] = w[t]
    v[6] = w[3]; return v
def grad(poly, v):
    out = []
    for k in range(N):
        s = fmpq(0)
        for e, c in poly.items():
            if e[k]:
                t = fmpq(c * e[k])
                for l in range(N):
                    ex = e[l] - (1 if l == k else 0)
                    if ex: t *= fmpq(v[l]) ** ex
                s += t
        out.append(s)
    return out
def cross(rows):            # generalized cross product in C^4: n·d = det[rows; d]
    return [fmpq_mat([r for r in rows] + [[fmpq(int(t == k)) for t in range(4)]]).det() for k in range(4)]
hs = g["hs"]                # hs[0] = (h0,h1,h2,Q7-part) for Π1, hs[1] for Π2
Q7poly = {e: c for e, c in Q7.items()}
def node_weights(plane):
    Z = Z1 if plane == 1 else Z2
    loc = (3, 4, 5, 6) if plane == 1 else (0, 1, 2, 6)
    W = []
    for w in Z:
        v = embed(w, plane)
        G = [[grad(hs[plane - 1][i], v)[l] for l in loc] for i in range(3)]
        n = cross(G)
        # n = c·w
        k = next(t for t in range(4) if w[t] != 0); c = n[k] / w[k]
        assert all(n[t] == c * w[t] for t in range(4)), "cross product not proportional to v"
        qv = ev(Q7poly, v)
        assert qv != 0 and c != 0
        W.append((v, c, qv))
    return W
W1, W2 = node_weights(1), node_weights(2)
sg = {1: 1, 2: -1}
def phi_node(plane, P):
    W = W1 if plane == 1 else W2
    return sg[plane] * sum((ev(P, v) / (qv * c) for v, c, qv in W), fmpq(0))
m4 = basis[4]; i4 = IDX[4]
ok1 = True
for trial in range(6):
    P = {m: ri() for m in rnd.sample(m4, 12)}
    for plane in (1, 2):
        lhs = sum((phi[plane - 1][i4[e]] * c for e, c in P.items()), fmpq(0))
        ok1 &= (lhs == phi_node(plane, P))
print(f"(N1) φ_j(P) = ±Σ_nodes P(v)/(Q7(v) c(v)) for 6 random P, both planes: {ok1}")
ok2 = True
m6 = basis[6] if 6 in basis else mons(6)
for trial in range(4):
    G = {m: ri() for m in rnd.sample(m6, 15)}
    x7G = {add(e, U(7)): c for e, c in G.items()}
    for plane in (1, 2):
        lhs = sum((psival(plane - 1, e) * c for e, c in x7G.items()), fmpq(0))
        W = W1 if plane == 1 else W2
        rhs = sg[plane] * sum((ev(G, v) / (qv * c) / qv for v, c, qv in W), fmpq(0)) / 4
        ok2 &= (lhs == rhs)
print(f"(N2) ψ_j(x7 G) = ¼ Σ_nodes w_q G(v)/Q7(v) for 4 random G, both planes: {ok2}")
p_entry = next((v, c, qv) for v, c, qv in W1 if v == [0, 0, 0, 0, 0, 0, v[6], 0] and v[6] != 0)
vp, cp, qp = p_entry
wp = 1 / (qp * cp)
# normalise to the representative v_p = e6
s6 = fmpq(vp[6]); wp_e6 = wp * s6 ** 4; qp_e6 = qp / s6 ** 2; cp_e6 = cp / s6 ** 2
detM = fmpz_mat(M).det()
print(f"(N3) κ = {kappa};  −1/(4 w_p Q7(p)) = {-1 / (4 * wp_e6 * qp_e6)};  −c1(p)/4 = {-cp_e6 / 4};  −det M_p/4 = {fmpq(-int(detM), 4)}")
print("     all equal:", kappa == -1 / (4 * wp_e6 * qp_e6) == -cp_e6 / 4 == fmpq(-int(detM), 4))
