"""The quadric that annihilates the Hodge class along an arc of H_lam (n = 6): kernel of B(eps) modulo eps^N, beyond J_2.
usage: python3 kernel_quadric.py PRIME SEED LAM R"""
import sys
src = open("arc6.py").read()
head = src.split("S1, S2, S3 = mons(1, n + 2)")[0]
exec(head)
S2 = mons(2, n + 2); addm = lambda a, b: tuple(x + y for x, y in zip(a, b))
nq = len(S2)
# unknown q(eps) = sum_a eps^a q_a ; equations: sum_{a+b=c} B_b q_a = 0 for c < N
Bq = [np.array([[T[idx4[addm(P, Q)], b] for Q in S2] for P in S2], dtype=np.int64) for b in range(N)]
A = np.zeros((nq * N, nq * N), dtype=np.int64)
for c in range(N):
    for a in range(c + 1):
        A[c * nq:(c + 1) * nq, a * nq:(a + 1) * nq] = Bq[c - a]
ker, piv = nullspace(A, p)
# leading parts q_0 of the solutions
lead = [v[:nq] for v in ker]
r_lead = rank([list(map(int, v)) for v in lead], p)
# J_2(0)
J2 = []
for m in range(n + 2):
    d = ring.diff(f6, m); v = [0] * nq
    for e, c in d.items(): v[S2.index(e)] = c
    J2.append(v)
rJ = rank(J2, p)
print(f"solutions modulo eps^{N}: {len(ker)};  span of the leading terms q_0: dim {r_lead};  dim J_2 = {rJ};  span(q_0) + J_2: dim {rank([list(map(int, v)) for v in lead] + J2, p)}")
# which monomials occur in q_0 modulo J_2: test membership of candidate quadrics in span(lead) + J_2
base = [list(map(int, v)) for v in lead] + J2; rb = rank(base, p)
def inspan(q):
    v = [0] * nq
    for e, c in q.items(): v[S2.index(e)] = c % p
    return rank(base + [v], p) == rb
U = ring.U
x7sq = {tuple(2 * int(l == 7) for l in range(8)): 1}
print("x7^2 in span(q_0) + J_2:", inspan(x7sq))
for l in range(7):
    print(f"x7*x{l} in span:", inspan({addm(U(7), U(l)): 1}), end="; ")
print()
# restriction of q_0 to the two planes and to the hyperplane x7 = 0
extra = [v for v in lead if rank(J2 + [list(map(int, v))], p) > rJ]
if extra:
    q0 = extra[0]
    terms = {S2[i]: int(q0[i]) for i in range(nq) if q0[i]}
    onP1 = any(c for e, c in terms.items() if not any(e[v] for v in (0, 1, 2, 7)))
    onP2 = any(c for e, c in terms.items() if not any(e[v] for v in (3, 4, 5, 7)))
    print("a representative q_0 outside J_2: nonzero on Pi1:", onP1, " nonzero on Pi2:", onP2, " number of terms:", len(terms))
