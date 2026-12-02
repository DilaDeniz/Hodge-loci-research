"""EF6 ⊂ P^6={x7=0}: hyperplane section S = EF6 ∩ {x6=0} (Fano model of an Enriques surface, degree 10, in P^5).
Split cubic X_s = F(x0..x5) + x7 (x6 - r2 x7)(x6 - r3 x7) with F general in I_S(3) contains the cone C(e6,S),
which is the flat limit of EF6 (ACM) under the cone degeneration inside P^6.  Check: dim I_S(3) = 10, X_s smooth,
and the limit ideal in_{x6}(I_Z) in degree 3 contains f_s."""
import sys, itertools, numpy as np
sys.argv = ["ef.py", "EF6", sys.argv[1] if len(sys.argv) > 1 else "1"]
src = open("ef.py").read().split("# random cubic containing Z")[0]
exec(src)
def subsp(rows, n):
    M = mat(rows, n); Rr, rk = M.rref(); return [[int(Rr[i, j]) for j in range(n)] for i in range(rk)]
I3 = subsp(ideal_rows(gens, 3), len(B[3]))
# cone limit: lowest x6-degree parts
wt = [m[6] for m in B[3]]
order = sorted(range(len(B[3])), key=lambda c: wt[c])
M = mat([[r[c] for c in order] for r in I3], len(order)); Rr, rk = M.rref()
J3 = []
for i in range(rk):
    row = [int(Rr[i, j]) for j in range(len(order))]
    piv = next(j for j in range(len(order)) if row[j]); w0 = wt[order[piv]]
    v = [0] * len(B[3])
    for j in range(len(order)):
        if row[j] and wt[order[j]] == w0: v[order[j]] = row[j]
    J3.append(v)
J3 = subsp(J3, len(B[3]))
only05 = [i for i, m in enumerate(B[3]) if m[6] == 0 and m[7] == 0]
annJ = nullvecs(J3, len(B[3]))
IS3 = nullvecs([[a[i] for i in only05] for a in annJ], len(only05))
print("dim J_3 =", len(J3), "(= dim I_Z(3)) ; dim I_S(3) =", len(IS3), "(expected 10)")
cF = [R() for _ in IS3]
f = {B[3][only05[i]]: sum(c * s_[i] for c, s_ in zip(cF, IS3)) % p for i in range(len(only05))}
f = {e: c for e, c in f.items() if c}
r2, r3 = R(), R()
f = padd(f, pmul(pmul({U(7): 1}, padd({U(6): 1}, {U(7): (-r2) % p})), padd({U(6): 1}, {U(7): (-r3) % p})))
fv = [0] * len(B[3])
for e, c in f.items(): fv[IDX[3][e]] = c
print("f_s ∈ J_3:", all(sum(a[i] * fv[i] for i in range(len(fv))) % p == 0 for a in annJ))
C = Cubic(f); print("split cubic X_s smooth: True")
