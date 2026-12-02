"""Scroll joins with a point: the parameter count of the balanced scroll S(1^{m-1},2) spanning a hyperplane,
   h^0(O(d)) - (2m+2)^2 + dim Stab,  dim Stab = m^2 + 2m + 5  (Aut S(1^{m-1},2) has dimension m^2+2),
against the join formula [t^d] (A_{S_{m-1}}(t) * (1 + t + ... + t^{d-2})) of Theorem join with A from Theorem scrolld."""
from math import comb
from scroll_degree_d import hilbA, polymul
bad = 0
for d in range(3, 9):
    for m in range(3, 10):
        if (d - 2) * (m + 1) < 2 * d: continue
        h0 = sum(comb(a + m - 2, m - 2) * (a + 2 * (d - a) + 1) for a in range(d + 1))
        par = h0 - (2 * m + 2) ** 2 + m * m + 2 * m + 5
        AS = hilbA(d, m - 1)[: (d - 2) * m + 1]
        join = polymul(AS, [1] * (d - 1))[d]
        ok = par == join; bad += not ok
        print(f"d={d} m={m}: parameter count {par}, join formula {join}, {'equal' if ok else 'DIFFERENT'}")
print("all equal" if bad == 0 else f"{bad} differ")
