# validate_p6.py: Independent Gorenstein pairing check + point-evaluation HMF check for P^6 in X'.
import time
import numpy as np
from eval_hmf import (
    P_MOD, load_sparse_poly_mat, eval_monomials, flint_rref, flint_rank,
    run_hmf_evaluation,
)


def independent_p6_gorenstein(q_path: str, p: int = P_MOD):
    """Build B' = F_p[y0..y6]/(q0|_Z',...,q6|_Z'), verify Hilbert function [1,7,21,35,35,21,7,1,0],
    and compute dim (S/I_tau')_3 = rank(B'_3 x B'_4 -> B'_7).
    """
    import itertools
    _, _, entries = load_sparse_poly_mat(q_path, p)
    mons = {d: list(itertools.combinations_with_replacement(range(7), d)) for d in range(9)}
    mid = {d: {m: i for i, m in enumerate(mons[d])} for d in range(9)}
    # Restrict q_0..q_6 to z0=...=z6=0 (keep terms with vars >= 7, shift by -7)
    q_bar = [[] for _ in range(7)]
    for r, c, terms in entries:
        for coeff, vt in terms:
            if vt and vt[0] >= 7:
                m7 = tuple(v - 7 for v in vt)
                q_bar[r].append((mid[2][m7], coeff))

    hilb, basis_mons, red_mats = [], {}, {}
    for d in range(9):
        dim_s = len(mons[d])
        if d < 2:
            hilb.append(dim_s)
            basis_mons[d] = list(range(dim_s))
            red_mats[d] = np.eye(dim_s, dtype=np.int64)
            continue
        rows = []
        for qi in range(7):
            for m_id, m in enumerate(mons[d - 2]):
                row = np.zeros(dim_s, dtype=np.int64)
                for q_id, coeff in q_bar[qi]:
                    pid = mid[d][tuple(sorted(mons[2][q_id] + m))]
                    row[pid] = (row[pid] + coeff) % p
                rows.append(row)
        R_np, pivs = flint_rref(np.array(rows, dtype=np.int64), p)
        piv_set = set(pivs)
        free = [c for c in range(dim_s) if c not in piv_set]
        nf = len(free)
        hilb.append(nf)
        basis_mons[d] = free
        red = np.zeros((nf, dim_s), dtype=np.int64)
        if nf > 0:
            red[np.arange(nf), free] = 1
            if pivs:
                red[:, pivs] = (p - R_np[:, free].T) % p
        red_mats[d] = red

    assert hilb == [1, 7, 21, 35, 35, 21, 7, 1, 0], f"Unexpected Hilbert function: {hilb}"
    soc_red = red_mats[7][0]
    b3, b4 = basis_mons[3], basis_mons[4]
    P = np.zeros((len(b3), len(b4)), dtype=np.int64)
    for a, i3 in enumerate(b3):
        for b, i4 in enumerate(b4):
            pid = mid[7][tuple(sorted(mons[3][i3] + mons[4][i4]))]
            P[a, b] = soc_red[pid]
    rk = flint_rank(P, p)
    return hilb, rk


def main():
    t0 = time.time()
    print(f"=== VALIDATION: Z' = P^6 in X' over F_{P_MOD} ===")
    hilb, dim_S_Itau = independent_p6_gorenstein("p6_data/q_polys.txt", P_MOD)
    print(f"[val] Independent B' Hilbert function: {hilb}")
    print(f"[val] Independent rank(B'_3 x B'_4 -> B'_7) = dim (S/I_tau')_3 = {dim_S_Itau} ({time.time()-t0:.1f}s)")

    # Generate 240 random points of Z' = {z0=...=z6=0} (unisolvent on N'_4 of dim 210)
    rng = np.random.default_rng(2026)
    pts = np.zeros((240, 14), dtype=np.int64)
    pts[:, 7:] = rng.integers(1, P_MOD, size=(240, 7), dtype=np.int64)

    res = run_hmf_evaluation("p6_data", pts, var_maps=[], p=P_MOD, batch_pts=20, init_pts=95)
    print(f"[val] HMF result: dim_H8={res['dim_H8']}, scalar={res['dim_scalar']}, "
          f"nonscalar={res['dim_nonscalar']} ({res['elapsed']:.1f}s)")
    assert res["dim_H8"] == dim_S_Itau == 35
    assert res["dim_scalar"] == 35 and res["dim_nonscalar"] == 0
    print(f"VALIDATION PASSED: dim Hom_HMF(M', M'(3)) = 35 == dim (S/I_tau')_3 in {time.time()-t0:.1f}s total.")


if __name__ == "__main__":
    main()
