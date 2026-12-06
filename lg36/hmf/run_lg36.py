# run_lg36.py: Verify catalecticant rank == 150 and compute dim Hom_{HMF^gr(f)}(M, M(3)) mod 536870909
# for Z = LG(3,6) via G_8-isotypic point evaluation.
import time
import numpy as np
from eval_hmf import P_MOD, load_const_mat, flint_rank, run_hmf_evaluation


def generate_freudenthal_points(n_pts: int, p: int = P_MOD, seed: int = 2026) -> np.ndarray:
    """Sample points (1, X, adj(X), det(X)) on Z = LG(3,6) in coordinates z0..z13."""
    rng = np.random.default_rng(seed)
    X = rng.integers(1, p, size=(n_pts, 6), dtype=np.int64)
    x11, x22, x33, x12, x13, x23 = [X[:, k] for k in range(6)]
    y11 = (x22 * x33 - x23 * x23) % p
    y22 = (x11 * x33 - x13 * x13) % p
    y33 = (x11 * x22 - x12 * x12) % p
    y12 = (x13 * x23 - x12 * x33) % p
    y13 = (x12 * x23 - x13 * x22) % p
    y23 = (x12 * x13 - x11 * x23) % p
    det = (x11 * y11 + x12 * y12 + x13 * y13) % p
    pts = np.empty((n_pts, 14), dtype=np.int64)
    pts[:, 0] = 1
    pts[:, 1:7] = X
    pts[:, 7], pts[:, 8], pts[:, 9] = y11, y22, y33
    pts[:, 10], pts[:, 11], pts[:, 12] = y12, y13, y23
    pts[:, 13] = det
    return pts


def g8_var_maps(p: int = P_MOD):
    """14x14 coordinate action matrices for s1, s2, tau on z0..z13."""
    s1 = np.eye(14, dtype=np.int64)
    for idx in (4, 5, 10, 11):
        s1[idx, idx] = p - 1
    s2 = np.eye(14, dtype=np.int64)
    for idx in (4, 6, 10, 12):
        s2[idx, idx] = p - 1
    perm = [13, 7, 8, 9, 10, 11, 12, 1, 2, 3, 4, 5, 6, 0]
    tau = np.zeros((14, 14), dtype=np.int64)
    for i, j in enumerate(perm):
        tau[i, j] = 1
    return [s1, s2, tau]


def main():
    t0 = time.time()
    print(f"=== LG(3,6) G_8-ISOTYPIC HMF COMPUTATION over F_{P_MOD} ===")

    # Check 1: Catalecticant rank == 150
    Cat = load_const_mat("lg_data/catalecticant.txt", P_MOD)
    rk_cat = flint_rank(Cat, P_MOD)
    print(f"[lg36] Catalecticant {Cat.shape} rank = dim (S/I_tau)_3 = {rk_cat} ({time.time()-t0:.1f}s)")
    assert rk_cat == 150, f"Expected catalecticant rank 150, got {rk_cat}!"

    # Generate 360 Freudenthal points -> 2,880 G_8-orbit points (unisolvent on N_5 of dim 2,548)
    pts = generate_freudenthal_points(720, P_MOD, seed=2026)
    var_maps = g8_var_maps(P_MOD)

    res = run_hmf_evaluation("lg_data", pts, var_maps=var_maps, p=P_MOD, batch_pts=16, init_pts=52)
    print("\n=== FINAL LG(3,6) RESULT ===")
    print(f"  dim Hom_HMF(M, M(3)) mod {P_MOD} = {res['dim_H8']} "
          f"(scalar={res['dim_scalar']}, nonscalar={res['dim_nonscalar']})")
    print(f"  Total Python time: {time.time()-t0:.1f}s")
    if res["dim_H8"] == 150:
        print("CERTIFIED (pending check_smooth_lg36.sing): dim_Q Hom_HMF(M, M(3)) = 150 -> "
              "M is tight in deg 3; NL(tau) is smooth of codim 150 at X and tau stays algebraic.")
    else:
        print(f"OBSERVED mod-{P_MOD} upper bound {res['dim_H8']} > 150 "
              f"(scalar={res['dim_scalar']}, nonscalar={res['dim_nonscalar']}).")


if __name__ == "__main__":
    main()
