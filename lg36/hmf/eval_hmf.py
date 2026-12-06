# eval_hmf.py
# Point-evaluation & G-isotypic exact cohomology engine for Hom_{HMF^gr(f)}(M, M(3)) = Ext^8_R(S/I, S/I(-9)).
import gc
import os
import re
import time
import itertools
import numpy as np
import flint

P_MOD = 536870909  # 2^29 - 3: prime supported by all Singular builds and exact 15-bit float64 BLAS


def mod_matmul(A: np.ndarray, B: np.ndarray, p: int = P_MOD) -> np.ndarray:
    """Bit-exact (A @ B) % p via 15-bit split OpenBLAS float64 (exact for p < 2^30, inner dim <= 4e6)."""
    m, k = A.shape
    k2, n = B.shape
    assert k == k2
    if m == 0 or n == 0 or k == 0:
        return np.zeros((m, n), dtype=np.int64)
    A = np.mod(A, p)
    B = np.mod(B, p)
    mask = (1 << 15) - 1
    A0 = (A & mask).astype(np.float64)
    A1 = (A >> 15).astype(np.float64)
    B0 = (B & mask).astype(np.float64)
    B1 = (B >> 15).astype(np.float64)
    C00 = np.rint(A0 @ B0).astype(np.int64) % p
    C01 = (np.rint(A0 @ B1).astype(np.int64) + np.rint(A1 @ B0).astype(np.int64)) % p
    C11 = np.rint(A1 @ B1).astype(np.int64) % p
    return (C00 + ((C01 << 15) % p) + ((C11 << 30) % p)) % p


def flint_rref(arr: np.ndarray, p: int = P_MOD):
    """Return (R_nonzero, piv_cols) via python-flint nmod_mat."""
    m, n = arr.shape
    if m == 0 or n == 0:
        return np.zeros((0, n), dtype=np.int64), []
    M = flint.nmod_mat(np.mod(arr, p).tolist(), p)
    R, rk = M.rref()
    del M
    if rk == 0:
        return np.zeros((0, n), dtype=np.int64), []
    R_np = np.array([[int(x) for x in row] for row in R.tolist()[:rk]], dtype=np.int64)
    pivs = [int(np.argmax(R_np[r] != 0)) for r in range(rk)]
    return R_np, pivs


def flint_rank(arr: np.ndarray, p: int = P_MOD) -> int:
    m, n = arr.shape
    if m == 0 or n == 0:
        return 0
    M = flint.nmod_mat(np.mod(arr, p).tolist(), p)
    rk = int(M.rank())
    del M
    return rk


def flint_nullspace(arr: np.ndarray, p: int = P_MOD) -> np.ndarray:
    m, n = arr.shape
    if n == 0:
        return np.zeros((0, 0), dtype=np.int64)
    if m == 0:
        return np.eye(n, dtype=np.int64)
    R_np, pivs = flint_rref(arr, p)
    piv_set = set(pivs)
    free = [c for c in range(n) if c not in piv_set]
    nd = len(free)
    if nd == 0:
        return np.zeros((n, 0), dtype=np.int64)
    N = np.zeros((n, nd), dtype=np.int64)
    N[free, np.arange(nd)] = 1
    if pivs:
        N[pivs, :] = (p - R_np[:, free]) % p
    return N


def flint_inv(arr: np.ndarray, p: int = P_MOD) -> np.ndarray:
    n = arr.shape[0]
    assert arr.shape == (n, n)
    if n == 0:
        return np.zeros((0, 0), dtype=np.int64)
    M = flint.nmod_mat(np.mod(arr, p).tolist(), p)
    Minv = M.inv()
    return np.array([[int(x) for x in row] for row in Minv.tolist()], dtype=np.int64)


def parse_poly_to_terms(expr: str, p: int = P_MOD):
    """Parse Singular short=0 polynomial in z0..z13 -> list of (coeff mod p, sorted_var_tuple)."""
    s = expr.strip().replace(" ", "")
    if not s or s == "0":
        return []
    if s[0] not in "+-":
        s = "+" + s
    terms = []
    for tok in re.findall(r"[+-][^+-]+", s):
        sign = 1 if tok[0] == "+" else -1
        coeff = sign
        vlist = []
        for fac in tok[1:].split("*"):
            if fac.startswith("z"):
                if "^" in fac:
                    vn, es = fac.split("^")
                    vlist.extend([int(vn[1:])] * int(es))
                else:
                    vlist.append(int(fac[1:]))
            else:
                coeff = (coeff * int(fac)) % p
        coeff %= p
        if coeff:
            terms.append((coeff, tuple(sorted(vlist))))
    return terms


def load_sparse_poly_mat(path: str, p: int = P_MOD):
    """Load Singular export_mat file -> (nrows, ncols, list of (r, c, terms))."""
    entries = []
    with open(path, "r") as fh:
        nr, nc = map(int, fh.readline().split())
        for line in fh:
            line = line.strip()
            if not line:
                continue
            parts = line.split(None, 2)
            r, c = int(parts[0]), int(parts[1])
            terms = parse_poly_to_terms(parts[2], p)
            if terms:
                entries.append((r, c, terms))
    return nr, nc, entries


def load_const_mat(path: str, p: int = P_MOD) -> np.ndarray:
    nr, nc, entries = load_sparse_poly_mat(path, p)
    M = np.zeros((nr, nc), dtype=np.int64)
    for r, c, terms in entries:
        for coeff, vt in terms:
            assert len(vt) == 0, f"Non-constant entry in {path}!"
            M[r, c] = (M[r, c] + coeff) % p
    return M


def load_monomial_basis(path: str):
    """Load Singular export_ideal file of monomials -> list of sorted variable tuples."""
    mons = []
    with open(path, "r") as fh:
        n = int(fh.readline().strip())
        for _ in range(n):
            line = fh.readline().strip()
            if not line or line == "0":
                continue
            terms = parse_poly_to_terms(line, P_MOD)
            assert len(terms) == 1
            mons.append(terms[0][1])
    return mons


def eval_monomials(pts: np.ndarray, mon_list: list, p: int = P_MOD) -> np.ndarray:
    """Evaluate list of monomials (sorted var tuples) at pts (M, 14) -> (M, len(mon_list))."""
    M = pts.shape[0]
    out = np.ones((M, len(mon_list)), dtype=np.int64)
    for j, vt in enumerate(mon_list):
        if not vt:
            continue
        col = pts[:, vt[0]].copy()
        for v in vt[1:]:
            col = (col * pts[:, v]) % p
        out[:, j] = col
    return out


class CompiledPolyMat:
    """Fast vectorized evaluator of a sparse polynomial matrix at a batch of points."""
    def __init__(self, nr: int, nc: int, entries: list, p: int = P_MOD):
        self.nr = nr
        self.nc = nc
        self.p = p
        # Collect unique monomials appearing in this matrix
        mon_map = {}
        mon_list = []
        triples = []
        for r, c, terms in entries:
            for coeff, vt in terms:
                mid = mon_map.get(vt)
                if mid is None:
                    mid = len(mon_list)
                    mon_map[vt] = mid
                    mon_list.append(vt)
                triples.append((r, c, mid, coeff))
        self.mon_list = mon_list
        self.num_mons = len(mon_list)
        # Dense (nr * nc, num_mons) matrix for single-BLAS evaluation
        self.C_mat = np.zeros((nr * nc, self.num_mons), dtype=np.int64)
        for r, c, mid, coeff in triples:
            self.C_mat[r * nc + c, mid] = (self.C_mat[r * nc + c, mid] + coeff) % p

    def eval_at(self, pts: np.ndarray) -> np.ndarray:
        """Return (M, nr, nc) array of M(pts[t])."""
        M = pts.shape[0]
        if self.num_mons == 0 or M == 0:
            return np.zeros((M, self.nr, self.nc), dtype=np.int64)
        E = eval_monomials(pts, self.mon_list, self.p)  # (M, num_mons)
        vals = mod_matmul(E, self.C_mat.T, self.p)      # (M, nr * nc)
        return vals.reshape(M, self.nr, self.nc)

    def eval_transpose_at(self, pts: np.ndarray) -> np.ndarray:
        """Return (M, nc, nr) array of M(pts[t])^T."""
        return self.eval_at(pts).transpose(0, 2, 1)


def eigenspace_decomp(inv_mats: list, dim: int, p: int = P_MOD):
    """Decompose F_p^dim under commuting involutions inv_mats -> dict chi -> basis (dim, d_chi)."""
    k = len(inv_mats)
    if dim == 0:
        return {chi: np.zeros((0, 0), dtype=np.int64) for chi in itertools.product((1, -1), repeat=k)}
    if k == 0:
        return {(): np.eye(dim, dtype=np.int64)}
    inv2 = (p + 1) // 2
    I_mat = np.eye(dim, dtype=np.int64)
    # Verify involutions and commutation
    for g in inv_mats:
        assert np.array_equal(mod_matmul(g, g, p), I_mat), "Matrix is not an involution!"
    for i in range(k):
        for j in range(i + 1, k):
            assert np.array_equal(mod_matmul(inv_mats[i], inv_mats[j], p),
                                  mod_matmul(inv_mats[j], inv_mats[i], p)), "Involutions do not commute!"
    decomp = {}
    tot = 0
    for chi in itertools.product((1, -1), repeat=k):
        P_proj = I_mat.copy()
        for g, sgn in zip(inv_mats, chi):
            fac = (I_mat + (g if sgn == 1 else (p - g) % p)) * inv2 % p
            P_proj = mod_matmul(P_proj, fac, p)
        _, pivs = flint_rref(P_proj, p)
        basis = P_proj[:, pivs] if pivs else np.zeros((dim, 0), dtype=np.int64)
        decomp[chi] = basis
        tot += basis.shape[1]
    assert tot == dim, f"Eigenspace dimensions sum to {tot} != {dim}"
    return decomp


def apply_group_to_pts(pts: np.ndarray, var_maps: list, p: int = P_MOD):
    """Given k commuting involution matrices (14, 14) acting on coordinates, return all 2^k orbit points."""
    k = len(var_maps)
    if k == 0:
        return pts.copy()
    orbit = [pts]
    for Gmat in var_maps:
        nxt = []
        for blk in orbit:
            nxt.append(blk)
            nxt.append(mod_matmul(blk, Gmat.T, p))
        orbit = nxt
    return np.vstack(orbit)


def run_hmf_evaluation(data_dir: str, pts_all: np.ndarray, var_maps: list,
                       p: int = P_MOD, batch_pts: int = 16, init_pts: int = 52):
    """Run certified exact point-evaluation cohomology for Hom_HMF(M, M(3)) = Ext^8_R(N, N(-9))."""
    t0 = time.time()
    # Load metadata: F_degs (8 ints), b_ranks (8 ints)
    with open(os.path.join(data_dir, "meta.txt")) as fh:
        F_degs = list(map(int, fh.readline().split()))
        b_ranks = list(map(int, fh.readline().split()))
    assert len(F_degs) == 8 and len(b_ranks) == 8
    print(f"[eval] Loaded meta: F_degs={F_degs}, Betti={b_ranks}")

    # Load I generators and verify all points lie on Z
    I_mons_nr, I_mons_nc, I_entries = load_sparse_poly_mat(os.path.join(data_dir, "d_1.txt"), p)
    I_eval = CompiledPolyMat(I_mons_nr, I_mons_nc, I_entries, p)
    assert not np.any(I_eval.eval_at(pts_all[:min(20, len(pts_all))])), "Points do NOT lie on Z!"

    # Load standard monomial bases SB[0..5]
    max_sb_deg = max(F_degs[1] + 3, F_degs[3], F_degs[5] - 3, F_degs[7] - 6)
    SB = {}
    for d in range(max_sb_deg + 1):
        sb_path = os.path.join(data_dir, f"sb_{d}.txt")
        SB[d] = load_monomial_basis(sb_path) if os.path.exists(sb_path) else []
    print(f"[eval] Standard monomial counts deg 0..{max_sb_deg}: {[len(SB[d]) for d in range(max_sb_deg+1)]}")

    # Certify orbit unisolvency on highest degrees of C^9 and C^8
    orbit_pts = apply_group_to_pts(pts_all, var_maps, p)
    deg_top_c9 = max(F_degs[1] + 3, F_degs[3], F_degs[5] - 3, F_degs[7] - 6)
    deg_top_c8 = max(3, F_degs[2], F_degs[4] - 3, F_degs[6] - 6)
    for d_chk in sorted({deg_top_c9, deg_top_c8, max(0, F_degs[3])}):
        if d_chk <= 0 or not SB[d_chk]:
            continue
        E_chk = eval_monomials(orbit_pts, SB[d_chk], p)
        rk_chk = flint_rank(E_chk, p)
        print(f"[eval] Unisolvency check deg {d_chk}: {len(orbit_pts)} orbit pts, rk={rk_chk}/{len(SB[d_chk])} ({time.time()-t0:.1f}s)")
        assert rk_chk == len(SB[d_chk]), f"Not unisolvent in deg {d_chk}! Increase number of points."

    # Certify smaller prefix of points is unisolvent on C^8 (for d^7 rank)
    n_pts_d7 = min(len(pts_all), max(init_pts, int(np.ceil(len(SB[deg_top_c8]) / max(1, 2 ** len(var_maps)))) * 2 + 60))
    orbit_d7 = apply_group_to_pts(pts_all[:n_pts_d7], var_maps, p)
    rk_d7_uni = flint_rank(eval_monomials(orbit_d7, SB[deg_top_c8], p), p)
    assert rk_d7_uni == len(SB[deg_top_c8]), "Prefix not unisolvent for C^8!"
    print(f"[eval] Prefix {n_pts_d7} pts ({len(orbit_d7)} orbit pts) certified unisolvent for C^8 deg {deg_top_c8}")

    # Load all differentials d_1..d_7 and homotopies s_{k,i}
    s_eval = {}
    for i in range(1, 8):
        nr, nc, ent = load_sparse_poly_mat(os.path.join(data_dir, f"d_{i}.txt"), p)
        s_eval[(0, i)] = CompiledPolyMat(nr, nc, ent, p)
    for k in range(1, 5):
        for i in range(0, 8):
            fn = os.path.join(data_dir, f"s_{k}_{i}.txt")
            if os.path.exists(fn):
                nr, nc, ent = load_sparse_poly_mat(fn, p)
                s_eval[(k, i)] = CompiledPolyMat(nr, nc, ent, p)
    print(f"[eval] Compiled {len(s_eval)} polynomial matrices ({time.time()-t0:.1f}s)")

    # Group decompositions for F_0..F_7 (via rho_p(g)^T) and N_d (via A_d(g) = E_d^{-1} E_d^{(g)})
    k_gen = len(var_maps)
    chars = list(itertools.product((1, -1), repeat=k_gen))
    U_decomp = {}  # p_idx -> {chi: basis (b_p, dim)}
    for p_idx in range(8):
        if k_gen == 0:
            U_decomp[p_idx] = {(): np.eye(b_ranks[p_idx], dtype=np.int64)}
        else:
            rhos_T = [load_const_mat(os.path.join(data_dir, f"rho_{g}_{p_idx}.txt"), p).T
                      for g in range(k_gen)]
            U_decomp[p_idx] = eigenspace_decomp(rhos_T, b_ranks[p_idx], p)

    # Needed N_d degrees for C^7 and C^8
    c7_degs = {1: F_degs[1], 3: F_degs[3] - 3, 5: F_degs[5] - 6, 7: F_degs[7] - 9}
    c8_degs = {0: 3, 2: F_degs[2], 4: F_degs[4] - 3, 6: F_degs[6] - 6}
    needed_N_degs = sorted({d for d in list(c7_degs.values()) + list(c8_degs.values()) if d >= 0})

    N_decomp = {}  # d -> {chi: basis (dim N_d, d_chi)}
    for d in needed_N_degs:
        dim_nd = len(SB[d])
        if k_gen == 0 or d == 0:
            triv_inv = [np.eye(dim_nd, dtype=np.int64) for _ in range(k_gen)]
            N_decomp[d] = eigenspace_decomp(triv_inv, dim_nd, p)
        else:
            E_orb = eval_monomials(orbit_pts, SB[d], p)
            _, piv_pts = flint_rref(E_orb.T, p)
            assert len(piv_pts) == dim_nd
            Q_pts = orbit_pts[piv_pts]
            E_sq_inv = flint_inv(E_orb[piv_pts, :], p)
            A_mats = []
            for Gmat in var_maps:
                Qg = mod_matmul(Q_pts, Gmat.T, p)
                Eg = eval_monomials(Qg, SB[d], p)
                A_mats.append(mod_matmul(E_sq_inv, Eg, p))
            N_decomp[d] = eigenspace_decomp(A_mats, dim_nd, p)
    print(f"[eval] Computed G-isotypic decompositions for {len(chars)} characters ({time.time()-t0:.1f}s)")

    # Helper: pre-evaluate N_decomp[d][beta] at a point batch
    def eval_N_decomp(pts_batch):
        out = {}
        for d in needed_N_degs:
            E = eval_monomials(pts_batch, SB[d], p)  # (B, dim N_d)
            out[d] = {beta: mod_matmul(E, N_decomp[d][beta], p) for beta in chars}
        return out

    def mul_chi(a, b):
        return tuple(x * y for x, y in zip(a, b))

    # Build tensor basis descriptor for a summand (p_idx, deg) at character chi
    def summand_pairs(p_idx, deg, chi):
        if deg < 0:
            return [], 0
        pairs = []
        tot = 0
        for alpha in chars:
            beta = mul_chi(chi, alpha)  # since alpha^2 = 1
            du = U_decomp[p_idx][alpha].shape[1]
            dn = N_decomp[deg][beta].shape[1]
            if du > 0 and dn > 0:
                pairs.append((alpha, beta, du, dn))
                tot += du * dn
        return pairs, tot

    # Evaluate block M^T acting on summand (p_src, deg_src) at pts_batch, given M_T_eval (B, b_dst, b_src)
    def eval_block_on_summand(M_T_eval, p_src, pairs, N_eval_d):
        B, b_dst, _ = M_T_eval.shape
        blocks = []
        for alpha, beta, du, dn in pairs:
            U_a = U_decomp[p_src][alpha]  # (b_src, du)
            # (B, b_dst, b_src) @ (b_src, du) -> (B, b_dst, du)
            MU = mod_matmul(M_T_eval.reshape(B * b_dst, -1), U_a, p).reshape(B, b_dst, du)
            H = N_eval_d[beta]            # (B, dn)
            # Outer product along (du, dn) for each point & row
            blk = (MU[:, :, :, None] * H[:, None, None, :]) % p
            blocks.append(blk.reshape(B * b_dst, du * dn))
        return np.hstack(blocks) if blocks else np.zeros((B * b_dst, 0), dtype=np.int64)

    # Pre-evaluate all s_eval^T on the d^7 prefix once (small!)
    pts_d7 = pts_all[:n_pts_d7]
    N_eval_d7 = eval_N_decomp(pts_d7)
    sT_d7 = {key: cm.eval_transpose_at(pts_d7) for key, cm in s_eval.items()}
    assert not np.any(sT_d7[(0, 1)]), "s_{0,1}^T nonzero on Z!"

    # Loop over characters chi
    tot_H8 = tot_scalar = tot_nonscalar = 0
    per_char = {}
    for chi_idx, chi in enumerate(chars):
        tc = time.time()
        # Summand descriptors for C^7_chi and C^8_chi
        p_X = {}
        d_X = {}
        for idx_p in (1, 3, 5, 7):
            p_X[idx_p], d_X[idx_p] = summand_pairs(idx_p, c7_degs[idx_p], chi)
        p_V = {}
        d_V = {}
        for idx_p in (0, 2, 4, 6):
            p_V[idx_p], d_V[idx_p] = summand_pairs(idx_p, c8_degs[idx_p], chi)

        dim_c7 = sum(d_X.values())
        dim_v0 = d_V[0]
        dim_v246 = d_V[2] + d_V[4] + d_V[6]

        # 1. Evaluate d^7_chi on pts_d7 (split into V0 and V2+V4+V6)
        def build_d7_target(specs, b_dst):
            cols = []
            for idx_p, key in specs:
                if d_X[idx_p] == 0:
                    continue
                if key in sT_d7:
                    cols.append(eval_block_on_summand(sT_d7[key], idx_p, p_X[idx_p], N_eval_d7[c7_degs[idx_p]]))
                else:
                    cols.append(np.zeros((n_pts_d7 * b_dst, d_X[idx_p]), dtype=np.int64))
            return np.hstack(cols) if cols else np.zeros((n_pts_d7 * b_dst, 0), dtype=np.int64)

        D7_V0 = build_d7_target([(1, (1, 0)), (3, (2, 0)), (5, (3, 0)), (7, (4, 0))], b_ranks[0])
        D7_V2 = build_d7_target([(1, (0, 2)), (3, (1, 2)), (5, (2, 2)), (7, (3, 2))], b_ranks[2])
        D7_V4 = build_d7_target([(1, None),   (3, (0, 4)), (5, (1, 4)), (7, (2, 4))], b_ranks[4])
        D7_V6 = build_d7_target([(1, None),   (3, None),   (5, (0, 6)), (7, (1, 6))], b_ranks[6])
        D7_high = np.vstack([D7_V2, D7_V4, D7_V6])

        K_high = flint_nullspace(D7_high, p)
        rk_d7_high = dim_c7 - K_high.shape[1]
        rk_d7_0 = flint_rank(mod_matmul(D7_V0, K_high, p), p) if K_high.shape[1] > 0 else 0
        rk_d7 = rk_d7_high + rk_d7_0
        dim_scalar_chi = dim_v0 - rk_d7_0

        # Quick consistency check: d^8(d^7(C^7_chi)) == 0 at first 3 points
        if dim_c7 > 0:
            B3 = min(3, n_pts_d7)
            for b_dst, terms in [
                (b_ranks[1], [(D7_V2, b_ranks[2], (1, 1)), (D7_V4, b_ranks[4], (2, 1)), (D7_V6, b_ranks[6], (3, 1))]),
                (b_ranks[3], [(D7_V2, b_ranks[2], (0, 3)), (D7_V4, b_ranks[4], (1, 3)), (D7_V6, b_ranks[6], (2, 3))]),
                (b_ranks[5], [(D7_V4, b_ranks[4], (0, 5)), (D7_V6, b_ranks[6], (1, 5))]),
                (b_ranks[7], [(D7_V6, b_ranks[6], (0, 7))]),
            ]:
                acc = np.zeros((B3, b_dst, dim_c7), dtype=np.int64)
                for D_blk, b_in, key in terms:
                    if key not in sT_d7:
                        continue
                    v_pts = D_blk[:B3 * b_in, :].reshape(B3, b_in, dim_c7)
                    M_pts = sT_d7[key][:B3]  # (B3, b_dst, b_in)
                    for t in range(B3):
                        acc[t] = (acc[t] + mod_matmul(M_pts[t], v_pts[t], p)) % p
                assert not np.any(acc), f"d^8 o d^7 != 0 for chi={chi}!"

        # 2. Exact ker(d^8_chi) on V2+V4+V6 via batched shrinking nullspace over ALL pts_all
        N_cur = np.eye(dim_v246, dtype=np.int64)
        idx = 0
        n_tot_pts = len(pts_all)
        while idx < n_tot_pts and N_cur.shape[1] > 0:
            # Use larger point batches once nullity has shrunk
            cur_b = batch_pts if N_cur.shape[1] > 1200 else min(45, n_tot_pts - idx)
            pts_b = pts_all[idx:idx + cur_b]
            idx += len(pts_b)
            B_sz = len(pts_b)
            N_ev = eval_N_decomp(pts_b)
            sT_b = {key: s_eval[key].eval_transpose_at(pts_b)
                    for key in ((1,1),(2,1),(3,1),(0,3),(1,3),(2,3),(0,5),(1,5),(0,7)) if key in s_eval}

            rows_b = []
            for b_dst, specs in [
                (b_ranks[1], [(2, (1, 1)), (4, (2, 1)), (6, (3, 1))]),
                (b_ranks[3], [(2, (0, 3)), (4, (1, 3)), (6, (2, 3))]),
                (b_ranks[5], [(2, None),   (4, (0, 5)), (6, (1, 5))]),
                (b_ranks[7], [(2, None),   (4, None),   (6, (0, 7))]),
            ]:
                # Skip identically zero rows (e.g., s_{0,7}^T == 0 on Z)
                if all(key is None or key not in sT_b or not np.any(sT_b[key]) for _, key in specs):
                    continue
                cols = []
                for idx_p, key in specs:
                    if d_V[idx_p] == 0:
                        continue
                    if key is not None and key in sT_b:
                        cols.append(eval_block_on_summand(sT_b[key], idx_p, p_V[idx_p], N_ev[c8_degs[idx_p]]))
                    else:
                        cols.append(np.zeros((B_sz * b_dst, d_V[idx_p]), dtype=np.int64))
                rows_b.append(np.hstack(cols))
            if not rows_b:
                continue
            M_batch = np.vstack(rows_b)
            MN = mod_matmul(M_batch, N_cur, p)
            del M_batch
            K_step = flint_nullspace(MN, p)
            del MN
            if K_step.shape[1] < N_cur.shape[1]:
                N_cur = mod_matmul(N_cur, K_step, p)
            del K_step

        dim_ker_d8_high = N_cur.shape[1]
        dim_nonscalar_chi = dim_ker_d8_high - rk_d7_high
        assert dim_nonscalar_chi >= 0, f"Negative nonscalar dim {dim_nonscalar_chi} at chi={chi}!"
        dim_H8_chi = dim_scalar_chi + dim_nonscalar_chi
        per_char[chi] = dict(dim_c7=dim_c7, dim_v0=dim_v0, dim_v246=dim_v246,
                             dim_ker_d8_high=dim_ker_d8_high, rk_d7_high=rk_d7_high,
                             dim_scalar=dim_scalar_chi, dim_nonscalar=dim_nonscalar_chi,
                             dim_H8=dim_H8_chi)
        tot_H8 += dim_H8_chi
        tot_scalar += dim_scalar_chi
        tot_nonscalar += dim_nonscalar_chi
        print(f"  [{chi_idx+1}/{len(chars)}] chi={chi}: C7={dim_c7}, V0={dim_v0}, V246={dim_v246} | "
              f"ker_high={dim_ker_d8_high}, rk7_high={rk_d7_high} => "
              f"scalar={dim_scalar_chi}, nonscalar={dim_nonscalar_chi}, H8={dim_H8_chi} ({time.time()-tc:.1f}s)")
        del N_cur, D7_high, D7_V0, D7_V2, D7_V4, D7_V6, K_high
        gc.collect()

    return dict(dim_H8=tot_H8, dim_scalar=tot_scalar, dim_nonscalar=tot_nonscalar,
                per_char=per_char, elapsed=time.time() - t0)
