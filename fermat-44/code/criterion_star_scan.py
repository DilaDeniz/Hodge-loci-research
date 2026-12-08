import math
import time
from collections import Counter, defaultdict, deque
from fractions import Fraction
from itertools import combinations

T_START = time.time()
TIME_BUDGET = 400.0  # safe guard well under 480s (8 min)

# ==============================================================================
# 1. FAST EXACT FERMAT ARITHMETIC & PACKED G-ANCHORED ENUMERATOR
# ==============================================================================
_U_ALL, _U_HALF, _PACK_FULL, _PACK_60 = {}, {}, {}, {}


def is_prime(n):
    if n < 2:
        return False
    if n < 4:
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    i = 5
    while i * i <= n:
        if n % i == 0 or n % (i + 2) == 0:
            return False
        i += 6
    return True


def units_all(d):
    if d not in _U_ALL:
        _U_ALL[d] = [t for t in range(1, d) if math.gcd(t, d) == 1]
    return _U_ALL[d]


def units_half(d):
    if d not in _U_HALF:
        _U_HALF[d] = [t for t in range(1, d) if 2 * t < d and math.gcd(t, d) == 1]
    return _U_HALF[d]


def get_packs(d):
    if d not in _PACK_FULL:
        U = units_half(d)
        U6 = U[:6]
        pf = [0] * d
        p6 = [0] * d
        for x in range(1, d):
            vf = 0
            for i, t in enumerate(U):
                vf += ((t * x) % d) << (10 * i)
            pf[x] = vf
            v6 = 0
            for i, t in enumerate(U6):
                v6 += ((t * x) % d) << (10 * i)
            p6[x] = v6
        _PACK_FULL[d] = (pf, len(U))
        _PACK_60[d] = (p6, len(U6))
    return _PACK_FULL[d], _PACK_60[d]


def target_pack(d, L, k_units):
    s = (L // 2) * d
    res = 0
    for i in range(k_units):
        res += s << (10 * i)
    return res


def is_hodge_fast(tup, d):
    L = len(tup)
    (pf, nu), _ = get_packs(d)
    tot = 0
    for x in tup:
        if x <= 0 or x >= d:
            return False
        tot += pf[x]
    return tot == target_pack(d, L, nu)


def has_pair(tup, d):
    c = Counter(tup)
    for x, cnt in c.items():
        y = d - x
        if (y == x and cnt >= 2) or (y != x and y in c):
            return True
    return False


def is_primitive(tup, d):
    g = d
    for x in tup:
        g = math.gcd(g, x)
        if g == 1:
            return True
    return g == 1


def canonical_orbit(tup, d):
    U = units_all(d)
    best = None
    for t in U:
        cand = tuple(sorted((t * x) % d for x in tup))
        if best is None or cand < best:
            best = cand
    return best


def build_pairfree_B2_by_pair(d):
    """Build index of all PAIR-FREE tuples in B_d^2 by unordered pairs (non-trivial ## steps)."""
    (pf, nu), _ = get_packs(d)
    targ = target_pack(d, 4, nu)
    by_k = defaultdict(list)
    for a in range(1, d):
        pa = pf[a]
        for b in range(a, d):
            if a + b != d:
                by_k[pa + pf[b]].append((a, b))
    b2_set = set()
    for vA, lstA in by_k.items():
        lstB = by_k.get(targ - vA)
        if not lstB:
            continue
        for A in lstA:
            a1 = A[1]
            for B in reversed(lstB):
                if B[0] < a1:
                    break
                if (d - A[0]) not in B and (d - a1) not in B:
                    b2_set.add(A + B)
    by_pair = defaultdict(list)
    for g in b2_set:
        for i in range(4):
            for j in range(i + 1, 4):
                by_pair[(g[i], g[j])].append(g)
    return by_pair, b2_set


def enumerate_prim_pairfree_orbits(d, L):
    """Exact g-anchored meet-in-the-middle enumerator for PRIMITIVE pair-free orbits in B_d^{L-2}."""
    if is_prime(d) or d <= 4:
        return []
    assert L in (6, 8, 10)
    half = L // 2
    (pf, nu), (p6, n6) = get_packs(d)
    targ_f = target_pack(d, L, nu)
    targ_6 = target_pack(d, L, n6)
    sum_lo = (half * d) // 2
    sum_hi = (half * d + 1) // 2

    divs = [g for g in range(1, d) if d % g == 0 and 2 * g < d]
    gcds = [math.gcd(x, d) for x in range(d)]

    left_6 = defaultdict(list)
    if half == 3:
        for g in divs:
            dg = d - g
            pg = p6[g]
            vals = [x for x in range(g, d) if gcds[x] >= g and x != dg]
            nv = len(vals)
            for i in range(nv):
                a1 = vals[i]
                if g + 2 * a1 > sum_lo:
                    break
                p01 = pg + p6[a1]
                da1 = d - a1
                for j in range(i, nv):
                    a2 = vals[j]
                    if g + a1 + a2 > sum_lo:
                        break
                    if a2 == da1:
                        continue
                    left_6[p01 + p6[a2]].append((g, a1, a2))
        orbits = set()
        for a in range(1, d - 1):
            da = d - a
            pa = p6[a]
            for b in range(a, d - 1):
                if b == da:
                    continue
                db = d - b
                pab = pa + p6[b]
                c_start = max(b, sum_hi - a - b)
                for c in range(c_start, d - 1):
                    if c == da or c == db:
                        continue
                    lstA = left_6.get(targ_6 - pab - p6[c])
                    if not lstA:
                        continue
                    B = (a, b, c)
                    pfB = pf[a] + pf[b] + pf[c]
                    for A in lstA:
                        if A[2] <= a and (d - A[0]) not in B and (d - A[1]) not in B and (d - A[2]) not in B:
                            if pf[A[0]] + pf[A[1]] + pf[A[2]] + pfB == targ_f:
                                T = A + B
                                if is_primitive(T, d):
                                    orbits.add(canonical_orbit(T, d))
        return sorted(orbits)

    elif half == 4:
        for g in divs:
            dg = d - g
            pg = p6[g]
            vals = [x for x in range(g, d) if gcds[x] >= g and x != dg]
            nv = len(vals)
            for i in range(nv):
                a1 = vals[i]
                if g + 3 * a1 > sum_lo:
                    break
                p01 = pg + p6[a1]
                da1 = d - a1
                for j in range(i, nv):
                    a2 = vals[j]
                    if g + a1 + 2 * a2 > sum_lo:
                        break
                    if a2 == da1:
                        continue
                    p012 = p01 + p6[a2]
                    da2 = d - a2
                    for k in range(j, nv):
                        a3 = vals[k]
                        if g + a1 + a2 + a3 > sum_lo:
                            break
                        if a3 == da1 or a3 == da2:
                            continue
                        left_6[p012 + p6[a3]].append((g, a1, a2, a3))
        orbits = set()
        left_get = left_6.get
        for a in range(1, d - 1):
            da = d - a
            pa = p6[a]
            for b in range(a, d - 1):
                if b == da:
                    continue
                db = d - b
                pab = pa + p6[b]
                for c in range(b, d - 1):
                    if c == da or c == db:
                        continue
                    dc = d - c
                    pabc = pab + p6[c]
                    e_start = max(c, sum_hi - a - b - c)
                    rem_base = targ_6 - pabc
                    for e in range(e_start, d - 1):
                        if e == da or e == db or e == dc:
                            continue
                        lstA = left_get(rem_base - p6[e])
                        if lstA is None:
                            continue
                        B = (a, b, c, e)
                        pfB = pf[a] + pf[b] + pf[c] + pf[e]
                        for A in lstA:
                            if A[3] <= a and (d - A[0]) not in B and (d - A[1]) not in B and (d - A[2]) not in B and (d - A[3]) not in B:
                                if pf[A[0]] + pf[A[1]] + pf[A[2]] + pf[A[3]] + pfB == targ_f:
                                    T = A + B
                                    if is_primitive(T, d):
                                        orbits.add(canonical_orbit(T, d))
        return sorted(orbits)

    else:  # half == 5 (eightfolds, d <= 60)
        for g in divs:
            dg = d - g
            pg = p6[g]
            vals = [x for x in range(g, d) if gcds[x] >= g and x != dg]
            nv = len(vals)
            for i in range(nv):
                a1 = vals[i]
                if g + 4 * a1 > sum_lo:
                    break
                p01 = pg + p6[a1]
                da1 = d - a1
                for j in range(i, nv):
                    a2 = vals[j]
                    if g + a1 + 3 * a2 > sum_lo:
                        break
                    if a2 == da1:
                        continue
                    p012 = p01 + p6[a2]
                    da2 = d - a2
                    for k in range(j, nv):
                        a3 = vals[k]
                        if g + a1 + a2 + 2 * a3 > sum_lo:
                            break
                        if a3 == da1 or a3 == da2:
                            continue
                        p0123 = p012 + p6[a3]
                        da3 = d - a3
                        for l_i in range(k, nv):
                            a4 = vals[l_i]
                            if g + a1 + a2 + a3 + a4 > sum_lo:
                                break
                            if a4 == da1 or a4 == da2 or a4 == da3:
                                continue
                            left_6[p0123 + p6[a4]].append((g, a1, a2, a3, a4))
        orbits = set()
        left_get = left_6.get
        for a in range(1, d - 1):
            da = d - a
            pa = p6[a]
            for b in range(a, d - 1):
                if b == da:
                    continue
                db = d - b
                pab = pa + p6[b]
                for c in range(b, d - 1):
                    if c == da or c == db:
                        continue
                    dc = d - c
                    pabc = pab + p6[c]
                    for e in range(c, d - 1):
                        if e == da or e == db or e == dc:
                            continue
                        de = d - e
                        pabce = pabc + p6[e]
                        f_start = max(e, sum_hi - a - b - c - e)
                        rem_base = targ_6 - pabce
                        for f in range(f_start, d - 1):
                            if f == da or f == db or f == dc or f == de:
                                continue
                            lstA = left_get(rem_base - p6[f])
                            if lstA is None:
                                continue
                            B = (a, b, c, e, f)
                            pfB = pf[a] + pf[b] + pf[c] + pf[e] + pf[f]
                            for A in lstA:
                                if A[4] <= a and all((d - x) not in B for x in A):
                                    if sum(pf[x] for x in A) + pfB == targ_f:
                                        T = A + B
                                        if is_primitive(T, d):
                                            orbits.add(canonical_orbit(T, d))
        return sorted(orbits)


# ==============================================================================
# 2. STANDARD INDUCTIVE CHECKS + DOUBLE-# CLOSURE
# ==============================================================================
def newton_Sr_orbits(d, r):
    if d % r != 0:
        return set()
    m = d // r
    out = set()
    for a in range(1, m):
        if math.gcd(a, m) != 1:
            continue
        tup = tuple(sorted([(a + j * m) % d for j in range(r)] + [(-r * a) % d]))
        if 0 not in tup and not has_pair(tup, d) and is_primitive(tup, d):
            assert is_hodge_fast(tup, d)
            out.add(canonical_orbit(tup, d))
    return out


def passes_ABC4(tup, d):
    (pf, nu), _ = get_packs(d)
    tB2 = target_pack(d, 4, nu)
    tB4 = target_pack(d, 6, nu)
    # Level A and B
    for S in combinations(range(6), 3):
        if 0 not in S:
            continue
        x0, x1, x2 = tup[S[0]], tup[S[1]], tup[S[2]]
        c = (-x0 - x1 - x2) % d
        if c == 0:
            return "A"
        if pf[x0] + pf[x1] + pf[x2] + pf[c] == tB2:
            return "B"
    # Level C
    idx = (0, 1, 2, 3, 4, 5)
    for p1 in combinations(idx, 2):
        rem1 = [i for i in idx if i not in p1]
        for p2 in combinations(rem1, 2):
            if p2[0] < p1[0]:
                continue
            x0, x1 = tup[p1[0]], tup[p1[1]]
            x3, x4 = tup[p2[0]], tup[p2[1]]
            e1, e2 = (-x0 - x1) % d, (-x3 - x4) % d
            if e1 == 0 or e2 == 0:
                continue
            if pf[x0] + pf[x1] + pf[e1] + pf[x3] + pf[x4] + pf[e2] != tB4:
                continue
            rem2 = [i for i in rem1 if i not in p2]
            for a2_i in rem2:
                if (-x0 - x1 - tup[a2_i]) % d != 0:
                    return "C"
    return None


def passes_AB6(tup, d, open4_set):
    (pf, nu), _ = get_packs(d)
    tB2 = target_pack(d, 4, nu)
    # A6: B2 * B2
    for S in combinations(range(8), 4):
        if 0 not in S:
            continue
        if pf[tup[S[0]]] + pf[tup[S[1]]] + pf[tup[S[2]]] + pf[tup[S[3]]] == tB2:
            return "A6"
    # B6: B2 # B4 (certified iff B4 factor is not in open4_set)
    for S in combinations(range(8), 3):
        x0, x1, x2 = tup[S[0]], tup[S[1]], tup[S[2]]
        c = (-x0 - x1 - x2) % d
        if c == 0:
            continue
        if pf[x0] + pf[x1] + pf[x2] + pf[c] == tB2:
            if not open4_set:
                return "B6"
            T = tuple(tup[i] for i in range(8) if i not in S) + (d - c,)
            if has_pair(T, d) or not is_primitive(T, d) or canonical_orbit(T, d) not in open4_set:
                return "B6"
    return None


def passes_AB8(tup, d, open4_set, open6_set):
    (pf, nu), _ = get_packs(d)
    tB2 = target_pack(d, 4, nu)
    tB4 = target_pack(d, 6, nu)
    # A8: B2 * B4
    for S in combinations(range(10), 4):
        if pf[tup[S[0]]] + pf[tup[S[1]]] + pf[tup[S[2]]] + pf[tup[S[3]]] == tB2:
            if not open4_set:
                return "A8"
            T = tuple(tup[i] for i in range(10) if i not in S)
            if has_pair(T, d) or not is_primitive(T, d) or canonical_orbit(T, d) not in open4_set:
                return "A8"
    # B8a: B2 # B6
    for S in combinations(range(10), 3):
        x0, x1, x2 = tup[S[0]], tup[S[1]], tup[S[2]]
        c = (-x0 - x1 - x2) % d
        if c == 0:
            continue
        if pf[x0] + pf[x1] + pf[x2] + pf[c] == tB2:
            if not open6_set:
                return "B8a"
            T = tuple(tup[i] for i in range(10) if i not in S) + (d - c,)
            if has_pair(T, d) or not is_primitive(T, d) or canonical_orbit(T, d) not in open6_set:
                return "B8a"
    # B8b: B4 # B4
    for S in combinations(range(10), 5):
        if 0 not in S:
            continue
        xs = [tup[i] for i in S]
        c = (-sum(xs)) % d
        if c == 0:
            continue
        if sum(pf[x] for x in xs) + pf[c] == tB4:
            if not open4_set:
                return "B8b"
            T1 = tuple(xs) + (c,)
            T2 = tuple(tup[i] for i in range(10) if i not in S) + (d - c,)
            ok1 = has_pair(T1, d) or not is_primitive(T1, d) or canonical_orbit(T1, d) not in open4_set
            ok2 = has_pair(T2, d) or not is_primitive(T2, d) or canonical_orbit(T2, d) not in open4_set
            if ok1 and ok2:
                return "B8b"
    return None


def double_hash_components(open_orbs, d, b2_by_pair, lower_dim_proved, open_by_div):
    """Partition open_orbs into ##-components; mark any component reaching a known-algebraic target."""
    open_set = set(open_orbs)
    adj = defaultdict(set)
    proved_seed = {}

    for o in open_orbs:
        L = len(o)
        seen_p = set()
        for i in range(L):
            for j in range(i + 1, L):
                cu, cv = o[i], o[j]
                pk = (cu, cv) if cu <= cv else (cv, cu)
                if pk in seen_p:
                    continue
                seen_p.add(pk)
                ncu, ncv = d - cu, d - cv
                lk = (ncu, ncv) if ncu <= ncv else (ncv, ncu)
                for gam in b2_by_pair.get(lk, ()):
                    c_src = Counter(o)
                    c_src[cu] -= 1
                    c_src[cv] -= 1
                    c_gam = Counter(gam)
                    c_gam[ncu] -= 1
                    c_gam[ncv] -= 1
                    dst = tuple(sorted((c_src + c_gam).elements()))
                    if has_pair(dst, d):
                        if lower_dim_proved and o not in proved_seed:
                            proved_seed[o] = ("PAIR", dst)
                        continue
                    if not is_primitive(dst, d):
                        g = math.gcd(d, *dst)
                        red = canonical_orbit(tuple(x // g for x in dst), d // g)
                        if red not in open_by_div.get(d // g, set()) and o not in proved_seed:
                            proved_seed[o] = (f"IMPRIM(d'={d//g})", dst)
                        continue
                    dst_orb = canonical_orbit(dst, d)
                    if dst_orb in open_set:
                        if dst_orb != o:
                            adj[o].add(dst_orb)
                            adj[dst_orb].add(o)
                    else:
                        if o not in proved_seed:
                            proved_seed[o] = ("KNOWN_INDUCTIVE", dst_orb)

    visited = set()
    proved_comps = []
    open_comps = []
    for o in open_orbs:
        if o in visited:
            continue
        comp = []
        q = deque([o])
        visited.add(o)
        hit = None
        while q:
            u = q.popleft()
            comp.append(u)
            if u in proved_seed and hit is None:
                hit = (u, proved_seed[u])
            for v in adj[u]:
                if v not in visited:
                    visited.add(v)
                    q.append(v)
        comp.sort()
        if hit is not None:
            proved_comps.append((comp, hit))
        else:
            open_comps.append(comp)
    return proved_comps, open_comps


# ==============================================================================
# 3. EXACT COMBINATORIAL CONDITION (*) PROVER FOR Y_eta (THEOREM A)
# ==============================================================================
_STAR_CACHE = {}


def rref_frac(rows, ncols):
    """Exact RREF over Q (Fraction). Returns (rref_rows, pivot_cols)."""
    M = [[Fraction(x) for x in r] for r in rows]
    m = len(M)
    piv_cols = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, m):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        if pv != 1:
            M[r] = [x / pv for x in M[r]]
        for i in range(m):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [M[i][j] - f * M[r][j] for j in range(ncols)]
        piv_cols.append(c)
        r += 1
        if r == m:
            break
    return M[:r], piv_cols


def nullspace_frac(rows, ncols):
    """Exact nullspace basis of matrix over Q."""
    R, piv_cols = rref_frac(rows, ncols)
    piv_set = set(piv_cols)
    free_cols = [c for c in range(ncols) if c not in piv_set]
    basis = []
    for fc in free_cols:
        vec = [Fraction(0)] * ncols
        vec[fc] = Fraction(1)
        for row_idx, pc in enumerate(piv_cols):
            vec[pc] = -R[row_idx][fc]
        basis.append(vec)
    return basis


def verify_dominant_curve_exact(k, m_list, S_list):
    """Exact Q-verification of (D1) rank(ev_2)==4 and (D2) chart non-vanishing on V(k; M)."""
    pts = [0, 1, None, 3]
    M_cnt = len(m_list)
    assert M_cnt <= 4
    deg1 = k + 1
    ncols = 5 * deg1
    rows = []
    # sum_i w_i(t) == 0
    for j in range(deg1):
        row = [0] * ncols
        for i in range(5):
            row[i * deg1 + j] = 1
        rows.append(row)
    # Precompute binomials
    comb = [[math.comb(j, r) for r in range(deg1)] for j in range(deg1)]
    for s in range(M_cnt):
        ts = pts[s]
        ms = m_list[s]
        for i in range(5):
            ord_req = ms[i]
            if ord_req == 0:
                continue
            base = i * deg1
            if ts == 0:
                for r in range(ord_req):
                    row = [0] * ncols
                    row[base + r] = 1
                    rows.append(row)
            elif ts is None:
                for r in range(ord_req):
                    row = [0] * ncols
                    row[base + (k - r)] = 1
                    rows.append(row)
            else:
                for r in range(ord_req):
                    row = [0] * ncols
                    for j in range(r, deg1):
                        row[base + j] = comb[j][r] * (ts ** (j - r))
                    rows.append(row)
    basis = nullspace_frac(rows, ncols)
    if len(basis) < 4:
        return False
    # (D1): evaluate (w0(2), w1(2), w2(2), w3(2)) on basis
    ev_rows = []
    for b in basis:
        ev_rows.append([sum(b[i * deg1 + j] * (2 ** j) for j in range(deg1)) for i in range(4)])
    _, pivs = rref_frac(ev_rows, 4)
    if len(pivs) < 4:
        return False
    # (D2): at each t_s, some i_s not in S_s with m[s][i_s]==0 has w_{i_s}(t_s) != 0 on basis
    for s in range(M_cnt):
        ts = pts[s]
        ms = m_list[s]
        Ss = set(S_list[s])
        ok_s = False
        for i in range(5):
            if i in Ss or ms[i] > 0:
                continue
            base = i * deg1
            for b in basis:
                if ts == 0:
                    val = b[base]
                elif ts is None:
                    val = b[base + k]
                else:
                    val = sum(b[base + j] * (ts ** j) for j in range(deg1))
                if val != 0:
                    ok_s = True
                    break
            if ok_s:
                break
        if not ok_s:
            return False
    return True


def pg_3fold(eta, d):
    cnt = 0
    for k in range(1, d):
        s = 0
        ok = True
        for x in eta:
            y = (k * x) % d
            if y == 0:
                ok = False
                break
            s += y
        if ok and s == d:
            cnt += 1
    return cnt


def positive_gain_rays(eta, d):
    """Enumerate primitive edge & vertex valuations with strictly positive orbifold gain Delta > 0."""
    r = [d // math.gcd(d, x) for x in eta]
    edge_rays = []
    vert_rays = []
    # Edge rays
    for i in range(5):
        for j in range(i + 1, 5):
            # Exact O(r_i) scan for r_v == 1 (d | vi*eta_i + vj*eta_j)
            ei, ej = eta[i], eta[j]
            g_j = math.gcd(ej, d)
            d_j = d // g_j
            inv_ej = pow(ej // g_j, -1, d_j)
            seen_e = set()
            for vi in range(1, min(r[i], 40)):
                rhs = (-vi * ei) % d
                if rhs % g_j == 0:
                    vj0 = ((rhs // g_j) * inv_ej) % d_j
                    if vj0 == 0:
                        vj0 = d_j
                    vj = vj0
                    while vj < r[j]:
                        if Fraction(vi, r[i]) + Fraction(vj, r[j]) >= 1:
                            break
                        if math.gcd(vi, vj) == 1:
                            delta = Fraction(1, 1) - Fraction(vi, r[i]) - Fraction(vj, r[j])
                            if delta > 0 and (vi, vj) not in seen_e:
                                seen_e.add((vi, vj))
                                edge_rays.append(((i, j), (vi, vj), 1, delta))
                        vj += d_j
            # Also small vi, vj <= 8 for r_v > 1
            for vi in range(1, min(r[i], 9)):
                for vj in range(1, min(r[j], 9)):
                    if (vi, vj) in seen_e or math.gcd(vi, vj) != 1:
                        continue
                    rv = d // math.gcd(d, vi * ei + vj * ej)
                    if rv > 1:
                        delta = Fraction(1, rv) - Fraction(vi, r[i]) - Fraction(vj, r[j])
                        if delta > 0:
                            seen_e.add((vi, vj))
                            edge_rays.append(((i, j), (vi, vj), rv, delta))
    # Vertex rays (r_v == 1 with vi, vj <= 8 and arbitrary vk < r_k, plus small rv > 1)
    for i in range(5):
        for j in range(i + 1, 5):
            for k in range(j + 1, 5):
                ei, ej, ek = eta[i], eta[j], eta[k]
                g_k = math.gcd(ek, d)
                d_k = d // g_k
                inv_ek = pow(ek // g_k, -1, d_k)
                seen_v = set()
                for vi in range(1, min(r[i], 9)):
                    for vj in range(1, min(r[j], 9)):
                        s_ij = Fraction(vi, r[i]) + Fraction(vj, r[j])
                        if s_ij >= 1:
                            continue
                        rhs = (-vi * ei - vj * ej) % d
                        if rhs % g_k == 0:
                            vk0 = ((rhs // g_k) * inv_ek) % d_k
                            if vk0 == 0:
                                vk0 = d_k
                            vk = vk0
                            while vk < r[k]:
                                if s_ij + Fraction(vk, r[k]) >= 1:
                                    break
                                if math.gcd(math.gcd(vi, vj), vk) == 1:
                                    delta = Fraction(1, 1) - s_ij - Fraction(vk, r[k])
                                    if delta > 0 and (vi, vj, vk) not in seen_v:
                                        seen_v.add((vi, vj, vk))
                                        vert_rays.append(((i, j, k), (vi, vj, vk), 1, delta))
                                vk += d_k
                        for vk in range(1, min(r[k], 5)):
                            if (vi, vj, vk) in seen_v or math.gcd(math.gcd(vi, vj), vk) != 1:
                                continue
                            rv = d // math.gcd(d, vi * ei + vj * ej + vk * ek)
                            if rv > 1:
                                delta = Fraction(1, rv) - s_ij - Fraction(vk, r[k])
                                if delta > 0:
                                    seen_v.add((vi, vj, vk))
                                    vert_rays.append(((i, j, k), (vi, vj, vk), rv, delta))
    return r, edge_rays, vert_rays


def certify_star(eta, d):
    """Test Combinatorial Condition (*) on eta in A_d^3. Returns certificate tuple or None."""
    g = math.gcd(d, *eta)
    d = d // g
    eta = tuple(sorted(x // g for x in eta))
    key = (d, eta)
    if key in _STAR_CACHE:
        return _STAR_CACHE[key]
    if pg_3fold(eta, d) > 0:
        _STAR_CACHE[key] = None
        return None

    r, edge_rays, vert_rays = positive_gain_rays(eta, d)
    S0 = sum(Fraction(1, ri) for ri in r)
    if S0 > 1:
        cert = ("T0_HYP", d, eta, 0, [], S0)
        _STAR_CACHE[key] = cert
        return cert

    # Tier 1: k = 1 single vertex or pair of skew lines
    for vr in vert_rays:
        S, v, rv, delta = vr
        val = S0 + delta / max(v)
        if val > 1:
            cert = ("T1_VERT", d, eta, 1, [(S, v, rv, Fraction(1, max(v)))], val)
            _STAR_CACHE[key] = cert
            return cert
    for idx1 in range(len(edge_rays)):
        S1, v1, rv1, d1 = edge_rays[idx1]
        for idx2 in range(idx1 + 1, len(edge_rays)):
            S2, v2, rv2, d2 = edge_rays[idx2]
            if S1[0] in S2 or S1[1] in S2:
                continue
            val = S0 + d1 / max(v1) + d2 / max(v2)
            if val > 1:
                cert = ("T1_SKEW", d, eta, 1, [(S1, v1, rv1, Fraction(1, max(v1))), (S2, v2, rv2, Fraction(1, max(v2)))], val)
                _STAR_CACHE[key] = cert
                return cert

    # Tier 2: k in {2, 3, 4} dominant curves via exact Q-verification of (D1) & (D2)
    all_rays = edge_rays + vert_rays
    if not all_rays:
        _STAR_CACHE[key] = None
        return None
    top_by_d = sorted(all_rays, key=lambda x: (-x[3], max(x[1])))[:12]
    top_by_r = sorted(all_rays, key=lambda x: (-x[3] / max(x[1]), -x[3]))[:12]
    pool = []
    seen_p = set()
    for R in top_by_d + top_by_r:
        rk = (R[0], R[1])
        if rk not in seen_p:
            seen_p.add(rk)
            pool.append(R)

    for k in (2, 3, 4):
        need = k * (1 - S0)
        # Build candidate (m_tuple, gain, ray, alpha) entries for degree k
        cands_by_m = {}
        for R in pool:
            S, v, rv, delta = R
            mv = max(v)
            alphas = {Fraction(1, mv)}
            for num in range(1, min(k, mv) + 1):
                alphas.add(Fraction(num, mv))
            if mv <= k:
                alphas.add(Fraction(1, 1))
            for al in alphas:
                m_vec = [0] * 5
                ok = True
                for idx_s, coord in enumerate(S):
                    val_m = math.ceil(al * v[idx_s])
                    if val_m > k:
                        ok = False
                        break
                    m_vec[coord] = val_m
                if not ok:
                    continue
                al_eff = min(Fraction(m_vec[S[idx_s]], v[idx_s]) for idx_s in range(len(S)))
                gain = al_eff * delta
                mt = tuple(m_vec)
                if mt not in cands_by_m or gain > cands_by_m[mt][0]:
                    cands_by_m[mt] = (gain, R, al_eff)
        cands = sorted([(gain, mt, R, al) for mt, (gain, R, al) in cands_by_m.items()], key=lambda x: -x[0])
        cands = cands[:24]
        nc = len(cands)
        if nc == 0:
            continue
        max_g = cands[0][0]
        # Branch-and-bound up to M = 4 points
        found = None

        def dfs(start, chosen, col_sum, tot_m, gain_sum):
            nonlocal found
            if found is not None:
                return
            if gain_sum > need:
                m_list = [x[1] for x in chosen]
                S_list = [x[2][0] for x in chosen]
                if verify_dominant_curve_exact(k, m_list, S_list):
                    found = (chosen, S0 + gain_sum / k)
                return
            rem_slots = 4 - len(chosen)
            if rem_slots == 0 or gain_sum + rem_slots * max_g <= need:
                return
            for idx in range(start, nc):
                g_i, mt, R, al = cands[idx]
                if gain_sum + rem_slots * g_i <= need:
                    break
                tm = tot_m + sum(mt)
                if tm > 4 * k:
                    continue
                ns = [col_sum[c] + mt[c] for c in range(5)]
                if any(x > k for x in ns):
                    continue
                dfs(idx, chosen + [(g_i, mt, R, al)], ns, tm, gain_sum + g_i)
                if found is not None:
                    return

        dfs(0, [], [0, 0, 0, 0, 0], 0, Fraction(0))
        if found is not None:
            chosen, lhs_val = found
            info = [(R[0], R[1], R[2], al, mt) for (_, mt, R, al) in chosen]
            cert = (f"T2_DEG{k}", d, eta, k, info, lhs_val)
            _STAR_CACHE[key] = cert
            return cert

    _STAR_CACHE[key] = None
    return None


def try_star_4fold_component(comp, d):
    """Test (1+3) #-splits alpha = beta # eta across all orbits in a 4-fold ##-component."""
    for orb in comp:
        for pair_idx in combinations(range(6), 2):
            e = (-orb[pair_idx[0]] - orb[pair_idx[1]]) % d
            if e == 0:
                continue
            eta = tuple(sorted(tuple(orb[i] for i in range(6) if i not in pair_idx) + (d - e,)))
            cert = certify_star(eta, d)
            if cert is not None:
                return orb, e, eta, cert
    return None


def try_star_6fold_component(comp, d):
    """Test (1+3) *-joins and (3+3) #-splits across all orbits in a 6-fold ##-component."""
    # First (1+3) *-joins
    for orb in comp:
        for tri in combinations(range(8), 3):
            if (orb[tri[0]] + orb[tri[1]] + orb[tri[2]]) % d != 0:
                continue
            eta = tuple(sorted(orb[i] for i in range(8) if i not in tri))
            cert = certify_star(eta, d)
            if cert is not None:
                return ("JOIN_1_3", orb, tuple(orb[i] for i in tri), eta, cert)
    # Next (3+3) #-splits (both halves satisfy (*))
    for orb in comp:
        for q4 in combinations(range(8), 4):
            if 0 not in q4:
                continue
            xs = [orb[i] for i in q4]
            e = (-sum(xs)) % d
            if e == 0:
                continue
            eta1 = tuple(sorted(xs + [e]))
            c1 = certify_star(eta1, d)
            if c1 is None:
                continue
            eta2 = tuple(sorted([orb[i] for i in range(8) if i not in q4] + [d - e]))
            c2 = certify_star(eta2, d)
            if c2 is not None:
                return ("HASH_3_3", orb, e, (eta1, eta2), (c1, c2))
    return None


def try_star_8fold_component(comp, d):
    """Test (3+3) *-joins on an 8-fold ##-component (both halves satisfy (*))."""
    for orb in comp:
        for q5 in combinations(range(10), 5):
            if 0 not in q5:
                continue
            xs = [orb[i] for i in q5]
            if sum(xs) % d != 0:
                continue
            eta1 = tuple(sorted(xs))
            c1 = certify_star(eta1, d)
            if c1 is None:
                continue
            eta2 = tuple(sorted(orb[i] for i in range(10) if i not in q5))
            c2 = certify_star(eta2, d)
            if c2 is not None:
                return ("JOIN_3_3", orb, (eta1, eta2), (c1, c2))
    return None


# ==============================================================================
# 4. SANITY CROSS-CHECK ON X_44^6 AND X_44^4
# ==============================================================================
print("=" * 78)
print("SECTION 0: SANITY CROSS-CHECK OF FAST G-ANCHORED ENUMERATOR")
print("=" * 78)
for p_chk in (5, 7, 11, 13):
    assert enumerate_prim_pairfree_orbits(p_chk, 6) == []
o44_4 = enumerate_prim_pairfree_orbits(44, 6)
assert len(o44_4) == 20  # 26 pair-free total minus 6 imprimitive from X_22^4
assert (1, 12, 23, 26, 34, 36) in o44_4
o44_6 = enumerate_prim_pairfree_orbits(44, 8)
b2_44, _ = build_pairfree_B2_by_pair(44)
open44_6_chk = [o for o in o44_6 if passes_AB6(o, 44, set()) is None]
assert len(open44_6_chk) == 7
print(f"  X_44^4 prim pair-free={len(o44_4)}, X_44^6 prim pair-free={len(o44_6)}, !A6B6={len(open44_6_chk)}  [OK]")

# ==============================================================================
# 5. SCAN 1: ALL FERMAT FOURFOLDS X_d^4 FOR 3 <= d <= 120
# ==============================================================================
print("\n" + "=" * 78)
print("SECTION 1: FERMAT FOURFOLDS X_d^4 (3 <= d <= 120) — A-E + ## + CONDITION (*)")
print("=" * 78)

open4_by_d = {}
B2_CACHE = {}
settled_4_by_star = []
frontier_4 = []

for d in range(3, 121):
    orbs = enumerate_prim_pairfree_orbits(d, 6)
    if not orbs:
        open4_by_d[d] = set()
        continue
    S5 = newton_Sr_orbits(d, 5)
    E4 = {(1, 4, 16, 22, 25, 31)} if d == 33 else set()
    rem = []
    for o in orbs:
        if o in S5 or o in E4:
            continue
        if passes_ABC4(o, d) is None:
            rem.append(o)
    if not rem:
        open4_by_d[d] = set()
        continue
    b2_by_p, _ = build_pairfree_B2_by_pair(d)
    B2_CACHE[d] = b2_by_p
    _, open_comps = double_hash_components(rem, d, b2_by_p, True, open4_by_d)
    still_open = []
    star_hits = []
    for comp in open_comps:
        hit = try_star_4fold_component(comp, d)
        if hit is not None:
            star_hits.append((len(comp), hit))
        else:
            still_open.append(comp)
    open4_by_d[d] = {o for comp in still_open for o in comp}
    if star_hits or still_open:
        n_star = sum(sz for sz, _ in star_hits)
        n_open = len(open4_by_d[d])
        print(f"  d={d:3d}: !ABCDE={len(rem):3d}, !##_comps={len(open_comps)}, settled_by_(*)={n_star}, FRONTIER={n_open}")
        for sz, (orb, e, eta, cert) in star_hits:
            tag, dc, etac, kc, info, lhs = cert
            print(f"    [PROVED (*)] comp_size={sz}, seed={orb} -> e={e}, eta_red={etac} (d'={dc}), {tag} deg={kc} LHS={lhs}")
            settled_4_by_star.append((d, sz, orb, cert))
        for comp in still_open:
            print(f"    [FRONTIER ] comp_size={len(comp)}, sample={comp[0]}")
            frontier_4.append((d, comp))

print(f"\n  FOURFOLD SUMMARY (3<=d<=120): newly settled by (*) = {len(settled_4_by_star)} comps; "
      f"frontier degrees = {sorted(set(d for d, _ in frontier_4))} (elapsed {time.time()-T_START:.1f}s)")

# ==============================================================================
# 6. SCAN 2: ALL FERMAT SIXFOLDS X_d^6 FOR 3 <= d <= 120
# ==============================================================================
print("\n" + "=" * 78)
print("SECTION 2: FERMAT SIXFOLDS X_d^6 (3 <= d <= 120) — A6+B6+D6 + ## + CONDITION (*)")
print("=" * 78)

open6_by_d = {}
settled_6_by_star = []
frontier_6 = []

for d in range(3, 121):
    if time.time() - T_START > TIME_BUDGET - 60:
        print(f"  [TIME GUARD] stopped sixfold scan at d={d-1} ({time.time()-T_START:.1f}s)")
        break
    orbs = enumerate_prim_pairfree_orbits(d, 8)
    if not orbs:
        open6_by_d[d] = set()
        continue
    S7 = newton_Sr_orbits(d, 7)
    o4 = open4_by_d.get(d, set())
    rem = []
    for o in orbs:
        if o in S7:
            continue
        if passes_AB6(o, d, o4) is None:
            rem.append(o)
    if not rem:
        open6_by_d[d] = set()
        continue
    if d not in B2_CACHE:
        B2_CACHE[d], _ = build_pairfree_B2_by_pair(d)
    lower_ok = (len(o4) == 0)
    _, open_comps = double_hash_components(rem, d, B2_CACHE[d], lower_ok, open6_by_d)
    still_open = []
    star_hits = []
    for comp in open_comps:
        hit = try_star_6fold_component(comp, d)
        if hit is not None:
            star_hits.append((len(comp), hit))
        else:
            still_open.append(comp)
    open6_by_d[d] = {o for comp in still_open for o in comp}
    if star_hits or still_open:
        n_star = sum(sz for sz, _ in star_hits)
        n_open = len(open6_by_d[d])
        print(f"  d={d:3d}: !A6B6D6={len(rem):4d}, !##_comps={len(open_comps):2d}, settled_by_(*)={n_star:3d}, FRONTIER={n_open:3d}")
        for sz, hit in star_hits[:3]:
            if hit[0] == "JOIN_1_3":
                _, orb, b3, eta, cert = hit
                tag, dc, etac, kc, _, lhs = cert
                print(f"    [PROVED (*)] JOIN_1_3 comp={sz}, seed={orb}, eta'={etac}(d'={dc}), {tag} deg={kc} LHS={lhs}")
            else:
                _, orb, e, (e1, e2), (c1, c2) = hit
                print(f"    [PROVED (*)] HASH_3_3 comp={sz}, seed={orb}, e={e}, {c1[0]}(LHS={c1[5]}) & {c2[0]}(LHS={c2[5]})")
            settled_6_by_star.append((d, sz, hit))
        if len(star_hits) > 3:
            print(f"    ... ({len(star_hits)-3} more (*)-settled components at d={d})")
            for sz, hit in star_hits[3:]:
                settled_6_by_star.append((d, sz, hit))
        for comp in still_open[:3]:
            print(f"    [FRONTIER ] comp_size={len(comp)}, sample={comp[0]}")
        for comp in still_open:
            frontier_6.append((d, comp))

print(f"\n  SIXFOLD SUMMARY (3<=d<=120): newly settled by (*) = {len(settled_6_by_star)} comps; "
      f"frontier degrees = {sorted(set(d for d, _ in frontier_6))} (elapsed {time.time()-T_START:.1f}s)")

# ==============================================================================
# 7. SCAN 3: FERMAT EIGHTFOLDS X_d^8 FOR 3 <= d <= 60 (TIME-GUARDED)
# ==============================================================================
print("\n" + "=" * 78)
print("SECTION 3: FERMAT EIGHTFOLDS X_d^8 (3 <= d <= 60) — A8+B8+D8 + ## + CONDITION (*)")
print("=" * 78)

open8_by_d = {}
settled_8_by_star = []
frontier_8 = []
max_d8_done = 2

for d in range(3, 61):
    if time.time() - T_START > TIME_BUDGET - 25:
        print(f"  [TIME GUARD] stopped eightfold scan at d={d-1} ({time.time()-T_START:.1f}s)")
        break
    max_d8_done = d
    orbs = enumerate_prim_pairfree_orbits(d, 10)
    if not orbs:
        open8_by_d[d] = set()
        continue
    S9 = newton_Sr_orbits(d, 9)
    o4 = open4_by_d.get(d, set())
    o6 = open6_by_d.get(d, set())
    rem = []
    for o in orbs:
        if o in S9:
            continue
        if passes_AB8(o, d, o4, o6) is None:
            rem.append(o)
    if not rem:
        open8_by_d[d] = set()
        continue
    if d not in B2_CACHE:
        B2_CACHE[d], _ = build_pairfree_B2_by_pair(d)
    lower_ok = (len(o6) == 0)
    _, open_comps = double_hash_components(rem, d, B2_CACHE[d], lower_ok, open8_by_d)
    still_open = []
    star_hits = []
    for comp in open_comps:
        hit = try_star_8fold_component(comp, d)
        if hit is not None:
            star_hits.append((len(comp), hit))
        else:
            still_open.append(comp)
    open8_by_d[d] = {o for comp in still_open for o in comp}
    if star_hits or still_open:
        n_star = sum(sz for sz, _ in star_hits)
        n_open = len(open8_by_d[d])
        print(f"  d={d:2d}: !A8B8D8={len(rem):4d}, !##_comps={len(open_comps):2d}, settled_by_(*)={n_star:3d}, FRONTIER={n_open:3d}")
        for sz, hit in star_hits[:2]:
            _, orb, (e1, e2), (c1, c2) = hit
            print(f"    [PROVED (*)] JOIN_3_3 comp={sz}, seed={orb}, {c1[0]}(LHS={c1[5]}) & {c2[0]}(LHS={c2[5]})")
            settled_8_by_star.append((d, sz, hit))
        for comp in still_open[:2]:
            print(f"    [FRONTIER ] comp_size={len(comp)}, sample={comp[0]}")
        for comp in still_open:
            frontier_8.append((d, comp))

print(f"\n  EIGHTFOLD SUMMARY (3<=d<={max_d8_done}): newly settled by (*) = {len(settled_8_by_star)} comps; "
      f"frontier degrees = {sorted(set(d for d, _ in frontier_8))} (elapsed {time.time()-T_START:.1f}s)")

# ==============================================================================
# 8. DEEP ATTACK DIAGNOSTIC ON THE FIRST UNCOVERED FRONTIER CASES
# ==============================================================================
print("\n" + "=" * 78)
print("SECTION 4: ATTACK DIAGNOSTIC ON FIRST UNCOVERED FRONTIER CASES")
print("=" * 78)


def pg_surface(gam, d):
    g = math.gcd(d, *gam)
    d2 = d // g
    g2 = tuple(x // g for x in gam)
    pg = 0
    for k in range(1, d2):
        v = [(k * x) % d2 for x in g2]
        if 0 not in v and sum(v) == d2:
            pg += 1
    return pg, d2, g2


def diagnose_frontier_4fold(d, comp):
    orb = comp[0]
    print(f"\n  --- FRONTIER FOURFOLD X_{d}^4 (comp size={len(comp)}), orbit={orb} ---")
    # 1. Quotient fourfold Hodge numbers
    h4 = Counter()
    for k in range(1, d):
        v = [(k * x) % d for x in orb]
        if 0 not in v:
            q = sum(v) // d - 1
            h4[(4 - q, q)] += 1
    print(f"    H^4(X_{d}^4)^{{K_orb}}: {dict(sorted(h4.items()))}")
    # 2. All p_g=0 (1+3) #-splits + top positive-gain rays
    pg0_list = []
    for pair_idx in combinations(range(6), 2):
        e = (-orb[pair_idx[0]] - orb[pair_idx[1]]) % d
        if e == 0:
            continue
        eta = tuple(sorted(tuple(orb[i] for i in range(6) if i not in pair_idx) + (d - e,)))
        g = math.gcd(d, *eta)
        d2, eta2 = d // g, tuple(x // g for x in eta)
        if pg_3fold(eta2, d2) == 0:
            r, er, vr = positive_gain_rays(eta2, d2)
            S0 = sum(Fraction(1, ri) for ri in r)
            top = sorted(er + vr, key=lambda x: -x[3])[:4]
            pg0_list.append((e, d2, eta2, r, S0, top))
    print(f"    (1+3) #-splits with p_g=0: {len(pg0_list)}")
    for e, d2, eta2, r, S0, top in pg0_list[:5]:
        tstr = ", ".join(f"{S}:{v}(r={rv},D={D})" for S, v, rv, D in top)
        print(f"      e={e:2d}, eta'={eta2} (d'={d2}), r={r}, sum(1/r)={S0}, top_rays=[{tstr}]")
    # 3. Surface (3+3) #-splits with p_g <= 1 (K3 / rational candidates!)
    k3_hits = []
    for S_idx in combinations(range(6), 3):
        if 0 not in S_idx:
            continue
        S = tuple(orb[i] for i in S_idx)
        c = (-sum(S)) % d
        if c == 0:
            continue
        g1 = tuple(sorted(S + (c,)))
        g2 = tuple(sorted(tuple(orb[i] for i in range(6) if i not in S_idx) + (d - c,)))
        p1, d1, r1 = pg_surface(g1, d)
        p2, d2, r2 = pg_surface(g2, d)
        if p1 <= 1 and p2 <= 1:
            k3_hits.append((c, (p1, d1, r1), (p2, d2, r2)))
    print(f"    (3+3) #-splits with BOTH surface quotients p_g <= 1 (K3/Rat pairs): {len(k3_hits)}")
    for c, s1, s2 in k3_hits[:5]:
        print(f"      c={c:2d}: S1(p_g={s1[0]}, d'={s1[1]}, {s1[2]})  #  S2(p_g={s2[0]}, d'={s2[1]}, {s2[2]})")


def diagnose_frontier_6fold(d, comp):
    orb = comp[0]
    print(f"\n  --- FRONTIER SIXFOLD X_{d}^6 (comp size={len(comp)}), orbit={orb} ---")
    # 1. (1+3) *-joins with p_g = 0
    j13 = []
    for tri in combinations(range(8), 3):
        if (orb[tri[0]] + orb[tri[1]] + orb[tri[2]]) % d != 0:
            continue
        eta = tuple(sorted(orb[i] for i in range(8) if i not in tri))
        g = math.gcd(d, *eta)
        d2, eta2 = d // g, tuple(x // g for x in eta)
        pg = pg_3fold(eta2, d2)
        if pg == 0:
            r, er, vr = positive_gain_rays(eta2, d2)
            S0 = sum(Fraction(1, ri) for ri in r)
            top = sorted(er + vr, key=lambda x: -x[3])[:3]
            j13.append((tuple(orb[i] for i in tri), d2, eta2, r, S0, top))
    print(f"    (1+3) *-joins with p_g=0: {len(j13)}")
    for b3, d2, eta2, r, S0, top in j13[:4]:
        tstr = ", ".join(f"{S}:{v}(D={D})" for S, v, _, D in top)
        print(f"      beta={b3}, eta'={eta2}(d'={d2}), r={r}, sum(1/r)={S0}, top=[{tstr}]")
    # 2. (4+4) *-joins with BOTH surface quotients p_g <= 1 (K3 pairs!)
    k3_hits = []
    for S_idx in combinations(range(8), 4):
        if 0 not in S_idx:
            continue
        S = tuple(orb[i] for i in S_idx)
        if sum(S) % d != 0:
            continue
        T = tuple(orb[i] for i in range(8) if i not in S_idx)
        p1, d1, r1 = pg_surface(S, d)
        p2, d2, r2 = pg_surface(T, d)
        if p1 <= 1 and p2 <= 1:
            k3_hits.append(((p1, d1, r1), (p2, d2, r2)))
    print(f"    (4+4) *-joins with BOTH surface quotients p_g <= 1 (K3 pairs): {len(k3_hits)}")
    for s1, s2 in k3_hits[:4]:
        print(f"      S1(p_g={s1[0]}, d'={s1[1]}, {s1[2]})  *  S2(p_g={s2[0]}, d'={s2[1]}, {s2[2]})")


if frontier_4:
    diagnose_frontier_4fold(*frontier_4[0])
else:
    print("  ZERO frontier fourfolds for 3 <= d <= 120! (Every X_d^4 up to d=120 settled!)")

if frontier_6:
    diagnose_frontier_6fold(*frontier_6[0])
else:
    print("  ZERO frontier sixfolds for 3 <= d <= 120!")

print(f"\nDONE. Total elapsed: {time.time() - T_START:.2f}s")
