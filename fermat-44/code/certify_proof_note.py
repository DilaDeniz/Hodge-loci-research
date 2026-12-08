import math
import time
from collections import Counter, defaultdict
from itertools import combinations

t0 = time.time()
checklist = []


def record(code, desc, ok=True):
    assert ok, f"FAILED {code}: {desc}"
    checklist.append((code, desc))
    print(f"  [PASS] {code}: {desc}")


# ==============================================================================
# CORE FERMAT ARITHMETIC
# ==============================================================================
_U_ALL, _U_HALF = {}, {}


def units_all(d):
    if d not in _U_ALL:
        _U_ALL[d] = [t for t in range(1, d) if math.gcd(t, d) == 1]
    return _U_ALL[d]


def units_half(d):
    if d not in _U_HALF:
        _U_HALF[d] = [t for t in range(1, d) if 2 * t < d and math.gcd(t, d) == 1]
    return _U_HALF[d]


def is_hodge(tup, d):
    L = len(tup)
    if L % 2 != 0 or any(x <= 0 or x >= d for x in tup) or sum(tup) % d != 0:
        return False
    target = (L // 2) * d
    return all(sum((t * x) % d for x in tup) == target for t in units_half(d))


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
    return g == 1


def canonical_orbit(tup, d):
    return min(tuple(sorted((t * x) % d for x in tup)) for t in units_all(d))


def enumerate_pairfree_orbits_packed(d, L):
    """Exact meet-in-the-middle enumerator for pair-free Hodge orbits in B_d^{L-2}."""
    assert L in (4, 6, 8) and L * d < 1024
    U = units_half(d)
    bits = 10
    pack = [0] * d
    for x in range(1, d):
        v = 0
        for i, t in enumerate(U):
            v += ((t * x) % d) << (bits * i)
        pack[x] = v
    target = sum(((L // 2) * d) << (bits * i) for i in range(len(U)))
    by_key = defaultdict(list)
    half = L // 2
    if half == 2:
        for a in range(1, d):
            for b in range(a, d):
                if a + b != d:
                    by_key[pack[a] + pack[b]].append((a, b))
    elif half == 3:
        for a in range(1, d):
            pa = pack[a]
            for b in range(a, d):
                if a + b == d:
                    continue
                pab = pa + pack[b]
                for c in range(b, d):
                    if a + c != d and b + c != d:
                        by_key[pab + pack[c]].append((a, b, c))
    else:
        for a in range(1, d):
            pa = pack[a]
            for b in range(a, d):
                if a + b == d:
                    continue
                pab = pa + pack[b]
                for c in range(b, d):
                    if a + c == d or b + c == d:
                        continue
                    pabc = pab + pack[c]
                    for e in range(c, d):
                        if a + e != d and b + e != d and c + e != d:
                            by_key[pabc + pack[e]].append((a, b, c, e))
    orbits = set()
    for vA, lstA in by_key.items():
        lstB = by_key.get(target - vA)
        if not lstB:
            continue
        for A in lstA:
            a_last = A[-1]
            for B in reversed(lstB):
                if B[0] < a_last:
                    break
                if all((d - x) not in B for x in A):
                    orbits.add(canonical_orbit(A + B, d))
    res = sorted(orbits)
    assert all(is_hodge(o, d) and not has_pair(o, d) for o in res)
    return res


def enumerate_pairfree_orbits_bruteforce(d, L):
    """Independent recursive brute-force enumerator for cross-checking [C1]."""
    orbits = set()
    cur = []

    def rec(start, rem_sum):
        k = len(cur)
        if k == L - 1:
            last = (-rem_sum) % d
            if last >= start and last < d and all(x + last != d for x in cur):
                tup = tuple(cur + [last])
                if is_hodge(tup, d):
                    orbits.add(canonical_orbit(tup, d))
            return
        for x in range(start, d):
            if any(y + x == d for y in cur):
                continue
            cur.append(x)
            rec(x, rem_sum + x)
            cur.pop()

    rec(1, 0)
    return sorted(orbits)


def passes_AB4(tup, d):
    for S_idx in combinations(range(6), 3):
        if 0 not in S_idx:
            continue
        S = tuple(tup[i] for i in S_idx)
        T = tuple(tup[i] for i in range(6) if i not in S_idx)
        c = (-sum(S)) % d
        if c == 0:
            return "A", (S, T)
        g1, g2 = tuple(sorted(S + (c,))), tuple(sorted(T + (d - c,)))
        if is_hodge(g1, d) and is_hodge(g2, d):
            return "B", (g1, g2, c)
    return None, None


def passes_AB6(tup, d):
    for S_idx in combinations(range(8), 4):
        if 0 not in S_idx:
            continue
        S = tuple(tup[i] for i in S_idx)
        if sum(S) % d == 0 and is_hodge(S, d):
            T = tuple(tup[i] for i in range(8) if i not in S_idx)
            assert is_hodge(T, d)
            return "A6", (S, T)
    for S_idx in combinations(range(8), 3):
        S = tuple(tup[i] for i in S_idx)
        c = (-sum(S)) % d
        if c == 0:
            continue
        g1 = tuple(sorted(S + (c,)))
        if is_hodge(g1, d):
            T = tuple(tup[i] for i in range(8) if i not in S_idx)
            g2 = tuple(sorted(T + (d - c,)))
            assert is_hodge(g2, d)
            return "B6", (g1, g2, c)
    return None, None


def verify_double_hash(src, gamma, cu, cv, d):
    assert is_hodge(src, d) and len(gamma) == 4 and is_hodge(gamma, d)
    assert 0 < cu < d and 0 < cv < d
    c_src = Counter(src)
    c_src[cu] -= 1
    c_src[cv] -= 1
    assert c_src[cu] >= 0 and c_src[cv] >= 0
    c_gam = Counter(gamma)
    c_gam[d - cu] -= 1
    c_gam[d - cv] -= 1
    assert c_gam[d - cu] >= 0 and c_gam[d - cv] >= 0
    dst = tuple(sorted((c_src + c_gam).elements()))
    assert len(dst) == len(src) and is_hodge(dst, d)
    return dst


# ==============================================================================
# [C1] BRUTE-FORCE CROSS-CHECK OF ENUMERATOR
# ==============================================================================
print("Running [C1]-[C8] certifications for Proof Note (HC on X_44^6)...")
for d, L in ((4, 6), (11, 6), (22, 6), (4, 8), (11, 8)):
    p_res = enumerate_pairfree_orbits_packed(d, L)
    b_res = enumerate_pairfree_orbits_bruteforce(d, L)
    assert p_res == b_res, f"Mismatch on d={d}, L={L}"
record("C1", "Packed enumerator matches brute force on X_4^4, X_11^4, X_22^4, X_4^6, X_11^6")

# ==============================================================================
# [C2] BASE FOURFOLDS X_4^4, X_11^4, X_22^4, X_44^4 + bad4 WITNESSES
# ==============================================================================
counts4 = {}
for d in (4, 11, 22, 44):
    orbs = enumerate_pairfree_orbits_packed(d, 6)
    bad = [o for o in orbs if passes_AB4(o, d)[0] is None]
    counts4[d] = (len(orbs), len(bad))
    if d < 44:
        assert len(bad) == 0
    else:
        assert bad == [(1, 12, 23, 26, 34, 36)]
        # Verify Level C witness from Proof Note
        b1, b2, b3, b4 = (1, 20, 23), (24, 26, 38), (12, 34, 42), (2, 6, 36)
        assert all(sum(b) % 44 == 0 and all(0 < x < 44 for x in b) for b in (b1, b2, b3, b4))
        assert is_hodge(b1 + b3, 44) and is_hodge(b2 + b4, 44)
        tot = Counter(b1 + b2 + b3 + b4)
        for v in (20, 24, 42, 2, 38, 6):
            tot[v] -= 1
            assert tot[v] >= 0
        assert tuple(sorted(tot.elements())) == bad[0]
        # Verify direct ## witness from Proof Note
        assert passes_AB4((1, 12, 20, 23, 34, 42), 44)[0] == "A"
        assert verify_double_hash((1, 12, 20, 23, 34, 42), (2, 24, 26, 36), 20, 42, 44) == bad[0]
record("C2", f"Fourfolds X_d^4 certified (counts/failAB={counts4}); alpha_bad=(1,12,23,26,34,36) verified by Level C & ##")

# ==============================================================================
# [C3] BASE SIXFOLDS X_2^6..X_22^6 AND EXACT 7 PRIMITIVE !A6B6 ORBITS OF X_44^6
# ==============================================================================
assert len(enumerate_pairfree_orbits_bruteforce(2, 8)) == 0
for d in (4, 11, 22):
    orbs6 = enumerate_pairfree_orbits_packed(d, 8)
    assert all(passes_AB6(o, d)[0] is not None for o in orbs6)
orbs44_6 = enumerate_pairfree_orbits_packed(44, 8)
prim44_6 = [o for o in orbs44_6 if is_primitive(o, 44)]
open44 = [o for o in prim44_6 if passes_AB6(o, 44)[0] is None]
expected_7 = sorted([
    (1, 4, 5, 13, 33, 37, 41, 42),   # O1
    (1, 5, 12, 13, 33, 34, 37, 41),  # O2
    (1, 5, 13, 22, 24, 33, 37, 41),  # O3
    (1, 5, 8, 9, 33, 37, 41, 42),    # O4
    (1, 5, 9, 24, 26, 33, 37, 41),   # O5
    (1, 5, 9, 16, 29, 33, 41, 42),   # O6
    (1, 6, 17, 23, 26, 28, 36, 39),  # O7
])
assert open44 == expected_7
record("C3", f"X_2..22^6 all A6/B6; X_44^6 has exact 7 primitive !A6B6 orbits O1..O7 (of {len(prim44_6)} primitive)")

# ==============================================================================
# [C4] ORBIT O6 (1+3)-SPLIT AND H^3(X_44^3)^{K_eta} HODGE DECOMPOSITION
# ==============================================================================
O6 = (1, 5, 9, 16, 29, 33, 41, 42)
beta_C, eta_C = (25, 29, 34), (1, 5, 13, 33, 36)
assert tuple(sorted((5 * x) % 44 for x in O6)) == tuple(sorted(beta_C + eta_C))
assert sum(beta_C) % 44 == 0 and sum(eta_C) == 88 and is_primitive(eta_C, 44)
h3 = Counter()
for k in range(1, 44):
    v = tuple((k * x) % 44 for x in eta_C)
    if 0 not in v:
        q = sum(v) // 44 - 1
        h3[(3 - q, q)] += 1
assert h3 == {(2, 1): 15, (1, 2): 15}
record("C4", f"5*O6 = beta_C * eta_C; H^3(X_44^3)^{{K_eta}} Hodge numbers = {dict(sorted(h3.items()))} (p_g=0)")

# ==============================================================================
# [C5] 6-RAY FARKAS IDENTITY & SMOOTHNESS gcd(v)=1
# ==============================================================================
rays = [
    ((3, 1, 0, 0, 1), 4),
    ((1, 2, 0, 1, 0), 4),
    ((0, 1, 3, 0, 0), 4),
    ((0, 0, 0, 1, 0), 3),
    ((0, 0, 4, 0, 1), 1),
    ((0, 0, 0, 0, 1), 1),
]
lhs = [0] * 5
rhs = 0
for vec, wt in rays:
    nz = [x for x in vec if x > 0]
    g_v = nz[0]
    for x in nz[1:]:
        g_v = math.gcd(g_v, x)
    assert g_v == 1, f"Ray {vec} not primitive"
    V = sum(vec[i] * eta_C[i] for i in range(5))
    rv = 44 // math.gcd(44, V)
    for i in range(5):
        lhs[i] += wt * rv * vec[i]
    rhs += wt
assert lhs == [16, 16, 16, 16, 16] and rhs == 17
record("C5", "All 6 Farkas rays have gcd(v)=1; weighted sum = 16*sum(beta_i) + (4e1+4e2+4e3+e5)/m >= 17")

# ==============================================================================
# [C6] DOMINANT DEGREE-4 MOVING CURVE & POLYNOMIAL STRESS TEST
# ==============================================================================
def p_add(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def p_mul(a, b):
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                res[i + j] += x * y
    return res


def p_trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def p_deg(a):
    a = p_trim(a)
    return -1 if len(a) == 1 and a[0] == 0 else len(a) - 1


def p_pow(a, e):
    res = [1]
    for _ in range(e):
        res = p_mul(res, a)
    return p_trim(res)


def p_ord_at(a, t0_val):
    res = [0]
    pwr = [1]
    u_plus = [t0_val, 1]
    for c in a:
        if c:
            res = p_add(res, [c * x for x in pwr])
        pwr = p_mul(pwr, u_plus)
    res = p_trim(res)
    for i, c in enumerate(res):
        if c != 0:
            return i
    return 10**9


def p_ord_inf(a, deg_bound=4):
    padded = list(a) + [0] * (deg_bound + 1 - len(a))
    for i, c in enumerate(reversed(padded)):
        if c != 0:
            return i
    return 10**9


# Evaluate concrete generic curve (c0,c1,c2,a0,mu) = (7,11,13,17,3)
c0, c1, c2, a0, mu = 7, 11, 13, 17, 3
w0 = [0, 0, 0, c0]
w1 = p_mul([0, c1], [-1, 1])
w2 = p_mul([c2], p_mul(p_pow([-1, 1], 3), [-mu, 1]))
w4 = p_mul([0, 1], p_mul([-mu, 1], [a0, 0, -c2]))
w3 = p_trim([-x for x in p_add(p_add(w0, w1), p_add(w2, w4))])
ws = [p_trim(w0), p_trim(w1), p_trim(w2), w3, p_trim(w4)]
assert p_deg(p_add(p_add(ws[0], ws[1]), p_add(p_add(ws[2], ws[3]), ws[4]))) == -1
assert max(p_deg(w) for w in ws) == 4 and p_deg(ws[3]) == 3
assert tuple(p_ord_at(ws[i], 0) for i in (0, 1, 4)) == (3, 1, 1) and p_ord_at(ws[2], 0) == 0
assert tuple(p_ord_at(ws[i], 1) for i in (1, 2)) == (1, 3) and p_ord_at(ws[0], 1) == 0
assert tuple(p_ord_at(ws[i], 3) for i in (2, 4)) == (1, 1) and p_ord_at(ws[0], 3) == 0
assert tuple(p_ord_inf(ws[i], 4) for i in (0, 1, 3)) == (1, 2, 1) and p_ord_inf(ws[2], 4) == 0

# Verify dominance matrix M at t=2, mu=3: M * [c0,c1,c2,a0]^T = [w0(2),w1(2),w2(2),w4(2)]^T
M_dom = [[8, 0, 0, 0], [0, 2, 0, 0], [0, 0, -1, 0], [0, 0, 8, -2]]
det_dom = M_dom[0][0] * M_dom[1][1] * M_dom[2][2] * M_dom[3][3]
assert det_dom == 32
eval_at_2 = [sum(c * (2 ** k) for k, c in enumerate(ws[idx])) for idx in (0, 1, 2, 4)]
mat_vec = [sum(M_dom[r][k] * [c0, c1, c2, a0][k] for k in range(4)) for r in range(4)]
assert eval_at_2 == mat_vec

# Stress-test 4e1 + 4e2 + 4e3 + e5 <= 16*delta on concrete polynomials P(w0,w1,w2,w3)
FACT = [1]
for _k in range(1, 20):
    FACT.append(FACT[-1] * _k)


def exact_e_vals(poly_dict, delta):
    # e2 (p013: (1,2,1)) & e3 (L12: (1,3)) are monomial in (w0,w1,w2,w3)
    e2 = min(d0 + 2 * d1 + d3 for (d0, d1, d2, d3), cf in poly_dict.items() if cf != 0)
    e3 = min(d1 + 3 * d2 for (d0, d1, d2, d3), cf in poly_dict.items() if cf != 0)
    # e1 (p014: (3,1,1)) with w3 = -(1+x+y+z), (x,y,z)=(w0,w1,w4)
    c1_map = defaultdict(int)
    c5_map = defaultdict(int)
    for (d0, d1, d2, d3), cf in poly_dict.items():
        if cf == 0:
            continue
        sgn = -1 if d3 % 2 == 1 else 1
        for a in range(d3 + 1):
            for b in range(d3 - a + 1):
                for c in range(d3 - a - b + 1):
                    r = d3 - a - b - c
                    mc = cf * sgn * (FACT[d3] // (FACT[a] * FACT[b] * FACT[c] * FACT[r]))
                    c1_map[(d0 + a, d1 + b, c)] += mc
                    c5_map[(d2 + a, b, d1 + c)] += mc
    e1 = min(3 * i + j + k for (i, j, k), cf in c1_map.items() if cf != 0)
    e5 = min(4 * i + j for (i, j, k), cf in c5_map.items() if cf != 0)
    return e1, e2, e3, e5


test_polys = [
    (1, {(1, 0, 0, 0): 1}),                                      # w0 (sharp: 16==16)
    (1, {(0, 1, 0, 0): 1}),                                      # w1 (sharp: 16==16)
    (1, {(0, 0, 1, 0): 1}),                                      # w2 (sharp: 16==16)
    (1, {(1, 0, 0, 0): 1, (0, 1, 0, 0): 1, (0, 0, 1, 0): 1, (0, 0, 0, 1): 1}),  # -w4
    (2, {(1, 1, 0, 0): 1}),                                      # w0*w1 (sharp: 32==32)
    (2, {(1, 0, 0, 1): 1, (0, 1, 1, 0): 2, (0, 0, 2, 0): -3}),   # mixed quadric
]
for delta, P in test_polys:
    e1, e2, e3, e5 = exact_e_vals(P, delta)
    Pg = [0]
    for (d0, d1, d2, d3), cf in P.items():
        term = [cf]
        for idx, exp in ((0, d0), (1, d1), (2, d2), (3, d3)):
            if exp:
                term = p_mul(term, p_pow(ws[idx], exp))
        Pg = p_add(Pg, term)
    Pg = p_trim(Pg)
    assert p_deg(Pg) >= 0
    assert p_ord_at(Pg, 0) >= e1 and p_ord_at(Pg, 1) >= e3 and 4 * p_ord_at(Pg, 3) >= e5
    assert p_deg(Pg) <= 4 * delta - e2 and 4 * e1 + 4 * e2 + 4 * e3 + e5 <= 16 * delta
record("C6", "Moving deg-4 curve certified (det=32, all local orders exact, sharp on w0,w1,w2,w0*w1)")

# ==============================================================================
# [C7] EXACT PLURIGENERA P_1..P_8 = 0 BY EXACT LINEAR ALGEBRA MOD p = 10^9+7
# ==============================================================================
def ceil_div(num, den):
    return -((-num) // den)


def rank_mod_p(rows, ncols, p=1000000007):
    piv = {}
    for row in rows:
        r = [x % p for x in row]
        for c in range(ncols):
            v = r[c]
            if v == 0:
                continue
            if c in piv:
                pr = piv[c]
                for k in range(c, ncols):
                    r[k] = (r[k] - v * pr[k]) % p
            else:
                inv = pow(v, p - 2, p)
                piv[c] = [(x * inv) % p for x in r]
                break
        if len(piv) == ncols:
            return ncols
    return len(piv)


def exact_farkas_Pm_etaC(m, p=1000000007):
    d, eta, s_eta = 44, (1, 5, 13, 33, 36), 2
    r_hyp = [d // math.gcd(d, e) for e in eta]
    nullity = 0
    for a in range(d):
        c_min = [ceil_div(m * d * (1 - r_hyp[i]) + a * eta[i] * r_hyp[i], d * r_hyp[i]) for i in range(5)]
        delta = a * s_eta - 4 * m - sum(c_min)
        if delta < 0:
            continue
        e1 = max(0, m + a - (3 * (c_min[0] + m) + (c_min[1] + m) + (c_min[4] + m)))
        e2 = max(0, m + a - ((c_min[0] + m) + 2 * (c_min[1] + m) + (c_min[3] + m)))
        e3 = max(0, m + a - ((c_min[1] + m) + 3 * (c_min[2] + m)))
        e5 = max(0, m + 2 * a - (4 * (c_min[2] + m) + (c_min[4] + m)))
        basis = [(d0, d1, d2, delta - d0 - d1 - d2)
                 for d0 in range(delta + 1)
                 for d1 in range(delta - d0 + 1)
                 for d2 in range(delta - d0 - d1 + 1)]
        ncols = len(basis)
        rows = []
        if e2 > 0:
            for col, (d0, d1, d2, d3) in enumerate(basis):
                if d0 + 2 * d1 + d3 < e2:
                    row = [0] * ncols
                    row[col] = 1
                    rows.append(row)
        if e3 > 0:
            for col, (d0, d1, d2, d3) in enumerate(basis):
                if d1 + 3 * d2 < e3:
                    row = [0] * ncols
                    row[col] = 1
                    rows.append(row)
        if e1 > 0:
            for i in range(delta + 1):
                if 3 * i >= e1:
                    break
                for j in range(delta - i + 1):
                    if 3 * i + j >= e1:
                        break
                    for k in range(delta - i - j + 1):
                        if 3 * i + j + k >= e1:
                            break
                        row = [0] * ncols
                        nz = False
                        for col, (d0, d1, d2, d3) in enumerate(basis):
                            if i >= d0 and j >= d1:
                                s = (i - d0) + (j - d1) + k
                                if s <= d3:
                                    cf = FACT[d3] // (FACT[i - d0] * FACT[j - d1] * FACT[k] * FACT[d3 - s])
                                    row[col] = (-cf if d3 % 2 else cf) % p
                                    nz = True
                        if nz:
                            rows.append(row)
        if e5 > 0:
            for i in range(delta + 1):
                if 4 * i >= e5:
                    break
                for j in range(delta - i + 1):
                    if 4 * i + j >= e5:
                        break
                    for k in range(delta - i - j + 1):
                        row = [0] * ncols
                        nz = False
                        for col, (d0, d1, d2, d3) in enumerate(basis):
                            if i >= d2 and k >= d1:
                                s = (i - d2) + j + (k - d1)
                                if s <= d3:
                                    cf = FACT[d3] // (FACT[i - d2] * FACT[j] * FACT[k - d1] * FACT[d3 - s])
                                    row[col] = (-cf if d3 % 2 else cf) % p
                                    nz = True
                        if nz:
                            rows.append(row)
        nullity += ncols - rank_mod_p(rows, ncols, p)
    return nullity


cal_cy3 = [sum(1 for a in range(5) if a - 4 * m - 5 * ceil_div(-20 * m + 5 * a, 25) == 0) for m in range(1, 5)]
assert cal_cy3 == [1, 1, 1, 1]
pm_vals = [exact_farkas_Pm_etaC(m) for m in range(1, 9)]
assert pm_vals == [0] * 8
record("C7", f"Calibration CY3(X_5^3)={cal_cy3}; exact linear algebra mod 10^9+7 certifies P_1..P_8(Y_eta) = {pm_vals}")

# ==============================================================================
# [C8] VERIFY EVERY EXPLICIT ##-EDGE IN SECTION 3.3 COVERING ALL 7 ORBITS O1..O7
# ==============================================================================
O = {
    1: (1, 4, 5, 13, 33, 37, 41, 42),
    2: (1, 5, 12, 13, 33, 34, 37, 41),
    3: (1, 5, 13, 22, 24, 33, 37, 41),
    4: (1, 5, 8, 9, 33, 37, 41, 42),
    5: (1, 5, 9, 24, 26, 33, 37, 41),
    6: (1, 5, 9, 16, 29, 33, 41, 42),
    7: (1, 6, 17, 23, 26, 28, 36, 39),
}
comp1_edges = [
    (6, 4, (16, 29), (8, 15, 28, 37)),
    (4, 5, (8, 42), (2, 24, 26, 36)),
    (4, 1, (8, 9), (4, 13, 35, 36)),
    (1, 2, (4, 42), (2, 12, 34, 40)),
    (1, 3, (4, 42), (2, 22, 24, 40)),
]
reached = {6}
for src_i, dst_i, (cu, cv), gam in comp1_edges:
    assert src_i in reached
    res = verify_double_hash(O[src_i], gam, cu, cv, 44)
    assert res == O[dst_i]
    reached.add(dst_i)

# Edge 6: alpha_tgt (Level B6) -> O7
alpha_tgt = (1, 10, 17, 23, 24, 26, 36, 39)
assert is_hodge(alpha_tgt, 44)
# Verify explicit Level B6 decomposition of alpha_tgt & Level B decomposition of its B_44^4 factor
d1_b6, d2_b6 = (1, 23, 24, 40), (4, 10, 17, 26, 36, 39)
assert is_hodge(d1_b6, 44) and is_hodge(d2_b6, 44)
c_b6 = Counter(d1_b6 + d2_b6)
c_b6[40] -= 1
c_b6[4] -= 1
assert tuple(sorted(c_b6.elements())) == alpha_tgt
assert is_hodge((10, 17, 22, 39), 44) and is_hodge((4, 22, 26, 36), 44)
assert verify_double_hash(alpha_tgt, (6, 20, 28, 34), 10, 24, 44) == O[7]
reached.add(7)
assert reached == {1, 2, 3, 4, 5, 6, 7} and sorted(O.values()) == open44
record("C8", "All 6 explicit t=1 ##-edges verified; all 7 orbits O1..O7 reached (O1..O6 from O6, O7 from B6 alpha_tgt)")

# ==============================================================================
# FINAL CHECKLIST
# ==============================================================================
print("\n" + "=" * 78)
print(f"CERTIFICATION CHECKLIST ({len(checklist)}/8 PASSED, elapsed {time.time() - t0:.2f}s)")
print("=" * 78)
for code, desc in checklist:
    print(f"  [PASS] {code}: {desc}")
