#!/usr/bin/env python3
"""
fermat_indecomp.py
Exhaustive enumeration of primitive pair-free Hodge characters in B_d^{2m}
for Fermat fourfolds (n=4, 3 <= d <= 60) and sixfolds (n=6, 3 <= d <= 30 plus d=44),
classified against proved algebraicity criteria A, B, C, D, E (no hard-coded data).
"""
import math
import time
from collections import defaultdict
from itertools import combinations


def gcd_list(vals):
    g = 0
    for v in vals:
        g = math.gcd(g, v)
    return g


def units_and_half(d):
    units = [t for t in range(1, d) if math.gcd(t, d) == 1]
    half = [t for t in units if 2 * t < d]
    return units, half


def is_hodge(alpha, d, half):
    target = (len(alpha) // 2) * d
    for t in half:
        s = 0
        for a in alpha:
            s += (t * a) % d
        if s != target:
            return False
    return True


def canon_orbit(alpha, d, units):
    best = None
    for t in units:
        cur = tuple(sorted((t * a) % d for a in alpha))
        if best is None or cur < best:
            best = cur
    return best


def gen_pair_free_tuples(d, k):
    """Yield all non-decreasing k-tuples in {1..d-1} with no pair summing to d."""
    half_d = d // 2
    even_d = (d % 2 == 0)

    def rec(start, left, chosen):
        if left == 0:
            yield tuple(chosen)
            return
        for a in range(start, d):
            # forbid a + x == d for any already chosen x
            bad = False
            for x in chosen:
                if x + a == d:
                    bad = True
                    break
            if bad:
                continue
            # if even_d and a == half_d, we may pick it at most once (handled by x+a==d)
            chosen.append(a)
            rec_gen = rec(a, left - 1, chosen)
            for tup in rec_gen:
                yield tup
            chosen.pop()

    # Faster explicit loops for k=3 and k=4
    if k == 3:
        for a in range(1, d):
            for b in range(a, d):
                if a + b == d:
                    continue
                for c in range(b, d):
                    if a + c == d or b + c == d:
                        continue
                    yield (a, b, c)
    elif k == 4:
        for a in range(1, d):
            for b in range(a, d):
                if a + b == d:
                    continue
                for c in range(b, d):
                    if a + c == d or b + c == d:
                        continue
                    for e in range(c, d):
                        if a + e == d or b + e == d or c + e == d:
                            continue
                        yield (a, b, c, e)
    else:
        for tup in rec(1, k, []):
            yield tup


def enumerate_pair_free_orbits(d, N, skip_direct_B2_split=False):
    """
    Meet-in-the-middle exact enumeration of all primitive pair-free orbits in B_d^{N-2}.
    When N=8 and skip_direct_B2_split=True, skips the bucket v=(2d,...,2d)
    whose combinations all lie in B_d^2 * B_d^2 (automatically Level A6 algebraic).
    """
    k = N // 2
    target = k * d
    units, half = units_and_half(d)
    nh = len(half)
    mul = [[(t * a) % d for a in range(d)] for t in half]

    buckets = defaultdict(list)
    for tup in gen_pair_free_tuples(d, k):
        v = tuple(sum(row[a] for a in tup) for row in mul)
        buckets[v].append(tup)

    direct_B2_key = tuple([2 * d] * nh)
    skipped_B2_bucket = 0
    seen_prim = set()
    seen_imprim = set()

    for v, list1 in buckets.items():
        comp = tuple(target - x for x in v)
        if comp not in buckets or v > comp:
            continue
        if skip_direct_B2_split and N == 8 and v == direct_B2_key:
            skipped_B2_bucket = len(list1)
            continue
        list2 = buckets[comp]
        same = (v == comp)
        n1 = len(list1)
        n2 = len(list2)
        for i in range(n1):
            t1 = list1[i]
            j_start = i if same else 0
            for j in range(j_start, n2):
                t2 = list2[j]
                # check no cross-pair
                cross = False
                for x in t1:
                    for y in t2:
                        if x + y == d:
                            cross = True
                            break
                    if cross:
                        break
                if cross:
                    continue
                alpha = tuple(sorted(t1 + t2))
                orb = canon_orbit(alpha, d, units)
                if gcd_list(orb + (d,)) == 1:
                    seen_prim.add(orb)
                else:
                    seen_imprim.add(orb)

    return sorted(seen_prim), len(seen_imprim), skipped_B2_bucket


# ---- Fourfold (N=6) algebraicity criteria ----

def passes_A4(alpha, d):
    """Level A: 3+3 zero-sum triple."""
    for i, j, k in combinations(range(6), 3):
        if (alpha[i] + alpha[j] + alpha[k]) % d == 0:
            return True
    return False


def passes_B4(alpha, d, half):
    """Level B: Shioda #-product from B_d^2 x B_d^2 -> X_d^4."""
    for j in range(1, 6):
        for k in range(j + 1, 6):
            s = (alpha[0] + alpha[j] + alpha[k]) % d
            if s != 0:
                c = d - s
                if is_hodge((alpha[0], alpha[j], alpha[k], c), d, half):
                    return True
    return False


def passes_C4(alpha, d, half):
    """Level C: Iterated #-product from (X_d^1)^4 (pairing into two (1,1) classes)."""
    idx = [0, 1, 2, 3, 4, 5]
    for p1 in combinations(idx, 2):
        rem1 = [x for x in idx if x not in p1]
        for p2 in combinations(rem1, 2):
            if p1[0] > p2[0]:
                continue
            rem2 = [x for x in rem1 if x not in p2]
            a0, a1 = alpha[p1[0]], alpha[p1[1]]
            a3, a4 = alpha[p2[0]], alpha[p2[1]]
            e1 = (-(a0 + a1)) % d
            e2 = (-(a3 + a4)) % d
            if e1 == 0 or e2 == 0:
                continue
            # check third coordinate c != 0 for either choice from rem2
            c1 = (-(a0 + a1 + alpha[rem2[0]])) % d
            c2 = (-(a0 + a1 + alpha[rem2[1]])) % d
            if c1 == 0 and c2 == 0:
                continue
            if is_hodge((a0, a1, e1, a3, a4, e2), d, half):
                return True
    return False


def aoki_r_orbits(d, r, units):
    """Canonical orbits of Aoki's r-distribution relation (r odd, r | d)."""
    if d % r != 0:
        return set()
    step = d // r
    out = set()
    for a in range(1, step):
        last = (d - r * a) % d
        if last == 0:
            continue
        tup = tuple(sorted([a + j * step for j in range(r)] + [last]))
        # ensure pair-free and primitive
        if any(tup[i] + tup[j] == d for i in range(r + 1) for j in range(i + 1, r + 1)):
            continue
        if gcd_list(tup + (d,)) == 1:
            out.add(canon_orbit(tup, d, units))
    return out


def passes_E4(alpha, d):
    """Level E: Smooth Klein/Fermat cubic-fourfold dominance (-2*alpha == alpha as multisets)."""
    return sorted((-2 * a) % d for a in alpha) == list(alpha)


# ---- Sixfold (N=8) algebraicity criteria ----

def passes_A6(alpha, d, half):
    """Level A6: 4+4 split in B_d^2 * B_d^2."""
    for comb in combinations(range(1, 8), 3):
        sub = (alpha[0], alpha[comb[0]], alpha[comb[1]], alpha[comb[2]])
        if is_hodge(sub, d, half):
            return True
    return False


def passes_B6(alpha, d, half):
    """Level B6: Shioda #-product B_d^2 # B_d^4 (3+5 split with (alpha_I, c) in B_d^2)."""
    for comb in combinations(range(8), 3):
        s = sum(alpha[i] for i in comb) % d
        if s == 0:
            continue
        c = d - s
        if is_hodge((alpha[comb[0]], alpha[comb[1]], alpha[comb[2]], c), d, half):
            return True
    return False


def passes_weak_join6(alpha, d):
    """Check if any 3-subset or 4-subset sums to 0 mod d (3+5 or transcendental 4+4)."""
    for r in (3, 4):
        for comb in combinations(range(8), r):
            if sum(alpha[i] for i in comb) % d == 0:
                return r
    return 0


def run_fourfolds(d_max=60):
    print("=" * 78)
    print(f"PART 1A: FERMAT FOURFOLDS X_d^4 (n=4, N=6), 3 <= d <= {d_max}")
    print("=" * 78)
    print(f"{'d':>3} {'primPF':>6} {'!A':>4} {'!AB':>4} {'!ABC':>5} {'!ABCD':>6} {'!ABCDE':>7}  sample survivors")
    print("-" * 78)

    first_fail = {}
    survivors_by_d = {}

    for d in range(3, d_max + 1):
        units, half = units_and_half(d)
        orbs, n_imp, _ = enumerate_pair_free_orbits(d, 6)
        aoki5 = aoki_r_orbits(d, 5, units)

        fail_A = []
        fail_AB = []
        fail_ABC = []
        fail_ABCD = []
        fail_ABCDE = []

        for alpha in orbs:
            if not passes_A4(alpha, d):
                fail_A.append(alpha)
                if not passes_B4(alpha, d, half):
                    fail_AB.append(alpha)
                    if not passes_C4(alpha, d, half):
                        fail_ABC.append(alpha)
                        if alpha not in aoki5:
                            fail_ABCD.append(alpha)
                            if not passes_E4(alpha, d):
                                fail_ABCDE.append(alpha)

        for label, lst in [
            ("A", fail_A), ("AB", fail_AB), ("ABC", fail_ABC),
            ("ABCD", fail_ABCD), ("ABCDE", fail_ABCDE),
        ]:
            if lst and label not in first_fail:
                first_fail[label] = (d, lst)

        if fail_A or d in (12, 21, 25, 33, 44):
            sample = ""
            if fail_ABCDE:
                sample = f"!ABCDE: {fail_ABCDE[0]}"
            elif fail_ABCD:
                sample = f"!ABCD(pass E): {fail_ABCD[0]}"
            elif fail_ABC:
                sample = f"!ABC(pass D): {fail_ABC[0]}"
            elif fail_A:
                sample = f"!A(pass B/C): {fail_A[0]}"
            else:
                sample = "(all pass A)"
            print(f"{d:3d} {len(orbs):6d} {len(fail_A):4d} {len(fail_AB):4d} "
                  f"{len(fail_ABC):5d} {len(fail_ABCD):6d} {len(fail_ABCDE):7d}  {sample}")
        if fail_ABC:
            survivors_by_d[d] = (fail_ABC, fail_ABCD, fail_ABCDE)

    print("\n--- Smallest d failing each fourfold criterion ---")
    for label in ("A", "AB", "ABC", "ABCD", "ABCDE"):
        if label in first_fail:
            d0, lst = first_fail[label]
            print(f"  First failing {label:5s}: d = {d0} ({len(lst)} orbit(s)): {lst}")
        else:
            print(f"  First failing {label:5s}: NONE for d <= {d_max}")

    print("\n--- All fourfold orbits surviving A+B+C (up to S_6 x (Z/d)*) ---")
    for d, (fABC, fABCD, fABCDE) in sorted(survivors_by_d.items()):
        print(f"  d = {d:2d}: !ABC={len(fABC)}, !ABCD={len(fABCD)}, !ABCDE={len(fABCDE)}")
        for a in fABC:
            tags = []
            if a in fABCD:
                tags.append("!D")
            else:
                tags.append("D(Aoki-r5)")
            if a in fABCDE:
                tags.append("!E")
            else:
                tags.append("E(Klein-cubic)")
            print(f"    {a}  [{', '.join(tags)}]")


def run_sixfolds(d_list):
    print("\n" + "=" * 78)
    print(f"PART 1B: FERMAT SIXFOLDS X_d^6 (n=6, N=8), d in {d_list[0]}..{d_list[-2]} and {d_list[-1]}")
    print("=" * 78)
    print(f"{'d':>3} {'primPF*':>7} {'!A6':>5} {'!A6B6':>6} {'!A6B6D6':>8} {'weakJoin':>9}  sample !A6B6D6")
    print("-" * 78)
    first_fail6 = {}

    for d in d_list:
        units, half = units_and_half(d)
        orbs, n_imp, n_skip = enumerate_pair_free_orbits(d, 8, skip_direct_B2_split=True)
        aoki7 = aoki_r_orbits(d, 7, units)

        fail_A6 = []
        fail_AB6 = []
        fail_ABD6 = []
        weak_j = 0
        for alpha in orbs:
            if not passes_A6(alpha, d, half):
                fail_A6.append(alpha)
                if not passes_B6(alpha, d, half):
                    fail_AB6.append(alpha)
                    if alpha not in aoki7:
                        fail_ABD6.append(alpha)
                        if passes_weak_join6(alpha, d):
                            weak_j += 1

        for label, lst in [("A6", fail_A6), ("A6B6", fail_AB6), ("A6B6D6", fail_ABD6)]:
            if lst and label not in first_fail6:
                first_fail6[label] = (d, lst)

        if fail_A6 or d in (12, 15, 21, 25, 28, 44):
            sample = str(fail_ABD6[0]) if fail_ABD6 else (
                f"pass D6: {fail_AB6[0]}" if fail_AB6 else "(all pass A6/B6)")
            print(f"{d:3d} {len(orbs):7d} {len(fail_A6):5d} {len(fail_AB6):6d} "
                  f"{len(fail_ABD6):8d} {weak_j:9d}  {sample}")

    print("\n--- Smallest d failing each sixfold criterion ---")
    for label in ("A6", "A6B6", "A6B6D6"):
        if label in first_fail6:
            d0, lst = first_fail6[label]
            print(f"  First failing {label:6s}: d = {d0} ({len(lst)} orbit(s)): {lst[:5]}")
        else:
            print(f"  First failing {label:6s}: NONE in scanned list")


if __name__ == "__main__":
    t0 = time.time()
    run_fourfolds(60)
    run_sixfolds(list(range(3, 31)) + [44])
    print(f"\nElapsed: {time.time() - t0:.2f}s")
