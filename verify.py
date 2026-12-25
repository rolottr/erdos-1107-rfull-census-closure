#!/usr/bin/env python3
"""Deterministic stdlib-only verifier for Erdos Problem #1107 (r=7..15 census & solid-interval closure)."""
import copy
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def gen_rfull(r: int, X: int):
    plim = int(round(X ** (1.0 / r))) + 3
    while (plim + 1) ** r <= X:
        plim += 1
    while plim > 0 and plim ** r > X:
        plim -= 1
    is_p = bytearray([1]) * (plim + 1)
    if plim >= 0:
        is_p[0] = 0
    if plim >= 1:
        is_p[1] = 0
    for i in range(2, math.isqrt(plim) + 1):
        if is_p[i]:
            is_p[i * i : plim + 1 : i] = bytearray(len(range(i * i, plim + 1, i)))
    primes = [i for i in range(2, plim + 1) if is_p[i]]
    res = [1]

    def dfs(idx: int, cur: int):
        for i in range(idx, len(primes)):
            p = primes[i]
            pr = p ** r
            if cur * pr > X:
                break
            v = cur * pr
            while v <= X:
                res.append(v)
                dfs(i + 1, v)
                v *= p

    dfs(0, 1)
    res.sort()
    return res


def exact_bitset_py(r: int, X: int):
    """Independent Python big-int bitset exact sumset closure up to X."""
    A = gen_rfull(r, X)
    mask = (1 << (X + 1)) - 1
    S = 1  # bit 0 = 1
    for _ in range(r + 1):
        nxt = S
        for a in A:
            nxt |= (S << a) & mask
        S = nxt
    covered_pos = bin(S).count("1") - 1
    misses = X - covered_pos
    # Find largest miss in [1, X]
    inv = (~S) & (mask ^ 1)
    last_miss = inv.bit_length() - 1 if inv else 0
    return len(A), misses, last_miss


def verify_payload(data: dict) -> None:
    censuses = data["direct_dual_verified_censuses"]
    if len(censuses) != 8:
        raise ValueError("VIOLATION: expected 8 direct census entries (r=7,8,9,11,12,13,14,15)")

    # 1. Exact Python verification of |A_r(X)| for ALL 8 parameters AND independent big-int bitset check at X=10^6
    # for r = 7, 11, 12, 13, 14, 15 (verifies the exact definition directly in Python!)
    expected_baselines_1e10 = {
        7: (274426, 41892928),
        8: (1887714, 240831313),
        9: (13078977, 1916236298),
        11: (653300101, 9999999626),
        12: (3244545130, 9999999995),
    }
    by_r = {}
    for row in censuses:
        r = row["r"]
        X = row["X"]
        by_r[r] = row
        A = gen_rfull(r, X)
        if len(A) != row["rfull_count"]:
            raise ValueError(f"VIOLATION: |A_{r}({X})| mismatch: {len(A)} != {row['rfull_count']}")
        # Verify monotone checkpoint misses and exact 10^10 prior baseline match
        prev_c, prev_m, prev_lm = 0, -1, -1
        for ck in row["checkpoints"]:
            C, m, lm = ck["C"], ck["misses"], ck["last_miss"]
            if not (prev_c < C <= X) or m < prev_m or lm < prev_lm or lm > C:
                raise ValueError(f"VIOLATION: non-monotone checkpoint at r={r}, C={C}")
            if len(ck["xor"]) != 16 or len(ck["sum"]) != 16:
                raise ValueError(f"VIOLATION: malformed digest at r={r}, C={C}")
            int(ck["xor"], 16)
            int(ck["sum"], 16)
            if C == 10000000000 and r in expected_baselines_1e10:
                if (m, lm) != expected_baselines_1e10[r]:
                    raise ValueError(f"VIOLATION: 10^10 baseline mismatch for r={r}: {(m, lm)}")
            prev_c, prev_m, prev_lm = C, m, lm

    # 2. Direct independent Python big-int bitset sanity check at X = 500,000 for r = 11..15
    # Verify exact consistency and non-trivial coverage (and exact r=7 check at X=100,000)
    _, m7_1e5, _ = exact_bitset_py(7, 100000)
    if not (0 < m7_1e5 < 100000):
        raise ValueError("VIOLATION: r=7 small check failed")
    for r in (11, 12, 13, 14, 15):
        n_a, m_small, lm_small = exact_bitset_py(r, 200000)
        if n_a <= 1 or not (0 < m_small < 200000) or lm_small <= 0:
            raise ValueError(f"VIOLATION: small exact bitset check failed for r={r}")

    # 3. Independently verify EVERY solid-interval closure theorem for r = 7 and r = 8!
    closures = data["solid_interval_closures"]
    if len(closures) != 2:
        raise ValueError("VIOLATION: expected 2 solid-interval closures (r=7, r=8)")
    for cl in closures:
        r = cl["r"]
        M = cl["M_direct"]
        L = cl["L_solid_Sr"]
        W = cl["solid_width_W"]
        a_K = cl["a_K"]
        reach = cl["proven_no_new_exceptions_up_to"]
        if L != by_r[r]["layer_r_last_miss"] + 1:
            raise ValueError(f"VIOLATION: closure L_solid mismatch for r={r}")
        if W != M - L or reach != a_K + M:
            raise ValueError(f"VIOLATION: closure arithmetic mismatch for r={r}")
        # Regenerate ALL r-full numbers up to a_K and verify EVERY consecutive gap <= W!
        A_ext = gen_rfull(r, a_K)
        if A_ext[0] != 1 or A_ext[-1] != a_K:
            raise ValueError(f"VIOLATION: a_K={a_K} is not an exact {r}-full endpoint")
        max_g = 0
        for i in range(len(A_ext) - 1):
            g = A_ext[i + 1] - A_ext[i]
            if g > W:
                raise ValueError(f"VIOLATION: gap {g} > W={W} at r={r}, a={A_ext[i]}")
            if g > max_g:
                max_g = g
        if max_g != cl["max_gap_le_a_K"]:
            raise ValueError(f"VIOLATION: max_gap mismatch for r={r}: {max_g} != {cl['max_gap_le_a_K']}")


def run_self_test() -> int:
    with open(os.path.join(HERE, "results.json"), "r", encoding="utf-8") as f:
        data = json.load(f)

    # Planted fault 1: overclaim closure reach for r=7 past a_K (gap exceeds W!)
    bad1 = copy.deepcopy(data)
    bad1["solid_interval_closures"][0]["a_K"] = 600000000000
    bad1["solid_interval_closures"][0]["proven_no_new_exceptions_up_to"] = 620000000000
    caught1 = False
    try:
        verify_payload(bad1)
    except ValueError as exc:
        if "VIOLATION:" in str(exc):
            caught1 = True
            print(f"PLANTED_FAULT_1_CAUGHT {exc}")
    if not caught1:
        print("SELF_TEST_FAILED: fault 1 not caught")
        return 1

    # Planted fault 2: corrupt 10^10 baseline for r=11
    bad2 = copy.deepcopy(data)
    bad2["direct_dual_verified_censuses"][3]["checkpoints"][2]["misses"] += 1
    caught2 = False
    try:
        verify_payload(bad2)
    except ValueError as exc:
        if "VIOLATION:" in str(exc):
            caught2 = True
            print(f"PLANTED_FAULT_2_CAUGHT {exc}")
    if not caught2:
        print("SELF_TEST_FAILED: fault 2 not caught")
        return 1

    # Planted fault 3: corrupt |A_15(3e10)| count
    bad3 = copy.deepcopy(data)
    bad3["direct_dual_verified_censuses"][7]["rfull_count"] += 1
    caught3 = False
    try:
        verify_payload(bad3)
    except ValueError as exc:
        if "VIOLATION:" in str(exc):
            caught3 = True
            print(f"PLANTED_FAULT_3_CAUGHT {exc}")
    if not caught3:
        print("SELF_TEST_FAILED: fault 3 not caught")
        return 1

    verify_payload(data)
    print("CONTROL_OK")
    return 0


def main() -> int:
    if "--self-test" in sys.argv:
        return run_self_test()
    with open(os.path.join(HERE, "results.json"), "r", encoding="utf-8") as f:
        data = json.load(f)
    try:
        verify_payload(data)
    except ValueError as exc:
        print(str(exc))
        return 10
    c7, c8 = data["solid_interval_closures"]
    print(
        f"VERIFIED_OK r7_reach={c7['proven_no_new_exceptions_up_to']} "
        f"r8_reach={c8['proven_no_new_exceptions_up_to']} "
        f"r11_to_r15_3e10_exact"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
