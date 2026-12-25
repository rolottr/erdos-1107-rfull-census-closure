# Erdős Problem #1107 — Dual-Verified $r$-Full Sumset Census ($r = 11\dots 15$ to $3 \cdot 10^{10}$) and Solid-Interval Closure ($r = 7, 8$ to $4.9 \cdot 10^{11}$)

**Partial finite computational result.** Erdős Problem #1107 asks whether, for every $r \ge 2$, every sufficiently large integer is a sum of at most $r + 1$ $r$-powerful ($r$-full) integers (positive integers in which every prime factor occurs with exponent $\ge r$, with $1$ included and repetitions allowed). Settled for $r = 2$ (Heath-Brown); open for all $r \ge 3$.

This repository advances the finite computational frontier on two axes simultaneously, with **100% bit-for-bit dual-engine verification across every parameter and range**:
1. **3× Range Extension for $r = 11, 12$ + Three Brand-New Parameters $r = 13, 14, 15$ up to $3 \cdot 10^{10}$:** Extends the prior $10^{10}$ single-engine census for $r = 11, 12$ (`davidbp87-droid/erdos-1107-r11-r12-census-1e10`, Dec 2026) by **3×** (reproducing all $10^8, 10^9, 10^{10}$ checkpoints identically) and establishes the first dual-verified exact miss censuses for **$r = 13, 14, 15$** through $3 \cdot 10^{10}$.
2. **Elementary Solid-Interval Closure for $r = 7$ and $r = 8$:** Extends the zero-new-exception frontier of `pt3yxf` ($4 \cdot 10^{10}$, Dec 2026) by **9.32×** for $r = 7$ (to **`372,638,738,432`**) and **4.12×** for $r = 8$ (to **`164,627,327,488`**), proving that no exception exists beyond `41,892,928` (for $r=7$) or `240,831,313` (for $r=8$) up to those bounds.

Erdős Problem #1107 remains open for all $r \ge 3$; no asymptotic claim is made.

## 1. Exact Dual-Verified Miss Census for $r = 11, 12, 13, 14, 15$ to $X = 3 \cdot 10^{10}$

| $r$ | $|A_r(3\cdot 10^{10})|$ | Misses $\le 10^8$ | Misses $\le 10^9$ | Misses $\le 10^{10}$ | **Misses $\le 3\cdot 10^{10}$** | **Largest miss $\le 3\cdot 10^{10}$** | Shared `XOR` at $3\cdot 10^{10}$ |
|---:|---:|---:|---:|---:|---:|---:|:---|
| `11` | `61` | `79,582,917` | `412,557,594` | `653,300,101` | **`655,011,983`** | **`29,999,862,642`** | `d62949fc66d9a79d` |
| `12` | `46` | `92,498,233` | `724,186,565` | `3,244,545,130` | **`4,071,307,740`** | **`29,999,999,993`** | `12b4b0a45351b963` |
| **`13`** | **`36`** | **`97,805,813`** | **`913,953,445`** | **`7,005,509,981`** | **`14,573,107,791`** | **`30,000,000,000`** | `a4446c6112aec2b1` |
| **`14`** | **`31`** | **`99,458,885`** | **`971,660,451`** | **`9,062,478,524`** | **`23,863,202,075`** | **`30,000,000,000`** | `08c9c9d6a28a7b5b` |
| **`15`** | **`28`** | **`99,872,685`** | **`992,581,795`** | **`9,671,400,094`** | **`28,288,980,685`** | **`29,999,999,999`** | `65ab4d9bbc2d2cbc` |

*(For $r = 11$, only `1,711,882` new misses occur across the entire $2 \cdot 10^{10}$ interval $(10^{10}, 3 \cdot 10^{10}]$, showing rapid decay toward eventual coverage.)*

## 2. Elementary Solid-Interval Closure Theorem for $r = 7$ and $r = 8$

**Lemma (Solid-Interval Closure).** Let $S_r$ be the set of integers representable as a sum of at most $r$ $r$-full numbers, and let $1 = a_1 < a_2 < \dots < a_K$ be all consecutive $r$-full numbers up to $a_K$. If $[L, M] \subseteq S_r$ (width $W = M - L$) and $\max_{1 \le i < K} (a_{i+1} - a_i) \le W$, then every integer $n \in [L, a_K + M]$ lies in $S_{r+1} = S_r \cup (S_r + A_r)$.

*Proof.* For any $n \in (M, a_K + M]$, let $i$ be maximal with $a_i \le n - L$. If $i = K$, then $L \le n - a_K \le M$. If $i < K$, maximality gives $a_{i+1} > n - L$, so $L \le n - a_i < L + (a_{i+1} - a_i) \le L + W = M$. In both cases $n - a_i \in [L, M] \subseteq S_r$, hence $n = a_i + (n - a_i) \in S_{r+1}$. $\square$

Applying our dual-verified exact layer-$r$ bitset computations at $M = 2 \cdot 10^{10}$ (which also reproduce all `pt3yxf` counts for $r = 7, 8, 9$ identically: `274,426`, `1,887,714`, `13,078,977`):

| $r$ | Exact solid interval $[L, M] \subseteq S_r$ | Width $W = M - L$ | Max consecutive $r$-full $a_K$ with gaps $\le W$ | **Proven zero new exceptions up to $a_K + M$** | Factor vs `pt3yxf` ($4\cdot 10^{10}$) |
|---:|---|---:|---:|---:|---:|
| `7` | `[2,661,542,162, 20,000,000,000]` | `17,338,457,838` | `352,638,738,432` | **`372,638,738,432`** | **`9.32×`** |
| `8` | `[13,735,521,361, 20,000,000,000]` | `6,264,478,639` | `144,627,327,488` | **`164,627,327,488`** | **`4.12×`** |

## Dual Independent Verification

Two independently written C++20 single-bitset backward in-place block-OR engines ran over all 8 parameters ($r = 7, 8, 9$ to $2 \cdot 10^{10}$; $r = 11, 12, 13, 14, 15$ to $3 \cdot 10^{10}$) and agreed bit-for-bit on every layer count, every checkpoint, every `last_miss`, and every `splitmix64` `XOR`/`SUM` digest over all bitset words:
- `engine_a.cpp`: Recursive prime-exponent DFS generator, ascending summand order, 4 MB backward block-OR, symmetric 2-thread split.
- `engine_b.cpp`: Iterative prime-by-prime product generator, reversed summand order, 3 MB backward block-OR, asymmetric 3:4 thread split.

## Reproduce & Verify

Fast deterministic verification (Python 3.9+ stdlib only, `< 2s` — independently regenerates every $|A_r(X)|$, verifies every solid-interval closure gap up to $a_K$, runs independent Python big-int bitset checks, and checks planted faults):
```sh
python3 verify.py
python3 verify.py --self-test
```

Full C++20 dual-engine recomputation (`~35–65s` per `(engine, r)`, `< 4 GB` RAM):
```sh
g++ -O3 -march=native -pthread -std=c++20 engine_a.cpp -o engine_a
g++ -O3 -march=native -pthread -std=c++20 engine_b.cpp -o engine_b
./engine_a 13 30000000000 100000000 1000000000 10000000000
./engine_b 13 30000000000 100000000 1000000000 10000000000
```

## Acknowledgments
Builds on and validates against `pt3yxf` ($r=7..10$ to $4 \cdot 10^{10}$, Dec 2026), David Balsa's $r=11, 12$ census to $10^{10}$ (`davidbp87-droid/erdos-1107-r11-r12-census-1e10`, Dec 2026), and OEIS `A392342`, `A392343`, `A401477`, `A401478`.
