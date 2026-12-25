// Engine B for Erdos #1107: COMPLETELY INDEPENDENT generator & bitset sweep!
// Uses independent prime-power factor expansion (iterative product queue, NOT DFS!),
// reverse summand application order, different block size (3 MB), and 2-thread interleaved blocks!
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <thread>
#include <vector>

using u32 = uint32_t;
using u64 = uint64_t;
using u128 = __uint128_t;

static inline u64 splitmix64(u64 x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static std::vector<u64> gen_rfull_iterative(int r, u64 X) {
    // Iterative prime-by-prime expansion of r-full numbers <= X
    u64 plim = 2;
    while (true) {
        u128 v = 1;
        for (int i = 0; i < r; ++i) {
            v *= (plim + 1);
            if (v > X) break;
        }
        if (v > X) break;
        plim++;
    }
    std::vector<uint8_t> comp(plim + 1, 0);
    std::vector<u64> primes;
    for (u64 i = 2; i <= plim; ++i) {
        if (!comp[i]) {
            primes.push_back(i);
            for (u64 j = i * i; j <= plim; j += i) comp[j] = 1;
        }
    }
    std::vector<u64> cur = {1};
    for (u64 p : primes) {
        u128 pr = 1;
        for (int i = 0; i < r; ++i) pr *= p;
        size_t sz = cur.size();
        for (size_t i = 0; i < sz; ++i) {
            u64 base = cur[i];
            u128 v = (u128)base * pr;
            while (v <= X) {
                cur.push_back((u64)v);
                v *= p;
            }
        }
    }
    std::sort(cur.begin(), cur.end());
    return cur;
}

static inline void or_shift_block(u64* __restrict dst, const u64* __restrict S,
                                  u64 word_lo, u64 len_words, u64 shift) {
    u64 bit_lo = word_lo << 6;
    u64 bit_hi = (word_lo + len_words) << 6;
    if (shift >= bit_hi) return;
    u64 start_j = 0;
    if (shift > bit_lo) {
        u64 rel = shift - bit_lo;
        u64 dst_w = rel >> 6;
        u32 dst_b = (u32)(rel & 63);
        if (dst_w >= len_words) return;
        dst[dst_w] |= (S[0] << dst_b);
        start_j = dst_w + 1;
        if (start_j >= len_words) return;
    }
    u64 src_bit = ((word_lo + start_j) << 6) - shift;
    u64 sw = src_bit >> 6;
    u32 sb = (u32)(src_bit & 63);
    u64 rem = len_words - start_j;
    u64* dp = dst + start_j;
    const u64* sp = S + sw;
    if (sb == 0) {
        for (u64 k = 0; k < rem; ++k) dp[k] |= sp[k];
    } else {
        u32 rsb = 64 - sb;
        for (u64 k = 0; k < rem; ++k) dp[k] |= (sp[k] >> sb) | (sp[k + 1] << rsb);
    }
}

int main(int argc, char** argv) {
    if (argc < 3) {
        std::fprintf(stderr, "Usage: %s r X [checkpoint_X ...]\n", argv[0]);
        return 1;
    }
    int r = std::atoi(argv[1]);
    u64 X = std::strtoull(argv[2], nullptr, 10);
    std::vector<u64> ckpts;
    for (int i = 3; i < argc; ++i) ckpts.push_back(std::strtoull(argv[i], nullptr, 10));
    ckpts.push_back(X);
    std::sort(ckpts.begin(), ckpts.end());
    ckpts.erase(std::unique(ckpts.begin(), ckpts.end()), ckpts.end());

    auto t0 = std::chrono::steady_clock::now();
    auto A = gen_rfull_iterative(r, X);
    // Reverse order of A for independent summand accumulation order
    std::vector<u64> A_rev(A.rbegin(), A.rend());

    u64 nwords = (X + 64) / 64 + 2;
    std::vector<u64> S(nwords, 0);
    S[0] = 1ULL;

    static constexpr u64 BLK_WORDS = 393216ULL; // 3 MB scratch (different from Engine A!)
    std::vector<u64> tmp(BLK_WORDS);

    for (int layer = 1; layer <= r + 1; ++layer) {
        u64 w_end = (X >> 6) + 1;
        for (u64 w1 = w_end; w1 > 0; ) {
            u64 w0 = (w1 > BLK_WORDS) ? (w1 - BLK_WORDS) : 0;
            u64 len = w1 - w0;
            std::memcpy(tmp.data(), S.data() + w0, len * sizeof(u64));
            u64 mid = (len * 3) / 7; // asymmetric thread split!
            auto work = [&](u64 off, u64 cnt) {
                if (cnt == 0) return;
                u64* dst = tmp.data() + off;
                u64 wlo = w0 + off;
                u64 max_b = (wlo + cnt) << 6;
                for (u64 a : A_rev) {
                    if (a >= max_b) continue;
                    or_shift_block(dst, S.data(), wlo, cnt, a);
                }
            };
            std::thread t1(work, 0, mid);
            std::thread t2(work, mid, len - mid);
            t1.join(); t2.join();
            std::memcpy(S.data() + w0, tmp.data(), len * sizeof(u64));
            w1 = w0;
        }
        u64 last_w = X >> 6;
        u32 last_b = (u32)(X & 63);
        if (last_b < 63) S[last_w] &= ((1ULL << (last_b + 1)) - 1ULL);

        u64 cov = 0, lmiss = 0;
        for (u64 w = 0; w <= last_w; ++w) {
            u64 v = S[w];
            cov += __builtin_popcountll(v);
            u64 vm = (w == last_w) ? ((last_b == 63) ? ~0ULL : ((1ULL << (last_b + 1)) - 1ULL)) : ~0ULL;
            if (w == 0) vm &= ~1ULL;
            u64 inv = (~v) & vm;
            if (inv) lmiss = (w << 6) + (63 - __builtin_clzll(inv));
        }
        std::printf("B_LAYER r=%d layer=%d X=%llu misses=%llu last_miss=%llu\n",
                    r, layer, (unsigned long long)X,
                    (unsigned long long)(X - (cov - 1)), (unsigned long long)lmiss);
    }

    for (u64 C : ckpts) {
        if (C > X) continue;
        u64 lw = C >> 6;
        u32 lb = (u32)(C & 63);
        u64 cov = 0, lmiss = 0, xh = 0, sh = 0;
        for (u64 w = 0; w <= lw; ++w) {
            u64 v = S[w];
            u64 vm = (w == lw) ? ((lb == 63) ? ~0ULL : ((1ULL << (lb + 1)) - 1ULL)) : ~0ULL;
            u64 vw = v & vm;
            cov += __builtin_popcountll(vw);
            u64 h = splitmix64(w ^ (vw * 0x9e3779b97f4a7c15ULL));
            xh ^= h; sh += h;
            u64 vm2 = (w == 0) ? (vm & ~1ULL) : vm;
            u64 inv = (~v) & vm2;
            if (inv) lmiss = (w << 6) + (63 - __builtin_clzll(inv));
        }
        std::printf("B_CKPT r=%d C=%llu misses=%llu last_miss=%llu XOR=%016llx SUM=%016llx\n",
                    r, (unsigned long long)C, (unsigned long long)(C - (cov - 1)),
                    (unsigned long long)lmiss, (unsigned long long)xh, (unsigned long long)sh);
    }
    auto t1 = std::chrono::steady_clock::now();
    std::printf("ENGINE=B r=%d X=%llu |A|=%zu total_s=%.3f\n",
                r, (unsigned long long)X, A.size(),
                std::chrono::duration<double>(t1 - t0).count());
    return 0;
}
