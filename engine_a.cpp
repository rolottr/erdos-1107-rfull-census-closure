// Engine A for Erdos #1107: sums of at most r+1 r-powerful (r-full) numbers.
// Prime-exponent DFS generator + single-bitset backward in-place block-OR (2 threads, < 4 GB at 3e10).
// Tracks exact misses, largest miss, solid-interval start for EVERY layer k = 1..r+1,
// plus order-independent splitmix64 XOR/SUM hash over the final covered bitset words!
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

static u128 ipow128(u64 base, int exp) {
    u128 res = 1, b = base;
    for (int i = 0; i < exp; ++i) {
        if (res > (u128(1) << 120) / b) return (u128(1) << 120);
        res *= b;
    }
    return res;
}

static std::vector<u64> gen_rfull_dfs(int r, u64 X) {
    // Largest prime p with p^r <= X
    u64 plim = (u64)std::pow((double)X, 1.0 / r) + 3;
    while (ipow128(plim + 1, r) <= X) ++plim;
    while (plim > 0 && ipow128(plim, r) > X) --plim;

    std::vector<uint8_t> is_c(plim + 1, 0);
    std::vector<u64> primes;
    for (u64 i = 2; i <= plim; ++i) {
        if (!is_c[i]) {
            primes.push_back(i);
            if (i * i <= plim)
                for (u64 j = i * i; j <= plim; j += i) is_c[j] = 1;
        }
    }
    std::vector<u64> res;
    res.push_back(1);
    auto dfs = [&](auto&& self, size_t idx, u64 cur) -> void {
        for (size_t i = idx; i < primes.size(); ++i) {
            u64 p = primes[i];
            u128 pr = ipow128(p, r);
            if ((u128)cur * pr > X) break;
            u128 v = (u128)cur * pr;
            while (v <= X) {
                res.push_back((u64)v);
                self(self, i + 1, (u64)v);
                v *= p;
            }
        }
    };
    dfs(dfs, 0, 1);
    std::sort(res.begin(), res.end());
    return res;
}

// OR dst[0..len-1] (representing bit positions [bit_lo, bit_lo + len*64))
// with S[n - shift], i.e., dst_bit[j] |= S[bit_lo + j - shift]
static inline void or_shift_block(u64* __restrict dst, const u64* __restrict S,
                                  u64 word_lo, u64 len_words, u64 shift) {
    u64 bit_lo = word_lo << 6;
    u64 bit_hi = (word_lo + len_words) << 6;
    if (shift >= bit_hi) return;

    u64 start_j = 0;
    if (shift > bit_lo) {
        // First bit in dst that can receive a 1 is bit (shift - bit_lo)
        u64 rel = shift - bit_lo;
        u64 dst_w = rel >> 6;
        u32 dst_b = (u32)(rel & 63);
        if (dst_w >= len_words) return;
        // For dst_w, bits [dst_b .. 63] come from S[0 .. 63 - dst_b]
        if (dst_b == 0) {
            dst[dst_w] |= S[0];
        } else {
            dst[dst_w] |= (S[0] << dst_b);
        }
        start_j = dst_w + 1;
        if (start_j >= len_words) return;
    }

    // For j >= start_j: bit_lo + j*64 - shift >= 0!
    // Let src_bit = (bit_lo + start_j*64) - shift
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
        for (u64 k = 0; k < rem; ++k) {
            dp[k] |= (sp[k] >> sb) | (sp[k + 1] << rsb);
        }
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
    auto A = gen_rfull_dfs(r, X);
    u64 nwords = (X + 64) / 64 + 2; // bit 0..X inclusive + 1 guard word
    std::vector<u64> S(nwords, 0);
    S[0] = 1ULL; // bit 0 = 1 (represents sum of 0 summands, so layer k = sums of <= k r-full numbers!)

    // Layer-by-layer backward in-place block-OR (2 threads per block)
    static constexpr u64 BLK_WORDS = 1ULL << 19; // 524,288 words = 4 MB scratch
    std::vector<u64> tmp(BLK_WORDS);

    // Track last_miss per layer
    std::vector<u64> layer_last_miss(r + 2, 0);
    std::vector<u64> layer_misses(r + 2, 0);

    for (int layer = 1; layer <= r + 1; ++layer) {
        auto tl0 = std::chrono::steady_clock::now();
        // Sweep blocks from high to low
        u64 w_end = (X >> 6) + 1; // last word containing bit X is X>>6
        for (u64 w1 = w_end; w1 > 0; ) {
            u64 w0 = (w1 > BLK_WORDS) ? (w1 - BLK_WORDS) : 0;
            u64 len = w1 - w0;
            std::memcpy(tmp.data(), S.data() + w0, len * sizeof(u64));

            u64 mid = len / 2;
            auto work = [&](u64 off, u64 cnt) {
                if (cnt == 0) return;
                u64* dst = tmp.data() + off;
                u64 wlo = w0 + off;
                for (u64 a : A) {
                    if (a >= ((wlo + cnt) << 6)) break;
                    or_shift_block(dst, S.data(), wlo, cnt, a);
                }
            };
            std::thread t1(work, 0, mid);
            std::thread t2(work, mid, len - mid);
            t1.join();
            t2.join();

            std::memcpy(S.data() + w0, tmp.data(), len * sizeof(u64));
            w1 = w0;
        }

        // Mask bits > X in last word
        u64 last_w = X >> 6;
        u32 last_b = (u32)(X & 63);
        if (last_b < 63) S[last_w] &= ((1ULL << (last_b + 1)) - 1ULL);

        // Compute misses and last miss for this layer (and checkpoints on final layer)
        u64 cov = 0;
        u64 lmiss = 0;
        for (u64 w = 0; w <= last_w; ++w) {
            u64 v = S[w];
            cov += __builtin_popcountll(v);
            u64 valid_mask = (w == last_w) ? ((last_b == 63) ? ~0ULL : ((1ULL << (last_b + 1)) - 1ULL)) : ~0ULL;
            if (w == 0) valid_mask &= ~1ULL; // ignore bit 0
            u64 inv = (~v) & valid_mask;
            if (inv) {
                int hb = 63 - __builtin_clzll(inv);
                lmiss = (w << 6) + hb;
            }
        }
        // cov includes bit 0, so covered positives in [1, X] = cov - 1
        u64 misses = X - (cov - 1);
        layer_misses[layer] = misses;
        layer_last_miss[layer] = lmiss;
        auto tl1 = std::chrono::steady_clock::now();
        std::printf("A_LAYER r=%d layer=%d X=%llu misses=%llu last_miss=%llu t=%.3fs\n",
                    r, layer, (unsigned long long)X,
                    (unsigned long long)misses, (unsigned long long)lmiss,
                    std::chrono::duration<double>(tl1 - tl0).count());
        std::fflush(stdout);
    }

    // Report exact checkpoints + splitmix64 XOR/SUM hash of final S[0..last_w]
    for (u64 C : ckpts) {
        if (C > X) continue;
        u64 lw = C >> 6;
        u32 lb = (u32)(C & 63);
        u64 cov = 0, lmiss = 0, xh = 0, sh = 0;
        for (u64 w = 0; w <= lw; ++w) {
            u64 v = S[w];
            u64 valid_mask = (w == lw) ? ((lb == 63) ? ~0ULL : ((1ULL << (lb + 1)) - 1ULL)) : ~0ULL;
            u64 vw = v & valid_mask;
            cov += __builtin_popcountll(vw);
            u64 h = splitmix64(w ^ (vw * 0x9e3779b97f4a7c15ULL));
            xh ^= h;
            sh += h;
            u64 vm2 = (w == 0) ? (valid_mask & ~1ULL) : valid_mask;
            u64 inv = (~v) & vm2;
            if (inv) {
                int hb = 63 - __builtin_clzll(inv);
                lmiss = (w << 6) + hb;
            }
        }
        u64 misses = C - (cov - 1);
        std::printf("A_CKPT r=%d C=%llu misses=%llu last_miss=%llu XOR=%016llx SUM=%016llx\n",
                    r, (unsigned long long)C, (unsigned long long)misses,
                    (unsigned long long)lmiss, (unsigned long long)xh, (unsigned long long)sh);
    }
    auto t1 = std::chrono::steady_clock::now();
    std::printf("ENGINE=A r=%d X=%llu |A|=%zu total_s=%.3f\n",
                r, (unsigned long long)X, A.size(),
                std::chrono::duration<double>(t1 - t0).count());
    return 0;
}
