#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <thread>
#include <vector>
using namespace std;
using u64 = uint64_t;
using u32 = uint32_t;
using u128 = __uint128_t;

// Engine B for Erdos #291 (completely independent implementation):
// Uses 32-bit Montgomery REDC arithmetic (ZERO 128-bit arithmetic, ZERO hardware division in inner loop!)
// AND independent split boundary D = 50 (vs D = 74 in Engine A), AND independent wheel-6 prime sieve!

static inline u32 mont_inv32(u32 p) {
    // Compute -p^{-1} mod 2^32 via Newton's method
    u32 x = p;
    for (int i = 0; i < 4; ++i) x *= 2U - p * x;
    return -x;
}

static inline u32 mont_redc(u64 t, u32 p, u32 pinv) {
    u32 m = (u32)t * pinv;
    u32 u = (u32)((t + (u64)m * p) >> 32);
    return u >= p ? u - p : u;
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? strtoull(argv[1], nullptr, 10) : 10000000000ULL;
    u64 D = (argc > 2) ? strtoull(argv[2], nullptr, 10) : 50ULL;
    auto t0 = chrono::steady_clock::now();

    u64 P_MAX = N / (D + 1);
    if (P_MAX < 3) P_MAX = 3;
    if (P_MAX >= (1ULL << 31)) {
        cerr << "P_MAX exceeds 31 bits: " << P_MAX << "\n";
        return 1;
    }

    vector<pair<u64, u32>> hits;
    if (argc > 3) {
        FILE* fp = fopen(argv[3], "r");
        if (!fp) { cerr << "Cannot open large hits file\n"; return 1; }
        u32 d; u64 p;
        while (fscanf(fp, "%u %llu", &d, (unsigned long long*)&p) == 2) {
            if (d >= 2 && d <= D && p > P_MAX && (u128)d * p <= N) {
                hits.push_back({p, d});
            }
        }
        fclose(fp);
    }

    // Small primes up to sqrt(P_MAX)
    u32 sq = (u32)sqrtl((long double)P_MAX) + 10;
    vector<uint8_t> comp_small(sq + 1, 0);
    vector<u32> base_primes;
    for (u32 i = 2; i <= sq; ++i) {
        if (!comp_small[i]) {
            if (i >= 5) base_primes.push_back(i);
            for (u64 j = (u64)i * i; j <= sq; j += i) comp_small[j] = 1;
        }
    }

    // Include p = 3 explicitly (J_3 = {2})
    if (3 <= P_MAX && 6 <= N) hits.push_back({3, 2});

    // Wheel-6 segmented sieve over integers >= 5 up to P_MAX
    const u64 SEG = 3000000ULL; // multiple of 6
    u64 n_segs = (P_MAX + SEG - 1) / SEG;
    atomic<u64> next_seg{0};
    mutex mtx;
    atomic<u64> prime_count{1}; // already counted p = 3

    auto worker = [&]() {
        vector<pair<u64, u32>> local_hits;
        // 2 slots per 6 integers: 6k+1 and 6k+5 -> SEG/3 bytes
        vector<uint8_t> mark(SEG / 3);
        u64 lp = 0;
        while (true) {
            u64 sid = next_seg.fetch_add(1);
            if (sid >= n_segs) break;
            u64 lo = sid * SEG;
            u64 hi = min(P_MAX, lo + SEG - 1);
            if (hi < 5) continue;
            u64 k0 = lo / 6;
            u64 k1 = hi / 6;
            u64 n_k = k1 - k0 + 1;
            memset(mark.data(), 0, n_k * 2);
            if (k0 == 0) mark[0] = 1; // 6*0+1 = 1 is not prime

            for (u32 q : base_primes) {
                u64 q2 = (u64)q * q;
                if (q2 > hi) break;
                // Mark 6k+1 divisible by q and 6k+5 divisible by q
                u64 start = max(q2, ((lo + q - 1) / q) * q);
                while (start <= hi) {
                    u64 r = start % 6;
                    if (r == 1) {
                        u64 k = start / 6;
                        for (; k <= k1; k += q) mark[(k - k0) * 2] = 1;
                        break;
                    }
                    start += q;
                }
                start = max(q2, ((lo + q - 1) / q) * q);
                while (start <= hi) {
                    u64 r = start % 6;
                    if (r == 5) {
                        u64 k = start / 6;
                        for (; k <= k1; k += q) mark[(k - k0) * 2 + 1] = 1;
                        break;
                    }
                    start += q;
                }
            }

            auto process_prime = [&](u32 p) {
                ++lp;
                u32 M = (u32)min((u64)(p - 1), N / p);
                if (M < 2) return;
                // 32-bit Montgomery form: x_bar = x * R mod p (R = 2^32)
                u32 pinv = mont_inv32(p);
                u32 r2 = (u32)((((u64)(1ULL << 32)) % p) * (((u64)(1ULL << 32)) % p) % p);
                u32 one_m = mont_redc(r2, p, pinv); // 1 * R mod p
                u32 num = one_m;
                u32 den = one_m;
                u32 d_m = one_m;
                for (u32 d = 2; d <= M; ++d) {
                    d_m += one_m;
                    if (d_m >= p) d_m -= p;
                    // num = num * d + den (in Montgomery form)
                    u32 nd = mont_redc((u64)num * d_m, p, pinv);
                    num = nd + den;
                    if (num >= p) num -= p;
                    den = mont_redc((u64)den * d_m, p, pinv);
                    if (num == 0) {
                        local_hits.push_back({(u64)p, d});
                    }
                }
            };

            for (u64 ki = 0; ki < n_k; ++ki) {
                u64 base = (k0 + ki) * 6;
                if (!mark[ki * 2] && base + 1 <= hi && base + 1 >= 5) process_prime((u32)(base + 1));
                if (!mark[ki * 2 + 1] && base + 5 <= hi) process_prime((u32)(base + 5));
            }
        }
        prime_count += lp;
        lock_guard<mutex> lk(mtx);
        for (auto& x : local_hits) hits.push_back(x);
    };

    thread tA(worker), tB(worker);
    tA.join(); tB.join();

    sort(hits.begin(), hits.end());
    hits.erase(unique(hits.begin(), hits.end()), hits.end());

    u64 hit_hash = 14695981039346656037ULL;
    for (auto [p, d] : hits) {
        hit_hash ^= (p << 17) ^ d;
        hit_hash *= 1099511628211ULL;
    }

    vector<pair<u64, u64>> ivs;
    ivs.reserve(hits.size() * 2);
    for (auto [p, d] : hits) {
        u128 pe = p;
        while ((u128)d * pe <= N) {
            u64 l = (u64)((u128)d * pe);
            u128 r128 = (u128)(d + 1) * pe - 1;
            u64 r = (r128 > N) ? N : (u64)r128;
            ivs.push_back({l, r});
            if (pe > N / p) break;
            pe *= p;
        }
    }
    sort(ivs.begin(), ivs.end());

    vector<pair<u64, u64>> merged;
    for (auto [l, r] : ivs) {
        if (merged.empty() || l > merged.back().second + 1) merged.push_back({l, r});
        else if (r > merged.back().second) merged.back().second = r;
    }

    auto count_good = [&](u64 X) -> u64 {
        u64 bad = 0;
        for (auto [l, r] : merged) {
            if (l > X) break;
            bad += min(r, X) - l + 1;
        }
        return X - bad;
    };

    auto t1 = chrono::steady_clock::now();
    cout << "ENGINE=B N=" << N << " D=" << D << " P_MAX=" << P_MAX
         << " odd_primes=" << prime_count.load()
         << " hits=" << hits.size() << " merged_ivs=" << merged.size()
         << " hit_hash=" << hex << hit_hash << dec
         << " elapsed_s=" << fixed << setprecision(3)
         << chrono::duration<double>(t1 - t0).count() << "\n";
    for (u64 X = 10; X <= N; X *= 10) {
        cout << "DEC X=" << X << " G=" << count_good(X) << "\n";
        if (X > N / 10) break;
    }
    return 0;
}
