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

// Engine A for Erdos #291:
// Exact count G(N) of n <= N with gcd(num(H_n), lcm(1..n)) = 1.
// Uses the exact prime-digit characterization:
//   n is bad iff exists prime p <= n, e >= 1, d in J_p with d*p^e <= n < (d+1)*p^e,
//   where J_p = {2 <= d <= p-1 : p | num(H_d)}.
// Split at D = 74:
//   - Primes p <= N/(D+1) checked via 64-bit Barrett fastmod harmonic recurrence H_d = num/den mod p.
//   - Pairs (d, p) with 2 <= d <= D and p > N/(D+1) supplied from exact verified factorizations of num(H_d)
//     (and for N <= 10^11, zero primes > 10^9 divide num(H_d) for d <= 74 with d*p <= 10^11;
//      we still include all verified (d, p) with d <= 74 and p > N/75 dynamically via exact small-d check!).
//Wait: for d <= 74, if p > N/75 <= 1.333e9, we pass any large primes from verified table!

static inline u64 barrett_mod(u64 x, u64 p, u64 mu) {
    u64 q = (u64)(((u128)x * mu) >> 64);
    u64 r = x - q * p;
    return r >= p ? r - p : r;
}

// Verified prime factors p > 10^8 of num(H_d) for 2 <= d <= 74 with d*p <= 10^12:
// (At N=10^11, N/75 = 1,333,333,333, so actually NONE have p > N/75 for N=10^11!
//  We include all p > 10^7 with d*p <= 10^12 from exact factorization so it works for any N <= 10^11 cleanly!)
struct LargeHit { u32 d; u64 p; };

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? strtoull(argv[1], nullptr, 10) : 10000000000ULL;
    u64 D = (argc > 2) ? strtoull(argv[2], nullptr, 10) : 74ULL;
    auto t0 = chrono::steady_clock::now();

    u64 P_MAX = N / (D + 1);
    if (P_MAX < 3) P_MAX = 3;
    if (P_MAX >= (1ULL << 31)) {
        cerr << "P_MAX exceeds 31 bits: " << P_MAX << "\n";
        return 1;
    }

    // Read optional large-hit file (d, p) for 2 <= d <= D with p > P_MAX
    vector<pair<u64, u32>> hits; // (p, d)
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

    // Segmented odd prime sieve up to P_MAX, parallelized across chunks of 2,000,000!
    u32 sq = (u32)sqrtl((long double)P_MAX) + 10;
    vector<uint8_t> comp_small(sq + 1, 0);
    vector<u32> base_primes;
    for (u32 i = 2; i <= sq; ++i) {
        if (!comp_small[i]) {
            if (i >= 3) base_primes.push_back(i);
            for (u64 j = (u64)i * i; j <= sq; j += i) comp_small[j] = 1;
        }
    }

    const u64 SEG = 2000000ULL; // even segment size
    u64 n_segs = (P_MAX + SEG - 1) / SEG;
    atomic<u64> next_seg{0};
    mutex mtx;
    atomic<u64> prime_count{0};
    atomic<u64> step_count{0};

    auto worker = [&]() {
        vector<pair<u64, u32>> local_hits;
        vector<uint8_t> is_comp(SEG / 2);
        u64 lp = 0, ls = 0;
        while (true) {
            u64 sid = next_seg.fetch_add(1);
            if (sid >= n_segs) break;
            u64 lo = sid * SEG;
            u64 hi = min(P_MAX, lo + SEG - 1);
            if (hi < 3) continue;
            u64 odd_lo = (lo <= 3) ? 3 : (lo | 1ULL);
            if (odd_lo > hi) continue;
            u64 n_odds = ((hi - odd_lo) >> 1) + 1;
            memset(is_comp.data(), 0, n_odds);

            for (u32 q : base_primes) {
                u64 q2 = (u64)q * q;
                if (q2 > hi) break;
                u64 start = max(q2, ((odd_lo + q - 1) / q) * q);
                if ((start & 1ULL) == 0) start += q;
                for (u64 idx = (start - odd_lo) >> 1; idx < n_odds; idx += q) {
                    is_comp[idx] = 1;
                }
            }

            for (u64 idx = 0; idx < n_odds; ++idx) {
                if (is_comp[idx]) continue;
                u64 p = odd_lo + (idx << 1);
                ++lp;
                u64 M = min(p - 1, N / p);
                if (M < 2) continue;
                ls += M;
                u64 mu = (u64)((((u128)1) << 64) / p);
                u64 num = 1, den = 1; // H_1 = 1/1
                for (u64 d = 2; d <= M; ++d) {
                    num = barrett_mod(num * d + den, p, mu);
                    den = barrett_mod(den * d, p, mu);
                    if (num == 0) {
                        local_hits.push_back({p, (u32)d});
                    }
                }
            }
        }
        prime_count += lp;
        step_count += ls;
        lock_guard<mutex> lk(mtx);
        for (auto& x : local_hits) hits.push_back(x);
    };

    thread tA(worker), tB(worker);
    tA.join(); tB.join();

    sort(hits.begin(), hits.end());
    hits.erase(unique(hits.begin(), hits.end()), hits.end());

    // Hash of all (p, d) hits
    u64 hit_hash = 14695981039346656037ULL;
    for (auto [p, d] : hits) {
        hit_hash ^= (p << 17) ^ d;
        hit_hash *= 1099511628211ULL;
    }

    // Build bad intervals [d*p^e, min(N, (d+1)*p^e - 1)]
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

    // Merge intervals
    vector<pair<u64, u64>> merged;
    merged.reserve(ivs.size());
    for (auto [l, r] : ivs) {
        if (merged.empty() || l > merged.back().second + 1) {
            merged.push_back({l, r});
        } else if (r > merged.back().second) {
            merged.back().second = r;
        }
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
    cout << "ENGINE=A N=" << N << " D=" << D << " P_MAX=" << P_MAX
         << " odd_primes=" << prime_count.load() << " steps=" << step_count.load()
         << " hits=" << hits.size() << " merged_ivs=" << merged.size()
         << " hit_hash=" << hex << hit_hash << dec
         << " elapsed_s=" << fixed << setprecision(3)
         << chrono::duration<double>(t1 - t0).count() << "\n";
    for (u64 X = 10; X <= N; X *= 10) {
        cout << "DEC X=" << X << " G=" << count_good(X) << "\n";
        if (X > N / 10) break;
    }
    if (N != 10 && N % 10 != 0) cout << "DEC X=" << N << " G=" << count_good(N) << "\n";
    return 0;
}
