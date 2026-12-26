# Erdős Problem #291: Independent Dual-Engine Confirmation of Harmonic Coprimality $G(10^{11}) = 8{,}259{,}716{,}820$

**Status of Erdős Problem #291:** Open (`erdosproblems.com/291`, OEIS `A110566`). This repository provides an **independent dual-engine confirmation** of the exact count $G(N)$ of positive integers $n \le N$ with $\gcd(a_n, L_n) = 1$ through $N = 10^{11}$. This range is not a new extension: it was already covered by **Tian's Zenodo record** (11 November 2026) and the Erdős Problem a Day reader census **[`wfnxfd`](https://erdosproblemaday.com/submission/wfnxfd)** (25 December 2026, reaching $\approx 1.7 \times 10^{12}$).

## Problem Statement

Let $L_n = \operatorname{lcm}(1, 2, \dots, n)$ and write the $n$-th harmonic number as

$$H_n = \sum_{k=1}^n \frac{1}{k} = \frac{a_n}{L_n}.$$

Erdős Problem #291 asks whether $\gcd(a_n, L_n) = 1$ occurs for infinitely many $n$ (it is elementary that $\gcd(a_n, L_n) > 1$ occurs infinitely often). Write $G(N) := |\{1 \le n \le N : \gcd(a_n, L_n) = 1\}|$.

## Main Result

We reproduce David Balsa's verified baseline $G(10^{10}) = 421{,}152{,}353$ ([`0mdpkn`](https://erdosproblemaday.com/submission/0mdpkn)) and independently confirm the exact census through $N = 10^{11}$ (within the range previously covered by Tian's 11 November 2026 Zenodo record and reader census [`wfnxfd`](https://erdosproblemaday.com/submission/wfnxfd) to $\approx 1.7 \times 10^{12}$) using two distinct C++20 engines:

$$G(10^{11}) = 8{,}259{,}716{,}820 \quad \left(\frac{G(10^{11})}{10^{11}} \approx 0.082597\right).$$

| $X$ | $G(X)$ | Density $G(X)/X$ |
|---:|---:|---:|
| $10^1$ | $7$ | $0.700000$ |
| $10^2$ | $37$ | $0.370000$ |
| $10^3$ | $145$ | $0.145000$ |
| $10^4$ | $2{,}641$ | $0.264100$ |
| $10^5$ | $20{,}128$ | $0.201280$ |
| $10^6$ | $138{,}902$ | $0.138902$ |
| $10^7$ | $615{,}233$ | $0.061523$ |
| $10^8$ | $10{,}323{,}214$ | $0.103232$ |
| $10^9$ | $80{,}019{,}593$ | $0.080020$ |
| $10^{10}$ | $421{,}152{,}353$ | $0.042115$ |
| **$10^{11}$** | **$8{,}259{,}716{,}820$** | **$0.082597$** |

## Exact Prime-Digit Interval Characterization

For any prime $p \le n$ with $e = \lfloor \log_p n \rfloor \ge 1$ and leading base-$p$ digit $d = \lfloor n / p^e \rfloor \in \{1, \dots, p-1\}$, the terms $1/(j p^e)$ ($1 \le j \le d$) are the unique summands of $H_n$ with $p$-adic valuation $-e$, so

$$p \mid a_n \iff p \mid \operatorname{num}(H_d).$$

Hence the set of bad integers in $[1, N]$ is the exact union of half-open intervals

$$\mathcal{B}(N) = \bigcup_{p \le N/2} \bigcup_{\substack{2 \le d < p \\ p \mid \operatorname{num}(H_d)}} \bigcup_{\substack{e \ge 1 \\ d p^e \le N}} \bigl[d p^e,\; \min(N,\; (d+1) p^e - 1)\bigr].$$

Splitting at a cutoff $D$ separates all pairs $(p, d)$ with $d p \le N$ into:
- **Small-$d$ ($2 \le d \le D$, $p > N/(D+1)$):** obtained from complete exact integer factorizations of $\operatorname{num}(H_d)$ (`data/small_d_hits.txt`, 139 verified prime hits for $d \le 74$ with $d p \le 10^{12}$; in fact no prime $p > 10^9$ divides $\operatorname{num}(H_d)$ for $d \le 74$ with $d p \le 10^{11}$).
- **Small-$p$ ($3 \le p \le N/(D+1)$, $2 \le d \le \min(p-1, \lfloor N/p \rfloor)$):** computed by exact modular harmonic recurrence $H_d = \text{num}/\text{den} \pmod p$.

## Dual Independent Implementations

| Metric | Engine A (`src/engine_a.cpp`) | Engine B (`src/engine_b.cpp`) |
|---|---|---|
| Split boundary $D$ | $D = 74$ ($P_{\max} = 1{,}333{,}333{,}333$) | $D = 50$ ($P_{\max} = 1{,}960{,}784{,}313$) |
| Prime sieve | Odd segmented sieve | Wheel-6 segmented sieve |
| Modular arithmetic | 64-bit Barrett fastmod | 32-bit Montgomery REDC |
| Odd primes checked | $66{,}816{,}010$ | $96{,}390{,}394$ |
| Exact $(p, d)$ hits | $77{,}702$ | $77{,}702$ |
| Merged bad intervals | $6{,}885$ | $6{,}885$ |
| Hit FNV-64 digest | `8ebaf9d69dcaa54a` | `8ebaf9d69dcaa54a` |
| Runtime (2 CPU cores) | $103.753\text{ s}$ | $108.970\text{ s}$ |
| $G(10^{11})$ | **$8{,}259{,}716{,}820$** | **$8{,}259{,}716{,}820$** |

Because the two engines use different split boundaries ($D=74$ vs $D=50$), the entire prime band $[1.333 \times 10^9,\; 1.961 \times 10^9]$ is checked by exact integer factorization of $\operatorname{num}(H_d)$ in Engine A and by direct 32-bit Montgomery modular arithmetic in Engine B, with bit-for-bit identical hit sets and interval unions.

## Reproduction

```bash
# Fast stdlib-only deterministic verifier (< 2 seconds)
python3 verify.py
python3 verify.py --self-test

# Build and run both independent C++20 engines (N = 10^11)
g++ -O3 -march=native -pthread -std=c++20 src/engine_a.cpp -o engine_a
g++ -O3 -march=native -pthread -std=c++20 src/engine_b.cpp -o engine_b
./engine_a 100000000000 74 data/small_d_hits.txt
./engine_b 100000000000 50 data/small_d_hits.txt
```

## Prior Work & References

- **Tian**, Zenodo record (11 November 2026), already covering the range through $10^{11}$.
- **Erdős Problem a Day reader census [`wfnxfd`](https://erdosproblemaday.com/submission/wfnxfd)** (25 December 2026), covering the range to $\approx 1.7 \times 10^{12}$.
- **David Balsa** ([`0mdpkn`](https://erdosproblemaday.com/submission/0mdpkn)), verified baseline $G(10^{10}) = 421{,}152{,}353$.
- [Erdős Problem #291](https://www.erdosproblems.com/291), OEIS [A110566](https://oeis.org/A110566).
