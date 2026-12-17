# Divisor Sum Sprint: Fastest Python

[![make.fun bounty](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/usb-star001/divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/usb-star001/divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Entry for the make.fun bounty [Divisor Sum Sprint: Fastest Python](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3): a Python 3.13 program (`main.py`, standard library only) that reads N (1 to 128) and N integers X (2 to 2^62 - 1) from `/input/<id>.in` and writes sigma(X), the sum of all positive divisors of each X, one per line to `/output/<id>.out`. A stdin/stdout fallback is used only when `/input` is absent (local testing).

## Design

Sigma is computed from the prime factorization via the multiplicative formula: for each prime power p^e, multiply by (p^(e+1) - 1) / (p - 1). Duplicate inputs are factored once. Factorization pipeline:

1. **Primorial-GCD small-prime stripping.** One gcd against the primorial of all primes below 10000 finds every small prime factor; chunked primorial gcds then localize which primes divide the number, and each is divided out with its exponent. A residual below 10000^2 is therefore prime.
2. **Batch-GCD (Bernstein).** A product/remainder pass over all residuals extracts any prime factor shared between inputs, with a pairwise fallback when a residual's factors are shared collectively.
3. **Square and perfect-power checks.** `isqrt` splits squares instantly; odd prime exponents (3, 5, 7, ..., 61) are tested with float-approximated integer roots, so prime powers split without rho iterations.
4. **Deterministic Miller-Rabin for < 2^64.** Threshold ladders for smaller ranges, and the proven 7-base set [2, 325, 9375, 28178, 450775, 9780504, 1795265022] above 3.47e12, so strong pseudoprimes and Carmichael numbers in the hidden tests are judged correctly.
5. **Quick capped Pollard-Brent pass** (2500 evaluations) to split off small remaining factors cheaply.
6. **Staged Pollard p-1** (stage 1, B = 10000) with block-product exponentiation and per-block gcds, refining inside a block when the gcd returns the whole number. This splits about 39% of random 31-bit-factor semiprimes before rho.
7. **CRT-packed Pollard-Brent.** Remaining hard composites are factored in groups of 4 whose rho walks are packed into one residue modulo the product of the group (Chinese remainder packing), with batched gcds (batch 128, gcd accumulation chunked by 4), deterministic per-group polynomial/start derived from the modulus, backtracking when a batch gcd returns the full modulus, and a sequential Brent restart sequence (fresh constants) for any walk whose cycle closes without a factor. Each phase runs at most once per distinct residual.

All choices are deterministic: repeated runs write byte-identical output.

## Verification

Cross-checked against an independent reference (trial division to 100000, Miller-Rabin to the first 13 prime bases, seeded Floyd rho; divisor enumeration for small values) on 1,901 cases: the 4 public examples (207 numbers), exhaustive small values 2..500, random 62-bit primes and uniform draws, 31-bit and imbalanced semiprimes, prime powers/squares (including 2^61, 3^39, (2^31-1)^2, 999999937^2), Carmichael numbers and published strong pseudoprimes (2047, 3215031751, 341550071728321, 585226005592931977), smooth numbers and primorials, batches sharing prime factors (including collective sharing), edges near 2^62 - 1, N = 1, duplicates, and rho-restart cases where the first polynomial fails. All outputs matched the reference exactly; file-mode runs (`python3 -P -s main.py`, stdin closed, foreign working directory) matched every public reference output and were byte-identical across repeats.

## Measured timings (local, subprocess wall including Python start)

- Public examples, median of 7 runs: ex1-example 86 ms, ex2-edges 63 ms, p1-practice 93 ms, p2-full (128 numbers) 110 ms.
- Generated hidden-like 128-number test (7 semiprimes with 31-bit factors, 4 more with factors above 2^24, primes, uniform draws, triple-prime products, powers): 278 ms median.
- 128 primes near 2^62: 68 ms median.
- Stress case beyond the hidden-test caps (128 semiprimes with 31-bit factors): about 2.5 s in-process; hidden tests hold at most about 7 such numbers per test.

The reference program's slower run on make.fun's graders took 0.18-0.30 s per hidden test (RULES); this entry's p2-full median of 110 ms and hidden-like median of 278 ms were measured locally including interpreter start.
