# crack-128 — fastest Python factorer for big numbers

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/vickyair1/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/vickyair1/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Bounty: https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb

Factors up to 128 integers below 2^62 into primes, optimizing CPU time.

## How it works

1. **Primorial GCD strip** — one gcd against the product of all primes up to
   1000 removes tiny factors from every input at C speed.
2. **Perfect-power and Fermat probes** — exact square/cube roots and a short
   Fermat search split prime powers and close-factor semiprimes instantly.
3. **Deterministic Miller-Rabin** for `< 2^64` (known 7-base set) decides
   primality of the remainders.
4. **Deeper Fermat + batch trial division** — a remainder tree against the
   primorial of primes up to 50000 (generated only when needed) strips every
   prime factor up to 50000 from all remaining composites at once.
5. **Pollard p-1** (stage bound 120, deeper 600 when rho is not resolving)
   catches factors whose `p-1` is smooth.
6. **CRT-packed Pollard-Brent** — four composites share one rho walk modulo
   their product, with batched gcd, shrinking groups as numbers resolve, and
   regrouping between Brent blocks. Stages adapt: if rho is resolving most
   numbers it keeps going; otherwise p-1/Fermat interleave first.

Pure standard library; no external binaries, no compiled helpers.

## Usage

Input: first line `N`, then `N` integers. Output: `N` lines of prime
factors in non-decreasing order, space-separated. With no piped stdin,
`/input/<id>.in` is read instead.

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```
