# crack-128 — fastest Python factorer for big numbers

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/vickyair1/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/vickyair1/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Bounty: https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb

Factors up to 128 integers below 2^62 into primes, optimizing CPU time.

## How it works

1. **Batch primorial GCD** — the product of all primes up to 100000 is
   embedded in `main.py`. A product tree of the inputs plus a remainder
   tree yields `primorial mod x_i` for every input using only C-speed
   big-integer operations; one `gcd` per input strips every prime factor
   up to 100000 at once.
2. **Deterministic Miller-Rabin** for `< 2^64` (known 7-base set) decides
   primality of the remainders.
3. **Perfect-power shortcut** — exact square/cube root checks split prime
   powers instantly.
4. **Pollard-Brent** with batched gcd and deterministic restarts splits
   the remaining hard composites.

Pure standard library; no external binaries, no compiled helpers.

## Usage

Input: first line `N`, then `N` integers. Output: `N` lines of prime
factors in non-decreasing order, space-separated.

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

A file path argument is also accepted. With no piped stdin, every
`/input/<id>.in` is factored to `/output/<id>.out`.

`bench.py` runs synthetic worst cases (128 primes near 2^62, 128 random
62-bit integers, mixed prime powers/smooth/medium semiprimes, 128 hard
semiprimes with ~2e9 factors) and verifies every factorization by
multiplying back and re-checking primality independently.

## License

MIT — see `LICENSE`.
