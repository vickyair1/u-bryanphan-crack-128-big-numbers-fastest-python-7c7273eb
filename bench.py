#!/usr/bin/env python3
"""Synthetic benchmarks + verification for main.py (crack-128)."""
import os
import random
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import main as solver


def is_prime_ref(n):
    """Independent deterministic MR (first-prime bases) for verification."""
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def next_prime(x):
    x |= 1
    while not is_prime_ref(x):
        x += 2
    return x


def prev_prime(x):
    x |= 1
    while not is_prime_ref(x):
        x -= 2
    return x


def verify(xs, results):
    assert len(xs) == len(results), (len(xs), len(results))
    for x, facs in zip(xs, results):
        prod = 1
        for f in facs:
            prod *= f
            assert is_prime_ref(f), ("composite factor", x, f)
        assert prod == x, ("product mismatch", x, facs)
        assert facs == sorted(facs), ("unsorted", x, facs)


def run_case(name, xs, repeats=1):
    data = (str(len(xs)) + "\n" + "\n".join(map(str, xs)) + "\n").encode()
    walls, cpus = [], []
    out = None
    for _ in range(repeats):
        t0 = time.perf_counter()
        c0 = os.times()
        proc = subprocess.run([sys.executable, "main.py"], input=data,
                              capture_output=True,
                              cwd=os.path.dirname(os.path.abspath(__file__)))
        c1 = os.times()
        walls.append(time.perf_counter() - t0)
        cpus.append((c1.children_user - c0.children_user)
                    + (c1.children_system - c0.children_system))
        assert proc.returncode == 0, proc.stderr.decode()
        out = proc.stdout
    results = [[int(t) for t in line.split()]
               for line in out.decode().strip().splitlines()]
    verify(xs, results)
    print("%-28s N=%3d wall min/med %.3f/%.3fs cpu %.3fs  OK"
          % (name, len(xs), min(walls),
             sorted(walls)[len(walls) // 2], min(cpus)))
    return min(walls), min(cpus)


def main():
    rng = random.Random(20261215)
    # Sample from the brief.
    run_case("sample", [360, 999999937, 1000000016000000063], repeats=3)

    # 128 primes near the 2^62 ceiling.
    primes = []
    x = (1 << 62) - 1000
    for _ in range(128):
        p = prev_prime(x)
        primes.append(p)
        x = p - rng.randrange(10**6, 10**7)
    run_case("128 primes ~4.6e18", primes, repeats=3)

    # 128 random 62-bit integers (realistic hidden-case proxy).
    run_case("128 random <2^62",
             [rng.randrange(2, 1 << 62) for _ in range(128)], repeats=3)

    # Mixed: prime squares/cubes, smooth, medium semiprimes, primes.
    mixed = []
    for i in range(32):
        mixed.append(next_prime(2_000_000_000 + i * 1_000_003) ** 2)
    for i in range(32):
        mixed.append(next_prime(1_400_000 + i * 7919) ** 3)
    for i in range(32):
        mixed.append(next_prime(1_000_000 + i * 7919)
                     * next_prime(3_000_000_000_000 + i * 999983))
    for i in range(32):
        mixed.append(2 * 3 * 5 * 7 * 11 * 13 * next_prime(10**12 + i * 99991))
    rng.shuffle(mixed)
    assert all(v < (1 << 62) for v in mixed)
    run_case("128 mixed", mixed, repeats=3)

    # Worst case: 128 semiprimes, both factors ~2e9 (Pollard-bound).
    semis = []
    for i in range(128):
        p = next_prime(2_000_000_000 + i * 500_019)
        q = next_prime(2_100_000_000 + i * 999_937)
        assert p * q < (1 << 62)
        semis.append(p * q)
    run_case("128 semiprimes ~2e9", semis, repeats=1)

    # Edge cases.
    run_case("edges", [2, 3, 4, 4611686018427387903, 2**61 - 1,
                       999983, 999983 * 999979, 10**18], repeats=1)


if __name__ == "__main__":
    main()
