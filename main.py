"""Sum-of-divisors solver: sigma(X) for up to 128 integers below 2**62.

Strategy, fastest first: strip small prime factors by trial division,
settle the remainder with a deterministic Miller-Rabin test valid for
all 64-bit integers, and split hard composites with Brent's variant of
Pollard's rho (batched gcd, deterministic restarts derived from n).

Input comes from /input/<id>.in with the answer written to
/output/<id>.out; without /input it falls back to stdin/stdout so the
same file can be exercised locally.
"""

import os
from math import gcd, isqrt

# Trial-division primes; also the first Miller-Rabin screening set.
TRIAL_PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97,
)
# Witness bases that make Miller-Rabin exact below 2**64.
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
MASK64 = (1 << 64) - 1


def is_prime(n):
    """Deterministic primality for n < 2**64 (n is odd or small here)."""
    for prime in TRIAL_PRIMES:
        if n % prime == 0:
            return n == prime
    # Write n - 1 = d * 2**s with d odd.
    d = n - 1
    s = 0
    while d & 1 == 0:
        d >>= 1
        s += 1
    for base in MR_BASES:
        a = base % n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _next_seed(seed):
    """One step of the deterministic 64-bit LCG used for rho restarts."""
    return (seed * 6364136223846793005 + 1442695040888963407) & MASK64


def pollard_rho(n):
    """Return a non-trivial factor of composite n (Brent's method)."""
    if n & 1 == 0:
        return 2
    # Starts are derived from n alone, so runs are reproducible.
    seed = n ^ 0x9E3779B97F4A7C15
    while True:
        seed = _next_seed(seed)
        y = seed % n
        seed = _next_seed(seed)
        c = seed % (n - 1) + 1
        batch = 128
        divisor = 1
        span = 1
        product = 1
        anchor = y
        checkpoint = y
        while divisor == 1:
            anchor = y
            for _ in range(span):
                y = (y * y + c) % n
            taken = 0
            while taken < span and divisor == 1:
                checkpoint = y
                for _ in range(min(batch, span - taken)):
                    y = (y * y + c) % n
                    product = product * abs(anchor - y) % n
                divisor = gcd(product, n)
                taken += batch
            span <<= 1
        if divisor == n:
            # The batch overshot; replay it one step at a time.
            divisor = 1
            while divisor == 1:
                checkpoint = (checkpoint * checkpoint + c) % n
                divisor = gcd(abs(anchor - checkpoint), n)
            if divisor == n:
                continue  # unlucky polynomial; restart deterministically
        return divisor


def collect_prime_factors(n, out):
    """Append the prime factorisation of n (with multiplicity) to out."""
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    root = isqrt(n)
    if root * root == n:
        collect_prime_factors(root, out)
        collect_prime_factors(root, out)
        return
    factor = pollard_rho(n)
    collect_prime_factors(factor, out)
    collect_prime_factors(n // factor, out)


def _geometric_sum(prime, exponent):
    """1 + p + ... + p**exponent, the sigma factor for p**exponent."""
    total = 1
    power = 1
    for _ in range(exponent):
        power *= prime
        total += power
    return total


def sigma(x, cache):
    """Sum of all positive divisors of x, memoised in cache."""
    if x == 1:
        return 1  # sigma(1) is 1 by definition; skip the factorisation
    cached = cache.get(x)
    if cached is not None:
        return cached
    remaining = x
    result = 1
    # Peel off small prime powers first; most inputs finish here.
    for prime in TRIAL_PRIMES:
        if remaining % prime != 0:
            continue
        exponent = 0
        while remaining % prime == 0:
            remaining //= prime
            exponent += 1
        result *= _geometric_sum(prime, exponent)
        if remaining == 1:
            break
    if remaining > 1:
        factors = []
        collect_prime_factors(remaining, factors)
        factors.sort()
        index = 0
        while index < len(factors):
            prime = factors[index]
            exponent = 0
            while index < len(factors) and factors[index] == prime:
                exponent += 1
                index += 1
            result *= _geometric_sum(prime, exponent)
    cache[x] = result
    return result


def solve_numbers(numbers):
    """First value is the count; the next that many are the queries."""
    queries = numbers[1:1 + numbers[0]]
    cache = {}
    return "\n".join(str(sigma(query, cache)) for query in queries) + "\n"


def main():
    try:
        input_name = os.listdir("/input")[0]
    except OSError:
        input_name = None
    if input_name is None:
        import sys

        data = sys.stdin.buffer.read().split()
        sys.stdout.write(solve_numbers(list(map(int, data))))
        return
    with open("/input/" + input_name, "rb") as handle:
        data = handle.read().split()
    output = solve_numbers(list(map(int, data)))
    os.makedirs("/output", exist_ok=True)
    with open("/output/" + input_name[:-3] + ".out", "w") as handle:
        handle.write(output)


if __name__ == "__main__":
    main()
