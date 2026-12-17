# SIGMA SPRINT — divisor sums for up to 128 integers below 2^62.
# Strategy: strip small prime factors, settle primality with a deterministic
# Miller-Rabin base set for 64-bit inputs, split stubborn composites with
# Pollard-Brent (batched gcd), then multiply the geometric factor for each
# prime power. Duplicate inputs are answered from a cache.
from math import gcd, isqrt
from os import listdir

SMALL_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
                53, 59, 61, 67, 71, 73, 79, 83, 89, 97)
# Deterministic for every n < 2^64 (well-known 7-base set).
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """n > 97 and coprime to every prime up to 97."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in MR_BASES:
        a %= n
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


def brent_factor(n):
    """Return a nontrivial factor of composite n (Pollard-Brent)."""
    c = 1
    while True:
        y, span, prod, g = 2, 1, 1, 1
        while g == 1:
            x = y
            for _ in range(span):
                y = (y * y + c) % n
            done = 0
            while done < span and g == 1:
                ys = y
                step = 128 if span - done > 128 else span - done
                for _ in range(step):
                    y = (y * y + c) % n
                    prod = prod * (x - y) % n
                g = gcd(prod, n)
                done += step
            span <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def collect(n, bag):
    """Append the prime factors of n (>1, no factor <= 97) to bag."""
    if is_prime(n):
        bag.append(n)
        return
    root = isqrt(n)
    if root * root == n:
        collect(root, bag)
        collect(root, bag)
        return
    d = brent_factor(n)
    collect(d, bag)
    collect(n // d, bag)


def divisor_sum(n):
    factors = []
    for p in SMALL_PRIMES:
        if p * p > n:
            break
        while n % p == 0:
            factors.append(p)
            n //= p
        if n == 1:
            break
    if n > 1:
        # A leftover below 97^2 with no small factor is prime; collect()
        # would also find that, but the direct append skips Miller-Rabin.
        if n < 9409:
            factors.append(n)
        else:
            collect(n, factors)
    factors.sort()
    total = 1
    i = 0
    while i < len(factors):
        p = factors[i]
        term = power = 1
        while i < len(factors) and factors[i] == p:
            power *= p
            term += power
            i += 1
        total *= term
    return total


name = next(f for f in listdir("/input") if f.endswith(".in"))
with open("/input/" + name, "rb") as fh:
    numbers = list(map(int, fh.read().split()))
count = numbers[0] if numbers else 0
cache = {}
answers = []
for value in numbers[1:1 + count]:
    hit = cache.get(value)
    if hit is None:
        hit = cache[value] = str(divisor_sum(value))
    answers.append(hit)
with open("/output/" + name[:-3] + ".out", "w") as fh:
    fh.write("\n".join(answers) + ("\n" if answers else ""))
