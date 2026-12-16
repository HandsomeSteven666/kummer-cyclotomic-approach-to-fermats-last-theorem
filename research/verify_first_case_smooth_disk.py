"""Integer disk certificate for the first case, using Suzuki's small prime bases."""
from bisect import bisect_right
from math import gcd, isqrt

import numpy as np
from flint import fmpz
from sympy import primerange


def disk_table(primes, scale, limit):
    # Costs round upward; the series is truncated modulo X^size and Y^size.
    size = (limit**scale).bit_length()
    counts = np.zeros((size, size), dtype=np.uint64)
    counts[0, 0] = 1
    for prime in primes:
        step = (prime**scale - 1).bit_length()
        # Multiply by (1-(XY)^step), then divide by the two geometric factors.
        counts[step:, step:] -= counts[:-step, :-step].copy()
        for start in range(step, size, step):
            stop = min(size, start+step)
            counts[start:stop, :] += counts[start-step:stop-step, :]
        for start in range(step, size, step):
            stop = min(size, start+step)
            counts[:, start:stop] += counts[:, start-step:stop-step]
    # Residues after prefix sums are lower bounds even if a row wrapped modulo 2^64.
    np.cumsum(counts, axis=1, dtype=np.uint64, out=counts)
    upper = [1+int(fmpz((1 << i)-1).root(scale)) for i in range(size)]
    return counts, upper


def disk_bound(table, radius):
    prefix, upper = table
    total = 0
    for i, a in enumerate(upper):
        if a >= radius:
            break
        stop = bisect_right(upper, isqrt(radius*radius-a*a-1))
        if stop:
            total += int(prefix[i, stop-1])
    return 2*total


def small_check():
    primes = (2, 3, 5, 7)
    scale = 8
    table = disk_table(primes, scale, 90)
    data = []
    for n in range(1, 90):
        value, cost = n, 0
        for q in primes:
            while value % q == 0:
                value //= q
                cost += (q**scale-1).bit_length()
        if value == 1 and cost < len(table[1]):
            data.append((n, table[1][cost]))
    for radius in range(3, 90):
        direct = 2*sum(gcd(a, b) == 1 and u*u+v*v < radius*radius
                       for a, u in data for b, v in data)
        assert disk_bound(table, radius) == direct


def main():
    small_check()
    primes = list(primerange(2, 114))
    assert all(pow(2, p-1, p*p) != 1 for p in primes if p > 2)
    limit = 10**21
    table = disk_table(primes, 64, limit)
    radius = 114
    rounds = 0
    while radius < limit:
        count = disk_bound(table, radius)
        assert count > radius
        print(f'{radius} -> {count}', flush=True)
        radius = count
        rounds += 1
    print(f'{rounds} overlapping intervals; all candidate prime exponents through {radius} excluded')
    count = disk_bound(table, limit)
    assert count == 1020217980312334252230
    print(f'{limit} -> {count}')


if __name__ == '__main__':
    main()
