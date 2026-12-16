"""Compare cyclotomic traces by integer convolution and by local expansion."""

from collections import Counter
from fractions import Fraction
from itertools import permutations
from math import isqrt


def exact_traces(p, j, rows):
    delta = [a - b for a, b in zip(rows[1], rows[j])]
    square = [
        sum(delta[s] * delta[(t - s) % p] for s in range(p))
        for t in range(p)
    ]
    return [
        Fraction(sum(x * square[-s % p] for s, x in enumerate(row)), 16 * p**2)
        for row in rows.values()
    ]


def reduced_traces(p, j):
    g = (p - 1) // 2
    a = pow(j, -2, p) - 1
    c = (j**2 - 1) * pow(240, -1, p)
    d = (1 - j**4) * pow(6048, -1, p)
    return [
        g * (a**2 * k**4 * pow(6048, -1, p)
             + a * c * pow(6, -1, p) - 2 * a * d * pow(k, -2, p)) % p
        for k in range(1, g + 1)
    ]


def verify(p):
    g = (p - 1) // 2
    rows = {}
    for k in range(1, g + 1):
        inv = pow(k, -1, p)
        residues = [s * inv % p for s in range(p)]
        rows[k] = [-r * (p - r) for r in residues]
    for j in range(2, g + 1):
        traces = exact_traces(p, j, rows)
        if p == 7:
            values = {int(7 * b) % p for b in traces}
            assert all((7 * b).denominator == 1 for b in traces)
        else:
            reduced = reduced_traces(p, j)
            assert reduced == [b.numerator * pow(b.denominator, -1, p) % p
                               for b in traces]
            bound = 2 if (1 + j**2) % p == 0 else 3
            assert max(Counter(reduced).values()) <= bound
            values = set(reduced)
        if len(values) <= 3:
            assert len(values) == 3
            assert all((a + c - 2 * b) % p for a, b, c in permutations(values))
    return g * (g - 1)


if __name__ == "__main__":
    primes = [p for p in range(7, 74) if all(p % q for q in range(2, isqrt(p) + 1))]
    count = sum(verify(p) for p in primes)
    print(f"Checked {count} trace entries for {len(primes)} primes from 7 to 73.")
