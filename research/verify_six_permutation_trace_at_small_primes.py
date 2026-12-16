"""Exact Hasse jet test for the divisor of the six-point trace over F_q."""

from collections import Counter
from functools import lru_cache
from math import factorial, isqrt, prod


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def diagonal_weight_one(p, m):
    """Compute the side radical's weight-one character at a=b modulo q."""
    q = m * p - 1
    assert is_prime(p) and is_prime(q) and m % p and q > 3
    d = next(k for k in range(2, q) if pow(k, (q - 1) // 2, q) == q - 1)

    def multiply(x, y):
        a, b = x
        c, e = y
        return ((a * c + d * b * e) % q, (a * e + b * c) % q)

    def power(x, n):
        result = (1, 0)
        while n:
            if n % 2:
                result = multiply(result, x)
            x = multiply(x, x)
            n //= 2
        return result

    exponent = (q * q - 1) // p
    for j in range(q):
        root = power((j, 1), exponent)
        if root != (1, 0):
            break
    assert root != (1, 0) and power(root, p) == (1, 0)
    t = pow(-2, pow(p, -1, q - 1), q)
    root_power = (1, 0)
    product = (1, 0)
    logarithms = {(1, 0): 0}
    for i in range(1, p):
        root_power = multiply(root_power, root)
        logarithms[root_power] = i
        a, b = root_power
        factor = ((1 + t * a) % q, t * b % q)
        product = multiply(product, power(factor, pow(i, -1, p)))
    assert len(logarithms) == p
    return d, root, t, logarithms[power(product, exponent)]


def partition_rank_bound(p, m, characteristic):
    """Count fixed-weight partitions with part multiplicities < characteristic."""
    weight = (p - 1) // (2 * m)
    counts = [1] + [0] * weight
    for part in range(1, weight + 1):
        for degree in range(part, weight + 1):
            counts[degree] += counts[degree - part]
        excluded = characteristic * part
        for degree in range(weight, excluded - 1, -1):
            counts[degree] -= counts[degree - excluded]
    rank = 0
    while p ** rank < counts[weight]:
        rank += 1
    return weight, counts[weight], rank


def check_uniform_partition_bounds():
    """Verify the finite starting intervals and the common volume bound."""
    coefficients = [1] + [0] * 186
    for part in range(1, len(coefficients)):
        if part % 5:
            for degree in range(part, len(coefficients)):
                coefficients[degree] += coefficients[degree - part]
    for power, start, minimum in ((1, 12, 8), (2, 83, 3107007)):
        gaps = [3**power * coefficients[n] - ((n + 1)**2 + 3)**power
                for n in range(start, 187)]
        assert min(gaps) == minimum
    parts = [2, 3, 4, 6, 7, 8, 9, 11, 12, 13, 14]
    assert 9 * 187**11 > factorial(11) * prod(parts) * (188**2 + 3)**2


def orbit(t, q):
    inverted = pow(t, -1, q)
    return frozenset(x % q for x in (
        t, 1 - t, inverted, 1 - inverted,
        pow(1 - t, -1, q), 1 - pow(1 - t, -1, q),
    ))


def exponents(p, s, n):
    """Return the cusp valuations (u,v) for a basis of L(n sum Q)."""
    for weight in range(p):
        first_power = -((n + weight) // p)
        second_power = -((n + s * weight) // p)
        last_power = (n - (1 + s) * weight) // p - second_power
        for power in range(first_power, last_power + 1):
            yield weight + p * power, s * weight + p * second_power


@lru_cache(maxsize=15000)
def series(power, scale, length, q):
    coefficients = [1]
    for j in range(1, length):
        coefficients.append(coefficients[-1] * (power + 1 - j)
                            * scale * pow(j, -1, q) % q)
    return coefficients


def jet(t, u, v, length, p, q):
    inv_p = pow(p, -1, q)
    left = series(u * inv_p % q, pow(t, -1, q), length, q)
    right = series(v * inv_p % q, pow(t - 1, -1, q), length, q)
    value = pow(pow(t, u, q) * pow(1 - t, v, q) % q,
                pow(p, -1, q - 1), q)
    return [value * sum(left[j] * right[k - j] for j in range(k + 1)) % q
            for k in range(length)]


def independent(columns, q):
    pivots = {}
    for column in columns:
        for index in sorted(pivots):
            if column[index]:
                scalar = column[index]
                column = [(a - scalar * b) % q
                          for a, b in zip(column, pivots[index])]
        index = next((i for i, value in enumerate(column) if value), None)
        if index is None:
            return False
        inverse = pow(column[index], -1, q)
        pivots[index] = [value * inverse % q for value in column]
    return True


def check(p, m):
    q = m * p - 1
    assert is_prime(p) and is_prime(q) and 6 * m < q
    orbits = sorted({tuple(sorted(orbit(t, q))) for t in range(2, q)})
    assert sum(map(len, orbits)) == q - 2
    exceptional = Counter()
    for s in range(1, p - 1):
        basis = list(exponents(p, s, 2 * m))
        for points in orbits:
            multiplicity = 6 * m // len(points)
            columns = ([coeff for t in points
                        for coeff in jet(t, u, v, multiplicity, p, q)]
                       for u, v in basis)
            if not independent(columns, q):
                exceptional[s] += 1
    hyperelliptic = {1, p - 2, (p - 1) // 2}
    assert all(exceptional[s] == len(orbits) for s in hyperelliptic)
    return len(orbits), {s: count for s, count in sorted(exceptional.items())
                         if s not in hyperelliptic}


if __name__ == "__main__":
    check_uniform_partition_bounds()
    for exponent, multiplier in ((37, 2), (67, 6), (79, 2)):
        count, other = check(exponent, multiplier)
        print(f"p={exponent}, q={exponent*multiplier-1}, orbits={count}, "
              f"nonhyperelliptic exceptions={other}")
    for exponent, multiplier in ((37, 2), (67, 6), (79, 2), (4657, 6)):
        print(exponent, multiplier, diagonal_weight_one(exponent, multiplier))
        print("partition bound", partition_rank_bound(
            exponent, multiplier, exponent * multiplier - 1))
