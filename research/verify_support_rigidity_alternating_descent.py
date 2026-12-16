"""Exact checks for the cyclotomic support classification and return maps."""

from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from math import isqrt

from flint import nmod_poly


def split_prime_and_root(p, lower=1000):
    start = (lower + p - 1) // p
    if start % 2:
        start += 1
    multiplier = start
    while True:
        q = p * multiplier + 1
        if all(q % d for d in range(2, isqrt(q) + 1)):
            for a in range(2, q):
                root = pow(a, multiplier, q)
                if root != 1:
                    assert pow(root, p, q) == 1
                    return q, root
        multiplier += 2


def split_divisors(degree, points, q):
    divisors = []
    for multiset in combinations_with_replacement(range(len(points)), degree):
        support = frozenset(multiset)
        polynomial = nmod_poly([1], q)
        for index in multiset:
            x = points[index]
            if x is not None:
                polynomial *= nmod_poly([-x, 1], q)
        values = [
            int(polynomial[degree]) if x is None else int(polynomial(x))
            for x in points
        ]
        divisors.append((support, polynomial, values))
    return divisors


def supported_fiber(polynomial, points, q):
    assert not polynomial.is_zero()
    # Missing leading terms already have their multiplicity over infinity.
    for x in points:
        if x is None:
            continue
        factor = nmod_poly([-x, 1], q)
        while polynomial.degree() > 0 and polynomial(x) == 0:
            polynomial, remainder = divmod(polynomial, factor)
            assert remainder.is_zero()
    return polynomial.degree() == 0


def count_maps(points, q):
    counts = Counter()
    size = len(points)
    for degree in range(1, size - 1):
        divisors = split_divisors(degree, points, q)
        for zeros, numerator, top in divisors:
            for poles, denominator, bottom in divisors:
                if not zeros.isdisjoint(poles):
                    continue
                available = set(range(size)) - zeros - poles
                if not available:
                    continue
                fibers = defaultdict(list)
                for index in available:
                    value = top[index] * pow(bottom[index], -1, q) % q
                    fibers[value].append(index)
                for value, fiber in fibers.items():
                    if len(zeros) + len(poles) + len(fiber) < degree + 2:
                        continue
                    if supported_fiber(numerator - value * denominator, points, q):
                        counts[degree] += 1
    return dict(counts)


def verify_counts(p):
    q, root = split_prime_and_root(p)
    complex_points = [0, None] + [pow(root, i, q) for i in range(p)]
    half = (p - 1) // 2
    real_points = [None] + [
        (2 - pow(root, i, q) - pow(root, -i, q)) % q for i in range(half + 1)
    ]
    assert len(set(complex_points)) == p + 2
    assert len(set(real_points)) == half + 2
    real_count = count_maps(real_points, q)
    complex_count = count_maps(complex_points, q)
    assert real_count == {1: half * (half + 1) * (half + 2)}
    assert complex_count == {
        1: p * (p + 1) * (p + 2),
        2: p * half * (half + 1) * (half + 2),
        p: 6,
    }
    print(f"p={p}, q={q}, zeta={root}: real maps {real_count}, complex maps {complex_count}",
          flush=True)


def verify_return_factor(p):
    q, root = split_prime_and_root(p)
    powers = [pow(root, i, q) for i in range(p)]
    traces = [(powers[i] + powers[-i % p]) % q for i in range(p)]
    checks = 0
    for m in range(p):
        completion = 2 * m % p
        pairs = [
            (i, (2 * m - i) % p) for i in range(1, p)
            if i != completion and i <= (2 * m - i) % p
        ]
        for first, (i, other_i) in enumerate(pairs):
            for j, other_j in pairs[first + 1:]:
                si, sj = traces[(i - m) % p], traces[(j - m) % p]
                multiplier = (si - sj) * pow(traces[m] - si, -1, q) % q
                for z in range(1, 22):
                    if z in powers:
                        continue
                    numerator = (z - powers[i]) * (z - powers[other_i])
                    denominator = (z - powers[j]) * (z - powers[other_j])
                    at_cusp_top = (1 - powers[i]) * (1 - powers[other_i])
                    at_cusp_bottom = (1 - powers[j]) * (1 - powers[other_j])
                    actual = numerator * at_cusp_bottom * pow(denominator * at_cusp_top, -1, q)
                    predicted = multiplier * (z - 1) * (z - powers[completion])
                    assert ((actual - 1) * denominator - predicted) % q == 0
                    checks += 1
    return checks


def sidon_functions(p):
    # f(1)=1 can be imposed by scaling after translating the missing value to 0.
    current = {1: 1}
    used = {1}
    differences = set()
    found = []

    def search(x):
        if x == p:
            found.append(tuple(current[i] for i in range(1, p)))
            return
        for y in range(2, p):
            if y in used:
                continue
            new_differences = set()
            for a, b in current.items():
                new_differences.add(((x - a) % p, (y - b) % p))
                new_differences.add(((a - x) % p, (b - y) % p))
            if len(new_differences) != 2 * len(current) or not differences.isdisjoint(new_differences):
                continue
            used.add(y)
            current[x] = y
            differences.update(new_differences)
            search(x + 1)
            differences.difference_update(new_differences)
            del current[x]
            used.remove(y)

    search(2)
    return found


def verify_sidon_moments(p, coordinates):
    f = (0,) + coordinates
    pair_sums = {(i + j) % p * p + (f[i] + f[j]) % p for i in range(1, p) for j in range(i, p)}
    assert len(pair_sums) == p * (p - 1) // 2
    assert set(f) == set(range(p))
    inverse = {y: x for x, y in enumerate(f)}
    deltas = set()
    for d in range(1, p):
        missing = (f[d] - f[-d]) % p
        differences = {(f[(x + d) % p] - f[x]) % p for x in range(1, p) if x != p - d}
        assert differences == set(range(1, p)) - {missing}
        deltas.add(missing)
        assert (inverse[missing] - inverse[-missing % p]) % p == d
        assert (sum(f[(x + d) % p] * f[x] for x in range(p)) + f[d] * f[-d]) % p == 0
    assert deltas == set(range(1, p))
    coefficients = [0] + [
        -sum(f[x] * pow(x, p - 1 - k, p) for x in range(1, p)) % p
        for k in range(1, p)
    ]
    polynomial = nmod_poly(coefficients, p)
    half = (p - 1) // 2
    assert polynomial.degree() > half
    if polynomial.degree() == half + 1:
        leading = int(polynomial[half + 1])
        sign = (-1)**half
        fixed_ratio = (1 - sign * pow(8, -1, p)) % p
        h = nmod_poly(coefficients[1:], p)
        opposite = nmod_poly([value * (-1)**k for k, value in enumerate(coefficients[1:])], p)
        expected = nmod_poly([-fixed_ratio] + [0] * (p - 2) + [1], p)
        assert h * opposite == sign * leading**2 * expected
        order = next(k for k in range(1, p) if pow(fixed_ratio, k, p) == 1)
        assert order % 2 == 1 and half % order == 0 and order * (order - 1) <= p - 1


def main():
    for p in (5, 7):
        verify_counts(p)
    checks = sum(verify_return_factor(p) for p in (5, 7, 11, 17))
    print(f"quadratic return identity: {checks} finite-field evaluations", flush=True)
    counts = {}
    for p in (5, 7, 11, 13):
        functions = sidon_functions(p)
        counts[p] = len(functions)
        for coordinates in functions:
            verify_sidon_moments(p, coordinates)
        if p == 7:
            assert (1, 2, 5, 4, 6, 3) in functions
    assert counts == {5: 0, 7: 2, 11: 0, 13: 0}
    print(f"normalized partial Sidon graphs: {counts}", flush=True)


if __name__ == "__main__":
    main()
