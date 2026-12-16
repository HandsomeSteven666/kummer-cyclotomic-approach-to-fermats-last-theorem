"""Exact finite-field checks for factorial minors and the three reflection tails."""

from fractions import Fraction
from functools import cache
from itertools import combinations
from math import comb, factorial, prod
from random import Random


def determinant(rows, p):
    matrix = [row.copy() for row in rows]
    value = 1
    for col in range(len(matrix)):
        pivot = next((i for i in range(col, len(matrix)) if matrix[i][col] % p), None)
        if pivot is None:
            return 0
        if pivot != col:
            matrix[col], matrix[pivot] = matrix[pivot], matrix[col]
            value = -value
        entry = matrix[col][col] % p
        value = value * entry % p
        for row in range(col + 1, len(matrix)):
            ratio = matrix[row][col] * pow(entry, -1, p) % p
            for k in range(col + 1, len(matrix)):
                matrix[row][k] = (matrix[row][k] - ratio * matrix[col][k]) % p
    return value % p


def check_minors():
    count = 0
    for p in (7, 13, 29, 61):
        for first in range(1, min(9, p)):
            for size in range(1, min(4, first, p - first) + 1):
                for degrees in combinations(range(first), size):
                    for rate in (1, 2, p - 1):
                        indices = range(first, first + size)
                        matrix = [[pow(rate, n-k, p) * pow(factorial(n-k), -1, p) % p
                                   for k in degrees] for n in indices]
                        numerator = prod(b-a for a, b in combinations(degrees, 2))
                        denominator = prod(factorial(first+size-1-k) for k in degrees)
                        expected = (pow(rate, sum(indices)-sum(degrees), p) * numerator
                                    * pow(denominator, -1, p)) % p
                        assert expected and determinant(matrix, p) == expected
                        count += 1
    return count


@cache
def bernoulli(n):
    if n == 0:
        return Fraction(1)
    return -sum(comb(n+1, k) * bernoulli(k) for k in range(n)) / (n+1)


def reduce_fraction(x, p):
    return x.numerator * pow(x.denominator, -1, p) % p


def exponential_coeff(poly, n, rate, p):
    return sum(c * pow(rate, n-k, p) * pow(factorial(n-k), -1, p)
               for k, c in poly.items() if k <= n) % p


def differentiated(poly, first, constant, p):
    result = {}
    for k, c in poly.items():
        for shift, factor in ((0, constant), (1, first*k), (2, k*(k-1))):
            if k >= shift:
                result[k-shift] = (result.get(k-shift, 0) + c*factor) % p
    return {k: c for k, c in result.items() if c}


def check_reflection(p, w, branch, poly):
    corrected = branch == "central" and w == p-3
    series = {}
    for n in range(0, w-2, 2):
        if branch == "central":
            value = bernoulli(n) / factorial(n)
        else:
            value = 2**(n+2)*(2**(n+2)-1)*bernoulli(n+2) / factorial(n+2)
        series[n] = reduce_fraction(value, p)
    q = {}
    for n in range(0, w-2, 2):
        coefficient = sum(c * series.get(n-k, 0) for k, c in poly.items())
        if corrected:
            coefficient -= pow(factorial(n+1), -1, p)
        if coefficient % p:
            q[n] = coefficient % p
    assert q.get(0, 0) == 1-corrected

    if corrected:
        boundary, rate = w, 1
        a = {0: 1, **{k+2: c for k, c in poly.items()}}
        b = a.copy()
        a.update({k+1: -2*c for k, c in q.items()})
        b.update({k+1: 2*c for k, c in q.items()})
    elif branch == "central":
        boundary, rate = w-1, 1
        a = {**{k+1: c for k, c in poly.items()}, **{k: -2*c for k, c in q.items()}}
        b = {**{k+1: c for k, c in poly.items()}, **{k: 2*c for k, c in q.items()}}
    else:
        boundary, rate = w-1, 2
        a = {**poly, **{k+1: -c for k, c in q.items()}}
        b = {**{k: -c for k, c in poly.items()}, **{k+1: -c for k, c in q.items()}}
    assert a.keys() == b.keys()
    for n in range(boundary):
        lhs = exponential_coeff(a, n, rate, p) + b.get(n, 0)
        if corrected:
            lhs -= (pow(2, n, p)+(-1)**n) * pow(factorial(n), -1, p)
        assert lhs % p == 0

    degrees = sorted(k for k in a if k < boundary)
    gaps = list(zip(degrees, degrees[1:] + [boundary]))
    for j, (left, right) in enumerate(gaps, start=1):
        part_a = {k: c for k, c in a.items() if k <= left}
        part_b = {k: c for k, c in b.items() if k <= left}
        if corrected:
            part_a = differentiated(part_a, 1, -2, p)
            part_b = differentiated(part_b, -1, -2, p)
            assert 0 < len(part_a) <= 3*j-2 and max(part_a) <= left
            assert right-left <= len(part_a)+2
            precision = right-2
        else:
            assert right-left <= j
            precision = right
        assert all((exponential_coeff(part_a, n, rate, p) + part_b.get(n, 0)) % p == 0
                   for n in range(precision))
    return len(gaps)


if __name__ == "__main__":
    rng = Random(8107)
    minors = check_minors()
    count = gaps = corrected_count = 0
    for p in (17, 29, 47):
        for w in range(6, p-2, 2):
            for branch in ("central", "side"):
                for density in (0, 1, 3, 5):
                    poly = {0: 1}
                    for k in range(2, w-2, 2):
                        if rng.randrange(5) < density:
                            poly[k] = rng.randrange(1, p)
                    gaps += check_reflection(p, w, branch, poly)
                    count += 1
                    corrected_count += branch == "central" and w == p-3
    print(f"{minors} factorial minors, {count} reflection identities "
          f"({corrected_count} corrected central), {gaps} successive support gaps verified.")
