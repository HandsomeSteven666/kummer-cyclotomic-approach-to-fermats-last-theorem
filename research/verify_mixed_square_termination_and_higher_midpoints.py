"""Check both uniform bounds and dyadic support by integer arithmetic."""

from fractions import Fraction
from math import gcd

from sympy import isprime


def check_archimedean_bounds():
    count = 0
    for prime in (5, 7, 11, 13, 17, 19):
        for x in range(1, 31):
            for y in range(-35, 36):
                if y == 0 or x + y == 0:
                    continue
                product = x * y
                square = (x**prime + y**prime) ** 2
                initial_sum = abs(x + y)
                lower = Fraction(initial_sum**2, 20 * prime)
                upper = 2**prime * prime**2 * initial_sum**2
                for sign in (-1, 1):
                    radicand = square + sign * product**prime
                    assert (lower + sign * product) ** prime <= radicand
                    assert (upper + sign * product) ** prime >= radicand
                count += 2
    return count


def check_exponent_bounds():
    count = 0
    for prime in (5, 7, 11):
        for smaller in range(1, 14):
            for larger in range(smaller + 1, 18):
                if gcd(smaller, larger) != 1:
                    continue
                for exponent in (1, 2, 4, 5, 12):
                    minor = smaller ** (exponent * prime)
                    major_root = larger**exponent
                    radicand = major_root**prime + minor
                    lower = Fraction(minor, 2 * prime * major_root ** (prime - 1))
                    upper = 2 * lower
                    assert (major_root + lower) ** prime < radicand
                    assert radicand < (major_root + upper) ** prime
                    count += 1
    return count


def check_symbolic_support():
    count = 0
    for a in range(2, 33):
        for b in range(1, a):
            if gcd(a, b) != 1:
                continue
            c = -a - b
            norm = a * a + a * b + b * b
            for base, other in ((a * a, b * c), (b * b, c * a), (c * c, a * b)):
                previous = 1
                for r in range(5):
                    power = 4 * 2**r
                    midpoint = base**power + other**power
                    assert gcd(midpoint, 6 * a * b * c * norm * previous) == 1
                    assert (midpoint - 2 * pow(base, power, norm)) % norm == 0
                    previous *= midpoint
                    count += 1
    return count


def check_distinct_witnesses():
    prime, b, c = 5, 4, 3
    # The smaller base 3 has no unitary divisor t with t^5 > 4^4.
    assert 3**prime < 4 ** (prime - 1)
    result = []
    for r, q in enumerate((337, 17, 4338014017, 11969, 337153)):
        exponent = (prime - 1) * 2**r
        radicand = b ** (prime * exponent) + c ** (prime * exponent)
        assert isprime(q) and (q - 1) % (2 * exponent) == 0
        valuation, remainder = 0, radicand
        while remainder % q == 0:
            remainder //= q
            valuation += 1
        assert valuation % prime
        result.append((r, q, valuation))
    assert len({q for _, q, _ in result}) == len(result)
    return result


if __name__ == "__main__":
    print("Strict two-sided sum comparisons:", check_archimedean_bounds())
    print("Finite-exponent inequalities:", check_exponent_bounds())
    print("Dyadic support and norm residues:", check_symbolic_support())
    print("Sample (index, prime, valuation):", check_distinct_witnesses())
