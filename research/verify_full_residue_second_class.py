"""Exact arithmetic for the power sums and the norm derivative in the full-residue argument."""
from fractions import Fraction
from math import comb


def bernoulli_numbers(limit):
    values = [Fraction(1)]
    for n in range(1, limit + 1):
        values.append(-sum(comb(n + 1, j) * values[j] for j in range(n)) / (n + 1))
    return values


def faulhaber(n, x, numbers):
    return sum(comb(n + 1, j) * numbers[j] * (x + 1) ** (n + 1 - j)
               for j in range(n + 1)) / (n + 1)


def power_sum_checks():
    numbers = bernoulli_numbers(23)
    expected = (1, 1, 7, 809, 1847, 55601, 6921461, 126235201, 8806171927,
                2288629046003, 80348736972167)
    for n, numerator in zip(range(2, 23, 2), expected):
        left = faulhaber(n, Fraction(-1, 3), numbers)
        right = faulhaber(n, Fraction(-2, 3), numbers)
        assert left == -right and abs(left.numerator) == numerator
        denominator = left.denominator
        while denominator % 3 == 0:
            denominator //= 3
        assert denominator == 1
        for p in (59, 61, 67, 71, 73):
            m = p // 3
            rational = left if p % 3 == 1 else right
            assert sum(pow(a, n, p) for a in range(1, m + 1)) % p == (
                rational.numerator * pow(rational.denominator, -1, p) % p
            )


def norm_derivative_checks():
    for p in (5, 7, 11, 13):
        derivative = list(range(p))
        rotated = derivative[-1:] + derivative[:-1]
        assert [x-y for x, y in zip(rotated, derivative)] == [p-1] + [-1]*(p-1)
        for t in range(1, p):
            rotated_t = derivative[-t:] + derivative[:-t]
            assert all((x-y) % p == -t % p for x, y in zip(rotated_t, derivative))


if __name__ == "__main__":
    power_sum_checks()
    norm_derivative_checks()
    print("11 exact Faulhaber pairs, 55 residue sums, and the cyclic norm derivatives passed.")
