"""Exact local and numerical checks for the second-case cofactor bounds."""

from fractions import Fraction
from math import gcd


def valuation(n, prime):
    if n == 0:
        raise ValueError("valuation of zero")
    depth = 0
    while n % prime == 0:
        n //= prime
        depth += 1
    return depth


def check_projectors():
    count = 0
    for p in (5, 7, 11, 13, 17, 19):
        for depth in (1, 2, 3, 4):
            modulus = p**depth
            teich = [0] + [pow(i, p ** (depth - 1), modulus) for i in range(1, p)]
            for k in range(2, p - 2, 2):
                weights = [pow(i, k - 1, p) for i in range(1, p)]
                assert sum(weights) == p * (p - 1) // 2
                coefficients = [
                    pow(p - 1, -1, modulus) * pow(teich[i], k - 1, modulus) % modulus
                    for i in range(1, p)
                ]
                assert sum(coefficients) % modulus == 0
                projected = sum(
                    coefficients[i - 1] * pow(teich[i], 1 - k, modulus)
                    for i in range(1, p)
                )
                assert projected % modulus == 1
                for j in range(p):
                    assert sum(
                        coefficients[i - 1] * pow(i, 1 - k, p) * j
                        for i in range(1, p)
                    ) % p == j
                count += 1
    print("regular-character exponent identities checked (including formal weights):", count)


def check_residue_orders():
    local_tests = 0
    split_tests = 0
    for p, primes in ((5, (11, 19, 101, 149, 251, 499)),
                      (7, (13, 29, 97, 197)), (11, (23, 43, 241, 727))):
        for q in primes:
            f = next(i for i in range(1, p) if pow(q, i, p) == 1)
            size = q**f - 1
            for j in range(1, p):
                for depth in range(4):
                    exponent = j * (size // p)
                    is_power = exponent % gcd(size, p**depth) == 0
                    assert is_power == (valuation(q ** (p - 1) - 1, p) >= depth + 1)
                    local_tests += 1
            if f != 1:
                continue
            root = next(i for i in range(2, q) if pow(i, p, q) == 1)
            for depth in range(1, 4):
                lifted = next(
                    root + t * q**depth for t in range(q)
                    if pow(root + t * q**depth, p, q ** (depth + 1)) == 1
                )
                x = lifted + q**depth
                cyclotomic = (x**p - 1) // (x - 1)
                assert valuation(cyclotomic, q) == depth
                root = lifted
                split_tests += 1
    print("cyclic residue tests, and split cyclotomic valuation tests:", local_tests, split_tests)


def check_heights():
    for p in (10000, 10007, 10009, 65537, 2147483869):
        finite_mass_error = Fraction(1, 100)
        lower_w = ((p - 1) * (p - 1 - finite_mass_error) / p**2
                   - 2 * (p - 1 + finite_mass_error) / p**3 - Fraction(1, p**3))
        assert lower_w > 1 - Fraction(21, 10 * p)
        assert Fraction(21, 10) + Fraction(1, 10) == Fraction(11, 5)
        assert Fraction(21, 10) + 2 + Fraction(1, 10) == Fraction(21, 5)
    p = 10000
    assert 5**p > 200 * p**9 * 4**p
    assert 5 * p**9 > 4 * (p + 1)**9  # ratio increases thereafter
    print("height exponents and the lower endpoint for 2^p clipping: passed")


def check_minimal_contact():
    for p in (5, 7, 11, 13, 17):
        m = (p - 1) // 2
        alpha = [Fraction(1)]
        for k in range(1, p + 1):
            alpha.append(alpha[-1] * (Fraction(-1, p) - k + 1) / k)
        system = [
            [alpha[n - j] for j in range(1, m + 1)] + [-alpha[n]]
            for n in range(m + 1, p)
        ]
        for i in range(m):
            j = next(j for j in range(i, m) if system[j][i])
            system[i], system[j] = system[j], system[i]
            pivot = system[i][i]
            system[i] = [value / pivot for value in system[i]]
            for j in range(m):
                if j == i:
                    continue
                coefficient = system[j][i]
                system[j] = [a - coefficient * b for a, b in zip(system[j], system[i])]
        denominator = [Fraction(1)] + [row[-1] for row in system]
        series = [
            sum(denominator[j] * alpha[n - j] for j in range(min(n, m) + 1))
            for n in range(p + 1)
        ]
        assert series[m] and denominator[m] and series[p]
        assert not any(series[m + 1:p])
        degree = 1 + p * m
        assert 2 * degree - 2 == p * (p - 1)
        assert Fraction((p - 1)**2, 2) + 1 > p + 1
        print("p, degree, simple zeros away from the original labels:",
              p, degree, p * (degree - p))


if __name__ == "__main__":
    check_projectors()
    check_residue_orders()
    check_heights()
    check_minimal_contact()
