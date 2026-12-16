"""Test the exact quadratic specialization and Teichmüller cancellation at split primes."""

from math import prod
from math import log
from fractions import Fraction
from sympy import bernoulli, isprime, n_order, primitive_root


def split_prime(p, depth):
    multiple = 3 * p**depth
    ell = 1 + multiple
    while not isprime(ell) or (ell - 1) % p**(depth + 1) == 0:
        ell += multiple
    return ell


def character_sum(p):
    k = (p + 1) // 2
    total = sum(a * (1 if pow(a, k - 1, p) == 1 else -1) for a in range(1, p))
    assert total % p == 0 and total % 2 == 1 and 0 < abs(total) < p * p // 2
    b = bernoulli(k) / k
    numerator, denominator = map(int, b.as_numer_denom())
    assert numerator * pow(denominator, -1, p) % p == (total // p) % p
    return total // p


def euler_factor_test(p, k, depth, quadratic):
    ell = split_prime(p, depth)
    modulus = ell * ell
    generator = int(primitive_root(modulus))
    group_order = ell * (ell - 1)
    xi = pow(generator, group_order // p, modulus)
    alpha = pow(generator, group_order // 3, modulus)
    h = (p - 1) // 2
    m = p**depth
    for root in (alpha, pow(alpha, 2, modulus)):
        units = [(1 + root * pow(xi, i, modulus)) % modulus for i in range(1, p)]
        if quadratic:
            plus = prod(unit for i, unit in enumerate(units, 1) if pow(i, h, p) == 1)
            minus = prod(unit for i, unit in enumerate(units, 1) if pow(i, h, p) != 1)
            assert (plus - minus) % modulus == 0
        projection = 1
        for i, unit in enumerate(units, 1):
            coeff = pow(i, (k - 1) * p ** (depth - 1), m)
            projection = projection * pow(unit, coeff, modulus) % modulus
        assert pow(projection, group_order // m, modulus) == 1
    return ell


def check_all_weight_bounds(p):
    order = int(n_order(2, p))
    resonances = sum(pow(2, k - 1, p) == p - 1 for k in range(4, p - 2, 2))
    predicted = (p - 1) // order if order % 4 == 2 else 0
    assert resonances == predicted
    degree = p**3
    length = p**8
    weight = 2 * (p - 1) ** 2
    average = (p - 1) * (2 + weight) // 2
    count = degree * (length + 1 - average)
    assert count < p**11 and 2 * average < length
    assert Fraction(degree * (length + 1), count - 1) < 1 + Fraction(2, p**5)
    assert (5 ** (p - 1)) > (12 * p**25 + 1) * (2 ** (p - 1))
    s = int(((p - 1) * log(2.5, p) - 20) // 5)
    b = (5 * s + 2) // 4
    split_degree = p ** (b + 2)
    length = 256 * p ** (b + 6)
    average = (p - 1) * (2 + b * weight) // 2
    count = split_degree * (length + 1 - average)
    loss_denominator = p ** (b + 3)
    rows = count - ((count + loss_denominator - 1) // loss_denominator)
    assert Fraction(split_degree * (length + 1), rows) < 1 + Fraction(1, 1000 * p ** (b + 2))
    assert 3328 * p ** (4 * b + 13) < p ** (5 * s + 20) // 2
    return order, resonances, p - 5 + resonances


if __name__ == "__main__":
    for p in (11, 19, 43, 59, 67, 83, 107, 131, 139):
        k = (p + 1) // 2
        tests = [euler_factor_test(p, k, depth, True) for depth in (1, 2, 3)]
        print(f"p={p}, k={k}, S/p={character_sum(p)}, split primes={tests}")
    p, k = 43, 8
    assert pow(2, k - 1, p) == p - 1 and k != (p + 1) // 2
    print("Nonquadratic weight", p, k,
          [euler_factor_test(p, k, depth, False) for depth in (1, 2, 3)])
    for p in (10007, 10067, 11161, 13099):
        assert isprime(p)
        print("all weights", p, check_all_weight_bounds(p))
