"""Cubic residue exponents, incidence counts, and rational resolvent factors."""

from collections import Counter
from itertools import product
from math import prod

from sympy import Poly, Symbol, factor_list, isprime, primitive_root


def cubic_log(prime, unit):
    assert isprime(prime) and prime % 3 == 1 and unit % prime
    generator = pow(int(primitive_root(prime)), (prime - 1) // 3, prime)
    residue = pow(unit, (prime - 1) // 3, prime)
    return [1, generator, generator**2 % prime].index(residue)


def equations(triple, exponents):
    a, z, u, x, b, v = triple
    i, j, k = exponents
    return ((j*a - k*x) % 3, (k*z - i*b) % 3, (i*u - j*v) % 3)


def check_prime_example(primes, expected):
    i, j, k = primes
    oriented_pairs = ((i, j), (j, k), (k, i), (i, k), (j, i), (k, j))
    values = tuple(cubic_log(ell, unit) for ell, unit in oriented_pairs)
    assert values == expected
    assert (prod(values[:3]) % 3, prod(values[3:]) % 3) == (1, 2)
    rows = [equations(values, t) for t in product((1, 2), repeat=3)]
    assert all(any(row[i] == 0 for row in rows) for i in range(3))
    assert (0, 0, 0) not in rows
    print(f"{primes}: {values}, no simultaneous exponent triple")


def check_density_counts():
    for a, b in product((1, 2), repeat=2):
        counts = Counter()
        for x, z, u, v in product(range(3), repeat=4):
            values = (a, z, u, x, b, v)
            solutions = [t for t in product((1, 2), repeat=3)
                         if equations(values, t) == (0, 0, 0)]
            compatible = bool(x and z and (a*z*u - b*x*v) % 3 == 0)
            assert bool(solutions) == compatible
            assert len(solutions) == (2 if compatible else 0)
            counts["compatible" if solutions else "excluded"] += 1
            if all(values) and not solutions:
                counts["nonzero_excluded"] += 1
        assert counts == Counter(compatible=12, excluded=69, nonzero_excluded=8)
    print("For each nonzero oriented pair: 12 compatible and 69 excluded out of 81")


def check_resolvents():
    # In Q(cuberoot(2)), eps=(1+cuberoot(2))^3/3 has polynomial
    # T^3-3T^2-3T-1. Only the unit and its displayed identity are needed.
    X = Symbol("X")
    for m, degrees in ((3, [3, 6]), (5, [9])):
        polynomial = X**9 - 3*m*X**6 - 3*m*m*X**3 - m**3
        _, factors = factor_list(polynomial, X)
        assert sorted(Poly(f, X).degree() for f, n in factors for _ in range(n)) == degrees
        if m == 3:
            assert Poly(polynomial, X).rem(Poly((X-1)**3 - 2, X)).is_zero
    print("Rational resolvent factors verified for degrees (3,6) and (9)")


if __name__ == "__main__":
    check_prime_example((7, 31, 67), (1, 2, 2, 1, 1, 2))
    check_prime_example((31, 67, 73), (2, 1, 2, 2, 2, 2))
    check_density_counts()
    check_resolvents()
