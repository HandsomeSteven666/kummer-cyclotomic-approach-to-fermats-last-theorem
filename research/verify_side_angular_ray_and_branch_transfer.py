"""Reproduce the angular identities and the two fixed-conductor side tests."""

from itertools import product
from math import comb, prod

from sympy import isprime, nthroot_mod, primitive_root


def check_angular_rows(p):
    fixed = [(-1) ** (p - 2 - s) * comb(p - 2, s) for s in range(p - 1)] + [0]
    assert [value % p for value in fixed] == [(-s - 1) % p for s in range(p)]
    inverse_difference = [fixed[-s % p] for s in range(p)]
    assert [(value + 1) % p for value in inverse_difference] == list(range(p))
    assert [((s + 1) % p - s) % p for s in range(p)] == [1] * p
    for i, j in product(range(p), repeat=2):
        unit_angles = [int(s == i) + 2 * int(s == j) for s in range(p)]
        norm_angle = sum(unit_angles) % p
        principal_angles = [
            sum(((s - t) % p) * unit_angles[t] for t in range(p)) % p
            for s in range(p)
        ]
        assert all(
            (principal_angles[(s + 1) % p] - principal_angles[s]) % p == norm_angle
            for s in range(p)
        )
        assert sum(principal_angles) % p == 0
        assert len({
            (principal_angles[s] + norm_angle * fixed[s]) % p for s in range(p)
        }) == 1
    return p * p


def lift_simple_root(root, polynomial, derivative, q, precision):
    assert polynomial(root) % q == 0
    inverse = pow(derivative(root), -1, q)
    modulus = q
    for _ in range(1, precision):
        digit = -polynomial(root) // modulus * inverse % q
        root += digit * modulus
        modulus *= q
    assert polynomial(root) % modulus == 0
    return root


def check_side_state(p, q, zeta, weight):
    precision = p * weight + 1
    modulus = q**precision
    zeta_lift = lift_simple_root(zeta, lambda x: x**p - 1, lambda x: p * x**(p - 1),
                                 q, precision)
    b = q**weight
    a = lift_simple_root(-zeta % q, lambda x: x**p + 1 + b**p,
                         lambda x: p * x**(p - 1), q, precision)
    assert (a + zeta_lift) % q**(p * weight) == 0
    assert (a + zeta_lift) % modulus != 0
    assert all((a + pow(zeta, label, q)) % q != 0 for label in range(2, p))
    for target in (a + 1, b + 1, p * (a + b)):
        residue = nthroot_mod(target % q, p, q)
        assert residue is not None and residue != 0
        root = lift_simple_root(int(residue), lambda x: x**p - target,
                                lambda x: p * x**(p - 1), q, precision)
        assert pow(root, p, modulus) == target % modulus


def side_symbol(p, conductor, q, zeta, z_conductor):
    assert isprime(q) and (q - 1) % (p**3 * conductor) == 0
    assert zeta != 1 and pow(zeta, p, q) == 1
    assert z_conductor != 1 and pow(z_conductor, conductor, q) == 1
    for value in (p, 1 - zeta, conductor):
        assert pow(value, (q - 1) // p, q) == 1
    generator = int(primitive_root(conductor))
    periods = [1] * p
    index = 1
    for exponent in range(conductor - 1):
        label = exponent % p
        periods[label] = periods[label] * (1 - pow(z_conductor, index, q)) % q
        index = index * generator % conductor
    assert prod(periods) % q == conductor
    unit = prod(pow(period, label, q) for label, period in enumerate(periods)) % q
    power = pow(unit, (q - 1) // p, q)
    symbol = next(j for j in range(p) if pow(zeta, j, q) == power)
    return symbol, unit


def main():
    angles = sum(check_angular_rows(p) for p in (5, 7, 11, 13))
    p, conductor = 5, 21001
    assert isprime(conductor)
    assert pow(p, (conductor - 1) // p, conductor) == 1
    samples = (
        (729784751, 640440230, 506983750, 0, 188869260),
        (4268453251, 3328983027, 3272034138, 1, 252334595),
    )
    for q, zeta, z_conductor, expected_symbol, expected_unit in samples:
        symbol, unit = side_symbol(p, conductor, q, zeta, z_conductor)
        assert (symbol, unit) == (expected_symbol, expected_unit)
        for weight in (1, 2, 3):
            check_side_state(p, q, zeta, weight)
        print(f"q={q}: genus=0, unit={unit}, unit_symbol={symbol}")
    print(f"Verified {angles} angular rows and 6 side states with all three linear powers.")


if __name__ == "__main__":
    main()
