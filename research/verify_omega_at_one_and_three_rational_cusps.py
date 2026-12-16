"""Check the cusp twists, their second digit, and the joint order matrix over finite rings."""

from fractions import Fraction
from itertools import combinations
from sympy import isprime, primitive_root


def split_prime(p):
    ell = 1 + 2 * p**2
    while not isprime(ell):
        ell += 2 * p**2
    return ell


def circle_product(x, xi, p, modulus):
    value = 1
    for i in range(1, p):
        factor = (1 + x * pow(xi, i, modulus)) % modulus
        value = value * pow(factor, pow(i, -1, p), modulus) % modulus
    return value


def ratio(u, v, xi, modulus):
    return (u + xi * v) * pow(u + pow(xi, -1, modulus) * v, -1, modulus) % modulus


def verify(p):
    ell = split_prime(p)
    modulus = ell**2
    g = int(primitive_root(modulus))
    xi2 = pow(g, ell * (ell - 1) // p**2, modulus)
    xi = pow(xi2, p, modulus)
    h = (p - 1) // 2
    assert sum(i * pow(i, -1, p) for i in range(1, p)) % p == p - 1
    product = circle_product(-1, xi, p, modulus)
    assert product**2 % modulus == pow((-1)**h * p, p, modulus) * pow(xi, -1, modulus) % modulus
    assert circle_product(0, xi, p, modulus) == 1

    rows = ((1, 0, 2), (2, 1, 0), (0, 2, 1))
    for cusp, points in enumerate(((0, 1, -1), (-1, 0, 1), (1, -1, 0))):
        a, b, c = points
        values = [ratio(b, c, xi, modulus), ratio(c, a, xi, modulus), ratio(a, b, xi, modulus)]
        assert [v**2 % modulus for v in values] == [pow(xi, 2 * i, modulus) for i in rows[cusp]]
    for u, v in combinations(rows, 2):
        assert any((a-b) % p for a,b in zip(u, v))
    d1 = [b-a for a,b in zip(rows[0], rows[1])]
    d2 = [b-a for a,b in zip(rows[0], rows[2])]
    assert (d1[0] * d2[1] - d1[1] * d2[0]) % p == 3 % p
    assert sum(d1) == sum(d2) == 0

    for basis_twice in ((2, 1, 1), (1, -1, 2)):
        for i in range(3):
            delta = basis_twice[i] * pow(2, -1, p) % p
            root = pow(xi2, delta, modulus)
            assert pow(root, p, modulus) == pow(xi, delta, modulus) != 1
            assert pow(root, p**2, modulus) == 1
    return ell


def check_masses(p):
    for rank, tangents in ((2, 1), (3, 2)):
        degree = p ** (1 + rank + tangents)
        weight = 3 * (p-1)**2 // 2
        average = (p-1) * (rank*weight + p + 1) // 2
        length = p**10
        count = degree * (length + 1 - average)
        assert count < p**16
        assert Fraction(degree * (length+1), count-1) < 1 + Fraction(4, p**7)
        assert Fraction(1, degree) > Fraction(6, p**8)
        assert 5**(p-1) > (20*p**38+1) * 2**(p-1)


if __name__ == "__main__":
    for prime in (5, 7, 11, 13, 19, 37, 43, 59):
        print("finite cusp", prime, verify(prime))
    for prime in (10007, 10067, 11161, 13099):
        check_masses(prime)
        print("joint mass bounds", prime)
