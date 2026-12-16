"""Exact integer checks for the fixed pure cubic field of the coordinate product."""

from itertools import product
from math import gcd, prod

from sympy import Matrix, Symbol, expand, isprime


def norm(n, coefficients):
    a, b, c = coefficients
    matrix = Matrix([[a, n*c, n*b], [b, a, n*c], [c, b, a]])
    check = a**3 + n*b**3 + n*n*c**3 - 3*n*a*b*c
    assert int(matrix.det()) == check
    return check


def insert_y_power(values, coefficient, exponent, n):
    quotient, remainder = divmod(exponent, 3)
    values[remainder] += coefficient * n**quotient


def signed_norms(coords, p, d):
    n = prod(coords)
    h = p**(d-1)
    phi = (p-1)*h
    result = []
    for i, a in enumerate(coords):
        A = a*a
        B = coords[(i+1) % 3] * coords[(i+2) % 3]
        alpha = [0, 0, 0]
        for j in range(p):
            insert_y_power(alpha, a**(phi-h*j), h*j, n)
        beta = [a**p, 0, 0]
        insert_y_power(beta, -1, p, n)
        cyclotomic = sum(A**(phi-h*j) * B**(h*j) for j in range(p))
        v = A**p-B**p
        assert norm(n, alpha) == a**phi * cyclotomic
        assert norm(n, beta) == a**p * v
        assert norm(n, alpha)*v**(phi//p) == cyclotomic*norm(n, beta)**(phi//p)
        result.append(cyclotomic)
    return result


if __name__ == "__main__":
    x, y, z = [Symbol(c) for c in "xyz"]
    assert expand(x*x-y*z-(y*y-x*z)-(x-y)*(x+y+z)) == 0
    for signs in product((-1, 1), repeat=3):
        values = [s*a for s, a in zip(signs, (2, 5, 7))]
        for p, d in ((5, 2), (5, 3), (7, 2)):
            signed_norms(values, p, d)

    # Ordinary zero-sum triple. It meets the residue relation at coordinate
    # primes, but it is not asserted to meet a Fermat equation of exponent 5.
    coords = (2, 5, -7)
    p, d = 5, 2
    values = signed_norms(coords, p, d)
    # The local norm at 7 of a unit in Q(cuberoot(-70)) is a cube mod 7.
    assert pow(2, 2, 7) != 1 and pow(5, 2, 7) != 1
    assert pow(10, 2, 7) != 1  # Norm(-7) is tested after dividing by -70.
    for i, q in enumerate((23251, 101, 1151)):
        assert isprime(q) and q % 25 == 1 and values[i] % q == 0 and values[i] % (q*q)
        assert pow(q, 2, 7) != 1
        assert all(gcd(q, val) == 1 for j, val in enumerate(values) if j != i)
        a = coords[i]
        t = prod(coords)*pow(a, -3, q) % q
        assert pow(t, 25, q) == 1 and pow(t, 5, q) != 1
        eta = pow(t, pow(3, -1, 25), q)
        selected = a*eta % q
        assert pow(selected, 3, q) == prod(coords) % q
        roots = [r for r in range(q) if pow(r, 3, q) == prod(coords) % q]
        marked = [r for r in roots if pow(r*pow(a, -1, q), 25, q) == 1]
        assert marked == [selected]
        print("axis, prime, selected cubic residue:", i+1, q, selected)
    print("Signed cubic norm identities, local obstruction and three marked primes verified.")
