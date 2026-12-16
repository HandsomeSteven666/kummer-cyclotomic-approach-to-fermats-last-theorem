"""Finite checks of oriented root residues and the finite-place realization lemma."""

from itertools import count, product
from math import prod

from sympy import isprime, primitive_root


def interpolate(points, values, modulus):
    """Newton interpolation on unit-separated residues, returning power coefficients."""
    polynomial = [0] * len(points)
    basis = [1]
    for x, target in zip(points, values):
        delta = (target - evaluate(polynomial, x, modulus)) % modulus
        scalar = delta * pow(evaluate(basis, x, modulus), -1, modulus)
        for i, coefficient in enumerate(basis):
            polynomial[i] = (polynomial[i] + scalar * coefficient) % modulus
        basis = [((basis[i - 1] if i else 0) - x * (basis[i] if i < len(basis) else 0))
                 % modulus for i in range(len(basis) + 1)]
    return polynomial


def evaluate(polynomial, x, modulus):
    result = 0
    for coefficient in reversed(polynomial):
        result = (result * x + coefficient) % modulus
    return result


def lift_polynomials(rows, moduli):
    """One global integer polynomial realizing every local polynomial."""
    total = prod(moduli)
    selectors = [total // m * pow(total // m, -1, m) for m in moduli]
    return [sum(c * r for c, r in zip(selectors, column)) % total
            for column in zip(*rows)]


def row_at(base, s, p):
    g = (p - 1) // 2
    inverse = pow(s, -1, p)
    row = []
    for family in (base[:g], base[g:]):
        for j in range(1, g + 1):
            index = s * j % p
            value = family[index - 1] if index <= g else -family[p - index - 1]
            row.append(value * inverse % p)
    return tuple(row)


def rank(rows, p):
    pivots = {}
    for row in rows:
        v = list(row)
        for i in range(len(v)):
            if v[i] % p == 0:
                continue
            if i not in pivots:
                inv = pow(v[i], -1, p)
                pivots[i] = [inv * x % p for x in v]
                break
            coefficient = v[i] % p
            v = [(x - coefficient * y) % p for x, y in zip(v, pivots[i])]
    return len(pivots)


def build_and_check(p):
    n, g = p - 1, (p - 1) // 2
    primes = []
    for k in count(1):
        ell = 1 + k * p**2
        if isprime(ell):
            primes.append(ell)
        if len(primes) == n + 1:
            break
    precision = 2 * p + 4
    data, local_polynomials = [], [[], []]
    for place, ell in enumerate(primes):
        modulus = ell**precision
        exponent = pow(p, -1, ell**(precision - 1))
        zeta = pow(int(primitive_root(ell)), (ell - 1) // p * ell**(precision - 1), modulus)
        roots = [pow(zeta, j, modulus) for j in range(1, p)]
        a, b = ell**2, 1
        c = -zeta * pow(1 + pow(a, p, modulus), exponent, modulus) % modulus
        assert (a**p + b**p + c**p) % modulus == 0 and (b + c) % ell
        prescribed = tuple(int(place == j + 1) for j in range(n))
        for family, v in enumerate((b, c)):
            targets = [1] * n
            for j in range(1, g + 1):
                root = roots[j - 1]
                unit = (v + a * pow(root, -1, modulus)) * pow(v + a * root, -1, modulus) % modulus
                phase = prescribed[family * g + j - 1]
                targets[j - 1] = pow(unit, exponent, modulus) * pow(zeta, phase, modulus) % modulus
            local_polynomials[family].append(interpolate(roots, targets, modulus))
        data.append((ell, modulus, a, b, c, zeta, prescribed))

    polys = [lift_polynomials(rows, [d[1] for d in data]) for rows in local_polynomials]
    checked = 0
    for ell, modulus, a, b, c, zeta, prescribed in data:
        for s in range(1, p):
            actual = []
            logs = {pow(zeta, s * j, ell): j for j in range(p)}
            for poly, v in zip(polys, (b, c)):
                for j in range(1, g + 1):
                    x = pow(zeta, s * j, modulus)
                    xbar = pow(x, -1, modulus)
                    root = evaluate(poly, x, modulus) * pow(evaluate(poly, xbar, modulus), -1, modulus)
                    unit = (v + a * xbar) * pow(v + a * x, -1, modulus) % modulus
                    assert pow(root, p, modulus) == unit
                    actual.append(logs[root % ell])
                    checked += 1
            assert tuple(actual) == row_at(prescribed, s, p)
            assert tuple(actual) == row_at(prescribed, p - s, p)
    assert rank([d[-1] for d in data], p) == n
    return len(primes), checked


def check_quotient():
    p = 5
    vectors = list(product(range(p), repeat=4))
    kernels = [(1, 2, 0, 0), (0, 0, 1, 2)]
    dot = lambda a, b: sum(x * y for x, y in zip(a, b)) % p
    subspace = [x for x in vectors if not any(dot(x, h) for h in kernels)]
    cases = 0
    for first in [(0, 0, 0, 0), (1, 0, 0, 1), (1, 2, 2, 4)]:
        for second in [(2, 1, 4, 0), (1, 0, 0, 1), (3, 1, 3, 1)]:
            for k in range(1, p):
                rows = [row_at(base, s, p) for base in (first, second) for s in range(1, k + 1)]
                records = {tuple(dot(x, row) for row in kernels + rows) for x in vectors}
                restrictions = [[dot(x, row) for x in subspace] for row in rows]
                assert len(records) == p**(rank(kernels, p) + rank(restrictions, p))
                assert rank(restrictions, p) <= k * (1 + int(first != second))
                cases += 1
    return cases


def check_common_layer():
    """Compute residue degrees by multiplicative order and test each full ideal fibre."""
    cases = 0
    for p in (3, 5, 7, 11):
        for depth in (2, 3, 4):
            ell = next(1 + k * p**depth for k in count(1)
                       if k % p and isprime(1 + k * p**depth))
            digit = (ell - 1) // p**depth % p
            zeta = pow(int(primitive_root(ell)), (ell - 1) // p, ell)
            for d in (2, 3, 4, 5):
                order, value = 1, ell % p**d
                while value != 1:
                    value = value * ell % p**d
                    order += 1
                assert order == p**max(0, d - depth)
                exponent_mod_p = (pow(ell, order, p**(d + 1)) - 1) // p**d
                fibres = p**(d - 1) // order
                for phase in range(p):
                    symbol = pow(zeta, phase * exponent_mod_p, ell)
                    expected = 1 if d < depth else pow(zeta, digit * phase, ell)
                    assert symbol == expected and pow(symbol, fibres, ell) == 1
                    cases += 1
    return cases


def check_inertia_intersection():
    """Compare the actual finite subgroup intersection with the predicted restrictions."""
    cases = 0
    for p, d in ((3, 2), (3, 3), (5, 2)):
        modulus, top = p**d, p**(d - 1)
        basis = ((1, 0, 1), (0, 1, 2), (0, 0, p))
        def restriction(coefficients):
            return tuple(sum(a * b for a, b in zip(coefficients, vector)) % modulus
                         for vector in basis)
        phase_space = {(top * x, top * y, 0) for x, y in product(range(p), repeat=2)}
        for first, second in product(range(d + 1), repeat=2):
            depths = (first, first, second)
            coefficients = [range(0, modulus, p**h) for h in depths]
            inertia = {restriction(row) for row in product(*coefficients)}
            top_digits = [range(0, modulus, top) if h < d else (0,) for h in depths]
            expected = {restriction(row) for row in product(*top_digits)}
            assert inertia & phase_space == expected
            cases += 1
    return cases


if __name__ == "__main__":
    for prime in (5, 7, 11):
        places, checks = build_and_check(prime)
        print(f"p={prime}: {places} distinct primes, affine rank {prime-1}, {checks} root congruences")
    print("Exact phase quotient cardinalities:", check_quotient())
    print("Frobenius digits and extended ideal fibres:", check_common_layer())
    print("Tame inertia intersections:", check_inertia_intersection())
