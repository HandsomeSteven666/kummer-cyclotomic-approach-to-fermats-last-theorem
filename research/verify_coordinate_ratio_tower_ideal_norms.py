"""Check finite-field factor degrees and a lifted valuation minor in the ratio towers."""

from sympy import Matrix, Poly, primitive_root, symbols


def valuation(number, prime):
    exponent = 0
    while number % prime == 0:
        number //= prime
        exponent += 1
    return exponent


def check_prime(p, q, levels):
    x = symbols("x")
    residue = -pow(int(primitive_root(q)), (q - 1) // p, q) % q
    depth = valuation(q - 1, p)
    results = []
    for level in levels:
        degree = p**level
        polynomial = Poly(x**degree - residue, x, modulus=q)
        factors = polynomial.factor_list()[1]
        expected = p ** max(0, level + 1 - depth)
        assert all(factor.degree() == expected and power == 1
                   for factor, power in factors)
        assert len(factors) * expected == degree
        results.append((level, len(factors), expected))
    return results


def check_lifted_minor(p, depth):
    weights = list(range(2, p - 2, 2))
    modulus = p**depth
    generator = int(primitive_root(p))
    rows = [pow(generator, index, p) for index in range(len(weights))]
    matrix = Matrix([[pow(i, (k - 1) * p ** (depth - 1), modulus)
                      for k in weights] for i in rows])
    determinant = int(matrix.det()) % p
    assert determinant != 0
    for k in weights:
        lifts = [pow(i, (k - 1) * p ** (depth - 1), modulus)
                 for i in range(1, p)]
        assert sum(lifts) == modulus * (p - 1) // 2
        assert sum(i * value for i, value in enumerate(lifts, start=1)) % p == 0
    return determinant


def check_rational_power_radicand():
    # t = (-16)^5. The real fifth root is rational and 16 has order 25 mod 101.
    x = symbols("x")
    for level in range(1, 5):
        field_degree = 5 ** (level - 1)
        minimal = Poly(x**field_degree + 16, x, modulus=101)
        factors = minimal.factor_list()[1]
        assert [(factor.degree(), power) for factor, power in factors] == [(field_degree, 1)]


if __name__ == "__main__":
    for p, q, levels in ((5, 11, (1, 2, 3)), (5, 101, (1, 2, 3)),
                         (7, 197, (1, 2)), (11, 23, (1, 2))):
        print(p, q, check_prime(p, q, levels))
    for p in (5, 7, 11, 19, 37):
        print("minor", p, [check_lifted_minor(p, depth) for depth in (1, 2, 3)])
    check_rational_power_radicand()
    print("rational fifth-power radicand: all four selected local degrees verified")
