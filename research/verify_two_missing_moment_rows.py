"""Exact maximal minors for the two missing odd moment rows."""

from math import factorial

import sympy as sp


def check_pattern(orders, omitted, first_polynomial, second_polynomial, primes):
    u, v, x = sp.symbols("u v x")
    # Coefficients of X^k in the basis 1, X, X^2 modulo X^3+uX-v.
    powers = [(1, 0, 0)]
    for _ in range(max(orders)):
        a, b, c = powers[-1]
        powers.append((v * c, a - u * c, b))
    width = max(orders) + 1
    matrix = sp.Matrix([
        [(-1)**(k-h) * powers[k-h][i] * sp.Rational(1, factorial(k-h))
         if h <= k else 0 for h in range(width)]
        for k in orders for i in range(3)
    ])
    for skip, polynomial in zip(omitted, (first_polynomial, second_polynomial)):
        rows = [i for i in range(matrix.rows) if i != skip]
        determinant = matrix.extract(rows, range(width)).det(method="domain-ge")
        expected = polynomial.subs(x, u**3 / v**2)
        ratio = sp.factor(determinant / expected)
        coefficient, exponent = ratio.as_coeff_exponent(v)
        assert coefficient.is_Rational and coefficient != 0 and exponent.is_integer
        primes_in_scalar = sp.factorint(abs(int(coefficient.p * coefficient.q)))
        assert all(p <= 19 for p in primes_in_scalar)
        print("omitted", skip, "normalized factor", ratio)
    factors = sp.factorint(abs(sp.resultant(first_polynomial, second_polynomial, x)))
    assert factors == primes
    print("resultant", factors)


if __name__ == "__main__":
    x = sp.Symbol("x")
    check_pattern(
        (5, 7, 9, 11, 13), (14, 0),
        1168*x**2 + 40716*x + 280665,
        151216*x**3 + 5654772*x**2 + 52428951*x + 98513415,
        {2: 14, 3: 28, 5: 3, 7: 3, 11: 2},
    )
    check_pattern(
        (3, 7, 9, 11, 13), (14, 1),
        94*x + 2457,
        252667*x**2 + 8753400*x + 60368490,
        {3: 11, 7: 1, 11: 2, 13: 1, 19: 1},
    )
