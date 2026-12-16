"""Exact checks for cuspidal phases and the low-degree plane Wronskians."""

from math import comb

from sympy import ff, Matrix, Poly, QQ, Rational, Symbol


def check_wronskian(exponent, degree):
    t = Symbol("t")
    labels = [
        (i, j) for i in range(degree + 1) for j in range(degree - i + 1)
    ]
    size = len(labels)
    columns = []
    for i, j in labels:
        column = []
        for derivative in range(size):
            # Use Leibniz's formula as a check independent of the recurrence.
            column.append(
                sum(
                    comb(derivative, k)
                    * ff(Rational(i, exponent), k)
                    * ff(Rational(j, exponent), derivative - k)
                    * (-t) ** (derivative - k)
                    * (1 - t) ** k
                    for k in range(derivative + 1)
                ).expand()
            )
        columns.append(column)

    determinant = Poly(Matrix(columns).T.det(method="domain-ge"), t, domain=QQ)
    boundary_order = comb(degree + 2, 3)
    boundary = Poly(t**boundary_order * (1 - t)**boundary_order, t, domain=QQ)
    residual = determinant.exquo(boundary)
    residual_degree = degree * (degree - 1) * (degree + 1) * (degree + 2) // 8
    assert determinant.degree() == comb(size, 2) - boundary_order
    assert residual.degree() == residual_degree
    assert residual.eval(0) != 0 and residual.eval(1) != 0
    assert Poly(residual.as_expr().subs(t, 1 - t), t, domain=QQ).monic() == (
        residual.monic()
    )
    reciprocal = Poly.from_list(
        list(reversed(residual.all_coeffs())), t, domain=QQ
    )
    assert reciprocal.monic() == residual.monic()
    if degree == 2:
        expected = Poly((t + 1) * (t - 2) * (2 * t - 1), t, domain=QQ)
        assert residual.monic() == expected.monic()


def check_phase(exponent, prime):
    zeta = next(root for root in range(2, prime) if pow(root, exponent, prime) == 1)
    x_coordinate, y_coordinate = 2, -3
    x_tangents = {0: 4, 2: -6}
    y_tangents = {1: 5, 3: -2}
    assert x_coordinate + sum(x_tangents.values()) == 0
    assert y_coordinate + sum(y_tangents.values()) == 0
    values = []
    for label in range(exponent):
        x, y, z = -pow(zeta, label, prime) % prime, 1, 0
        assert (pow(x, exponent, prime) + pow(y, exponent, prime)) % prime == 0
        value = pow(x, x_coordinate, prime) * pow(y, y_coordinate, prime)
        for index, order in x_tangents.items():
            value *= pow((y + pow(zeta, index, prime) * z) % prime, order, prime)
        for index, order in y_tangents.items():
            value *= pow((z + pow(zeta, index, prime) * x) % prime, order, prime)
        values.append(value % prime)
    assert values == [
        values[0] * pow(zeta, label * (x_coordinate - y_coordinate), prime) % prime
        for label in range(exponent)
    ]
    return len(values)


def check_interpolation_boundary():
    t = Symbol("t")
    m = Poly(t**2 - 1, t, modulus=5)
    n = Poly(-t**2 - 1, t, modulus=5)
    product = m * n * (m - n)
    assert not product.is_zero
    assert all(product.eval(label) % 5 == 0 for label in range(5))


def main():
    cases = ((7, 29), (11, 23), (37, 149))
    for exponent, _ in cases:
        for degree in (2, 3):
            check_wronskian(exponent, degree)
    phases = sum(check_phase(exponent, prime) for exponent, prime in cases)
    check_interpolation_boundary()
    print(f"6 exact Wronskians, {phases} cuspidal phases, and the p=5 boundary verified")


if __name__ == "__main__":
    main()
