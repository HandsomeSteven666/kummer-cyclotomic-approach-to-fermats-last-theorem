"""Exact polynomial checks for the head Pollaczek minor and its factors."""

from functools import cache
from math import gcd, prod

from flint import fmpz_mat, fmpz_poly


T = fmpz_poly([0, 1])
ONE = fmpz_poly([1])


@cache
def divisors(n):
    return tuple(d for d in range(1, n + 1) if n % d == 0)


@cache
def mobius(n):
    if n == 1:
        return 1
    return -sum(mobius(d) for d in divisors(n) if d < n)


def ramanujan(n, a):
    return sum(d * mobius(n // d) for d in divisors(gcd(n, a)))


def exact_quotient(poly, divisor):
    result, remainder = divmod(poly, divisor)
    assert not remainder
    return result


def polynomial_determinant(matrix):
    work = [row[:] for row in matrix]
    previous, sign = ONE, 1
    for k in range(len(work) - 1):
        pivot = next((r for r in range(k, len(work)) if work[r][k]), None)
        if pivot is None:
            return 0 * T
        if k != pivot:
            work[k], work[pivot] = work[pivot], work[k]
            sign = -sign
        for i in range(k + 1, len(work)):
            for j in range(k + 1, len(work)):
                numerator = work[i][j]*work[k][k] - work[i][k]*work[k][j]
                work[i][j] = exact_quotient(numerator, previous)
        previous = work[k][k]
    return sign * work[-1][-1]


def primitive_entry(b, a):
    cyclotomic = fmpz_poly.cyclotomic(b)
    degree = cyclotomic.degree()
    coefficients = [
        sum(cyclotomic[m] * ramanujan(b, a + m - l - 1)
            for m in range(l + 1, degree + 1))
        for l in range(degree)
    ]
    return fmpz_poly(coefficients)


def check(n):
    units = [j for j in range(1, n) if gcd(j, n) == 1]
    exponents = [[(j*pow(n, -1, b) - 1) % b for j in units] for b in units]
    head = [[T**e for e in row] for row in exponents]
    poly = polynomial_determinant(head)
    degree = sum(b - 1 for b in units)
    assert poly.degree() == degree and poly[degree] == 1
    assert list(poly.coeffs()) == [poly[0]*c for c in reversed(poly.coeffs())]
    primitive = {
        b: [primitive_entry(b, e+1) for e in row]
        for b, row in zip(units, exponents)
    }
    for b, row in zip(units, head):
        for column, entry in enumerate(row):
            restored = sum((primitive[q][column] *
                            exact_quotient(T**b - 1, fmpz_poly.cyclotomic(q))
                            for q in divisors(b)), start=0 * T)
            assert restored == b * entry
    visible = prod((exact_quotient(T**b - 1, fmpz_poly.cyclotomic(b))
                    for b in units), start=ONE)
    reduced = exact_quotient(poly, visible)
    assert abs(reduced[0]) == 1
    for point in (-3, 2, 5):
        mat = fmpz_mat([[entry(point) for entry in primitive[b]] for b in units])
        assert reduced(point)*prod(units) == mat.det()
    if n > 2:
        s = len(units) // 2
        assert poly[0] == (-1)**s
        exact_quotient(poly, (T-1)**(3*s - 2))
        exact_quotient(poly, (T+1)**(s if n % 2 == 0 else 2*s - 2))
    if n == 8:
        residual = fmpz_poly([1, 1, 3, 1, 3, 1, 1])
        assert poly == (T-1)**4 * (T+1)**2 * residual
        assert residual.factor()[1] == [(residual, 1)]
        assert residual.is_cyclotomic() == 0


if __name__ == "__main__":
    for denominator in range(2, 25):
        check(denominator)
    print("Exact polynomial and primitive-row checks passed for 2 <= n <= 24.")
