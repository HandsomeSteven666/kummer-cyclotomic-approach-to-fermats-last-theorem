"""Certify the absence of fourth-power support over every F_p with p > r."""

from math import comb, factorial, gcd
from random import Random

from flint import fmpz_mat


def coefficient_rows(degree):
    # Store one coefficient from each pair b, r-b.  The central one is zero.
    exponents = list(range(4, (degree + 1) // 2, 4))
    rows = []
    for index in range(1, degree // 2 + 1):
        ordinary = []
        weighted = []
        for exponent in exponents:
            other = degree - exponent
            left = comb(degree - index, exponent) - comb(index, exponent)
            right = comb(degree - index, other) - comb(index, other)
            correction = int(index == exponent) - int(index == other)
            ordinary.append(left - right + (-1) ** index * correction)
            weighted.append((1 << exponent) * left - (1 << other) * right)
        rows.append(ordinary)
        if index % 4:
            rows.append(weighted)
    return exponents, rows


def certify(degree):
    exponents, rows = coefficient_rows(degree)
    size = len(exponents)
    if not size:
        return 0
    choices = Random(degree)
    small_factors = factorial(degree)
    common = 0
    # The seed chooses candidates only.  The exact gcd is the certificate.
    for step in range(1, 41):
        selected = choices.sample(rows, size)
        determinant = int(fmpz_mat(selected).det())
        common = gcd(common, determinant)
        if not common:
            continue
        divisor = gcd(common, small_factors)
        while divisor > 1:
            common //= divisor
            divisor = gcd(common, small_factors)
        if common == 1:
            return step
    raise ArithmeticError(f"degree {degree} has no certificate in the selected minors")


if __name__ == "__main__":
    degrees = range(4, 513, 4)
    lengths = [certify(degree) for degree in degrees]
    print(f"Certified {len(lengths)} degrees up to {degrees[-1]}.")
    print(f"Maximum minors tried in one degree: {max(lengths)}.")
