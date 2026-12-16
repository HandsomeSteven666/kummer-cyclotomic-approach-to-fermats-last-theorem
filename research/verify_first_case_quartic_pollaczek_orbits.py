"""Enumerate the quartic unit orbits using exact strict disk tests."""

from itertools import product
from math import comb, gcd

from flint import fmpz_poly


def reflect(coefficients):
    """Coefficients of f(1-T), in increasing degree."""
    return tuple(
        (-1)**k * sum(comb(j, k) * coefficients[j] for j in range(k, 5))
        for k in range(5)
    )


def orbit(coefficients):
    known = {coefficients}
    pending = [coefficients]
    while pending:
        current = pending.pop()
        for transformed in (current[::-1], reflect(current)):
            assert transformed[0] == transformed[-1] == 1
            if transformed not in known:
                known.add(transformed)
                pending.append(transformed)
    assert len(known) in (1, 2, 3, 6)
    return frozenset(known)


def in_open_disk(coefficients, numerator, denominator):
    degree = len(coefficients) - 1
    scaled = [c * numerator**j * denominator**(degree-j)
              for j, c in enumerate(coefficients)]
    while len(scaled) > 1:
        first, last = scaled[0], scaled[-1]
        if abs(first) >= abs(last):
            return False
        degree = len(scaled) - 1
        reduced = [last*scaled[j] - first*scaled[degree-j]
                   for j in range(1, degree+1)]
        content = gcd(*reduced)
        scaled = [c // content for c in reduced]
    return True


def quartic_orbits(radius_numerator, radius_denominator):
    retained = set()
    for a, c in product(range(-7, 8), repeat=2):
        coefficients = (1, c, -1-a-c, a, 1)
        if not in_open_disk(coefficients, radius_numerator, radius_denominator):
            continue
        polynomial = fmpz_poly(list(coefficients))
        if polynomial.factor()[1] != [(polynomial, 1)]:
            continue
        row = orbit(coefficients)
        if all(in_open_disk(f, radius_numerator, radius_denominator) for f in row):
            retained.add(row)
    return retained


if __name__ == "__main__":
    representatives = [(1, -1, 0, 0, 1), (1, 0, -1, 0, 1),
                       (1, -3, 5, -3, 1), (1, -1, 1, -1, 1)]
    old = quartic_orbits(2, 1)
    new = quartic_orbits(25, 13)
    assert old == {orbit(f) for f in representatives}
    assert new == {orbit(f) for f in representatives[2:]}
    for f in representatives:
        print(fmpz_poly(list(f)), len(orbit(f)), "polynomials;",
              "passes 25/13 disk" if orbit(f) in new else "excluded by 25/13 disk")
