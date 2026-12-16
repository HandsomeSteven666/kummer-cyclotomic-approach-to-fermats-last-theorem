"""Exact finite-precision checks of the cofactor equations and their local inverse."""

from itertools import permutations
from fractions import Fraction
from math import gcd


def coordinates(p, units, residues, digits):
    values = list(residues)
    place = p
    for _ in range(1, digits):
        modulus = p * place
        total = sum(values)
        errors = [(pow(y, p, modulus) - (y - total) * pow(u, p, modulus)) % modulus
                  for y, u in zip(values, units)]
        assert all(error % place == 0 for error in errors)
        scaled = [error // place for error in errors]
        shift = -sum(scaled) * pow(2, -1, p)
        values = [y + place * ((d + shift) % p) for y, d in zip(values, scaled)]
        place = modulus
    assert all((pow(y, p, place) - (y - sum(values)) * pow(u, p, place)) % place == 0
               for y, u in zip(values, units))
    return values


def verify(p, residues, k, b1, b2):
    digits = k + 6
    modulus = p**digits
    lifts = [pow(w, p**(digits - 1), modulus) for w in residues]
    assert sum(lifts) % modulus == 0
    units = [1 + p**k * b1, 1 + p**k * b2, 1]
    for t in range(k, digits - 2):
        values = coordinates(p, units, residues, digits)
        defect = sum(pow(y, p, modulus) for y in values) % modulus
        assert defect % p**(t + 2) == 0
        digit = -2 * (defect // p**(t + 2)) * pow(lifts[2], -1, p) % p
        units[2] += digit * p**t
    values = coordinates(p, units, residues, digits)
    assert sum(pow(y, p, modulus) for y in values) % modulus == 0
    assert sum(w * ((u - 1) // p**k) for w, u in zip(lifts, units)) % p**2 == 0
    return (units[2] - 1) // p**k % p**2


def verify_tower(p, x, y, level):
    # Evaluate the two rational tame contributions before division by p**level.
    scale = p**level
    modulus = scale**2
    u = scale // p
    numerator = (pow(x, scale, modulus) + pow(y, scale, modulus)) % modulus
    denominator = (pow(x, u, modulus) + pow(y, u, modulus)) % modulus
    norm = numerator * pow(denominator, -1, modulus) % modulus
    difference = (pow(x, u * (p - 1), modulus) - norm) % modulus
    assert difference % scale == 0

    # Independently expand log(x**(p-1)/y**(p-1)) as a rational series.
    log_modulus = p**(level + 1)
    z = (pow(x, p - 1, log_modulus) * pow(y, 1 - p, log_modulus) - 1) % log_modulus
    assert z % p**2 == 0
    logarithm = sum(Fraction((-1)**(j - 1) * z**j, j) for j in range(1, level + 2))
    digit = logarithm.numerator * pow(logarithm.denominator, -1, log_modulus) % log_modulus
    weight_x, weight_y = (pow(a, scale, scale) for a in (x, y))
    predicted = weight_y * pow(weight_x + weight_y, -1, scale) * (digit // p)
    assert difference // scale == predicted % scale


if __name__ == "__main__":
    count = 0
    for prime in (7, 13, 19, 31, 37):
        root = next(x for x in range(2, prime) if pow(x, 3, prime) == 1)
        for triple in permutations((1, root, root**2 % prime)):
            for depth in (2, 3, 5):
                for first, second in ((0, 1), (1, prime + 2), (prime, 0)):
                    expected = -(triple[0] * first + triple[1] * second)
                    result = verify(prime, triple, depth, first, second)
                    assert (triple[2] * result - expected) % prime == 0
                    count += 1
    print(f"Checked {count} local inverse lifts and two-digit cancellations.")
    checked = 0
    for prime in (5, 7, 11, 13, 19):
        for a, b in ((1, 2), (1, -2), (-1, 3), (3, 1)):
            for depth in (2, 3, 5):
                x = a**prime * (1 + prime**depth)
                y = b**prime
                if gcd(x, y) != 1 or (x + y) % prime == 0:
                    continue
                for level in range(1, 8):
                    verify_tower(prime, x, y, level)
                    checked += 1
    print(f"Checked {checked} tower norm differences against logarithm series.")
