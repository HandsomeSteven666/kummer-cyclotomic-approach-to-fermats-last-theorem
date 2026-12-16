"""Exact real inequalities, local p-th roots, and intersections at five."""

from fractions import Fraction
from math import gcd


def valuation(value, prime):
    assert value
    exponent = 0
    while value % prime == 0:
        value //= prime
        exponent += 1
    return exponent


def real_root_floor(value, exponent):
    if value < 0:
        positive = real_root_floor(-value, exponent)
        return -positive if positive**exponent == -value else -positive - 1
    low, high = 0, 1 << ((value.bit_length() + exponent - 1) // exponent)
    while low + 1 < high:
        middle = (low + high) // 2
        if middle**exponent <= value:
            low = middle
        else:
            high = middle
    return high if high**exponent == value else low


def check_order():
    count = 0
    scale = 10000
    for p in (5, 7, 11, 13, 17):
        for x in range(2, 25):
            for y_abs in range(1, x):
                if gcd(x, y_abs) != 1:
                    continue
                for y in (y_abs, -y_abs):
                    t = x * y
                    square = (x**p + y**p) ** 2
                    root_v = real_root_floor((square - t**p) * scale**p, p)
                    root_w = real_root_floor((square + t**p) * scale**p, p)
                    original = scale * (x + y) ** 2
                    new_v, new_w = root_v + scale * t, root_w - scale * t
                    if t > 0:
                        assert new_w + 1 <= new_v and new_v + 1 <= original
                    else:
                        assert original < new_v and new_v + 1 <= new_w
                    count += 1
    return count


def root_at_one(target, p, precision):
    """Recover the unique p-adic root in 1+pZ_p modulo p^precision."""
    root = 1
    for k in range(1, precision):
        modulus = p ** (k + 2)
        gap = (target - pow(root, p, modulus)) % modulus
        assert gap % p ** (k + 1) == 0
        digit = gap // p ** (k + 1)
        root += digit * p**k
    assert (pow(root, p, p ** (precision + 1)) - target) % p ** (precision + 1) == 0
    return root


def residue(rational, modulus):
    return rational.numerator * pow(rational.denominator, -1, modulus) % modulus


def check_wild_depths():
    count = 0
    for p in (5, 7, 11, 13):
        for h in (1, 2, 3):
            precision = 4 * p * h + 3
            modulus = p ** (precision + 1)
            for x in (1, 2):
                for multiplier in (-2, -1, 1, 2):
                    y = -x + multiplier * p ** (p * h - 1)
                    t = x * y
                    k_value = Fraction((x + y) ** 2, t)
                    h_value = Fraction((x**p + y**p) ** 2, t**p)
                    k_mod = residue(k_value, modulus)
                    h_mod = residue(h_value, modulus)
                    assert valuation(k_mod, p) == 2 * p * h - 2
                    positive = root_at_one((1 + h_mod) % modulus, p, precision)
                    negative = root_at_one((1 - h_mod) % modulus, p, precision)
                    denominator_depth = 2 * p * h - 1
                    for numerator in (positive - 1, 1 - negative):
                        assert valuation(numerator - p * k_mod, p) - denominator_depth == 2 * p * h - 2
                    assert valuation(positive + negative - 2, p) - denominator_depth == 2 * p * h - 1
                    count += 1
    return count


def check_support():
    count = 0
    for a in range(1, 71):
        for b in range(1, a):
            if gcd(a, b) != 1:
                continue
            values = (a, b, -a - b)
            norm = a * a + a * b + b * b
            midpoints, differences = [], []
            for i, value in enumerate(values):
                j, k = values[(i + 1) % 3], values[(i + 2) % 3]
                midpoint = value * value + j * k
                assert gcd(midpoint, 6 * a * b * (a + b) * norm) == 1
                if midpoint % 5 == 0:
                    assert valuation(midpoint, 5) == 1
                midpoints.append(midpoint)
                differences.append(j - k)
            for i, midpoint in enumerate(midpoints):
                for j, difference in enumerate(differences):
                    assert gcd(midpoint, difference) in ((1, 5) if i == j else (1,))
            count += 1
    return count


if __name__ == "__main__":
    print("Strict archimedean orders:", check_order())
    print("Wild local Hensel comparisons:", check_wild_depths())
    print("Primitive support triples:", check_support())
