"""Exact checks for the character-weighted class tower of a proper subfield."""

from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt


def check_windows():
    parameter_sets = (
        (12, 0, Fraction(1, 4), Fraction(23, 24), Fraction(-58, 1000)),
        (14, 1, Fraction(6, 25), Fraction(29, 30), Fraction(-46, 10000)),
    )
    for length, missing, c, z, bound in parameter_sets:
        odd_weights = range(1, 2 * length, 2)
        candidate_sums = [
            sum(z**u for u in odd_weights if u not in holes)
            for holes in combinations(odd_weights, missing)
        ]
        least_sum = z * (1 - z ** (2 * length)) / (1 - z * z) - missing * z
        assert min(candidate_sums) == least_sum
        envelope = 1 - c * (1 - c**2) * least_sum + c**2 * z**2 / (1 - z**2)
        assert envelope < bound
        for degree in (2 * length, 2 * length + 6, 4 * length):
            actual_units = sum(c**2 * z**u for u in range(2, degree, 2))
            split_relation = c**2 * z**degree
            assert actual_units + split_relation < c**2 * z**2 / (1 - z**2)
        print(f"length {length}, missing {missing}: {envelope} < {bound}")


def check_words():
    # Enumerate all distinct pairs (parity cost, integer weight) of words.
    checked = 0
    for degree in range(4, 28, 2):
        letters = {(1 if u % 2 else 2, u) for u in range(1, degree)}
        words = letters
        for _ in range(2, 7):
            words = {(a + b, i + j) for a, i in words for b, j in letters}
            for exponent, total in words:
                char = total % degree
                assert exponent >= (3 if char % 2 else 2)
                assert total >= (char or degree)
                checked += 1
    print(f"{checked} distinct degree, length, and word-weight cases")


def check_subfields():
    assert [s for s in range(3, 306, 2) if 23 * s <= 305] == list(range(3, 14, 2))
    assert [s for s in range(3, 5050, 2) if 27 * s <= 5049] == list(range(3, 188, 2))
    checked = 0
    for p in range(29, 2000, 2):
        if any(p % d == 0 for d in range(2, isqrt(p) + 1)):
            continue
        for s in range(3, p, 2):
            if (p - 1) % s:
                continue
            degree = (p - 1) // s
            assert degree % 2 == 0
            for m in (min(305, p - 2), min(5049, p - 2)):
                weights = [k for k in range(3, m + 1, 2) if k % s == 0]
                assert len(weights) == (m // s + 1) // 2
                assert [k // s for k in weights] == list(range(1, 2 * len(weights), 2))
                assert all(k // s < degree for k in weights)
                checked += 1
    print(f"{checked} prime, divisor, and window combinations")


def check_two_ends():
    z, c = Fraction(69, 70), Fraction(4, 25)
    active = sum(z**u for u in range(1, 84, 2)) / 2
    assert active == z * (1 - z**84) / (2 * (1 - z**2))
    value = 1 - c * (1 - c**2) * active + c**2 * z**2 / (1 - z**2)
    assert value < Fraction(-23, 1000)
    for degree in range(4, 82, 2):
        units = [a for a in range(1, degree) if gcd(a, degree) == 1]
        for u in range(1, degree, 2):
            order = degree // gcd(u, degree)
            block = [j for j in range(degree) if gcd(j, degree) == degree // order]
            orbit = sorted(a * u % degree for a in units)
            assert orbit == sorted(block * (len(units) // len(block)))
    print(f"42 paired weights: {float(value):.10f} < -0.023 (verified exactly)")


if __name__ == "__main__":
    check_windows()
    check_words()
    check_subfields()
    check_two_ends()
