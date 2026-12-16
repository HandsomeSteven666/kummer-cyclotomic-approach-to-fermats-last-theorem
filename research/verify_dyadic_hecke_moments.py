"""Check the four-term identity and the half-point jets on reconstructed rows."""

from math import comb

from verify_one_deep_high_cup_determinants import reconstructed_row
from verify_restricted_cup_16843 import irregular_indices


def verify(prime, index):
    row = reconstructed_row(prime, index)
    degree = index - 2
    coefficients = {
        i - 1: comb(degree, i - 1) * row[(i - 1) // 2] % prime
        for i in range(3, index - 2, 2)
        if row[(i - 1) // 2]
    }
    first = min(coefficients)
    leading = coefficients[first]
    half = pow(2, -1, prime)

    def homogeneous(x, y):
        return sum(c * pow(x, n, prime) * pow(y, degree - n, prime)
                   for n, c in coefficients.items()) % prime

    def jet(order):
        return sum(c * comb(n, order) * pow(half, n - order, prime)
                   for n, c in coefficients.items() if n >= order) % prime

    lam = (1 + pow(2, degree + 1, prime)) % prime
    boundary = pow(2, degree, prime) * homogeneous(half, 1) % prime
    for x in range(prime):
        right = (homogeneous(x, 2) + homogeneous(2 * x, 1)
                 + homogeneous(x - 1, 2) + homogeneous(2 * x, 1 - x)
                 + boundary * (pow(x, degree, prime) - 1))
        assert (lam * homogeneous(x, 1) - right) % prime == 0

    assert first == 2 or 6 * first <= degree
    assert all(jet(j) == 0 for j in range(1, first))
    assert jet(first) == ((pow(2, first + 1, prime) - 1)
                          * (1 - pow(2, first - degree, prime)) * leading) % prime
    assert jet(first + 1) == (-pow(2, 2 * first + 1 - degree, prime)
                              * (degree - first) * leading) % prime
    return first + 1


if __name__ == "__main__":
    for p in (37, 157, 491, 617, 691):
        print(p, [(r, verify(p, r)) for r in irregular_indices(p)])
