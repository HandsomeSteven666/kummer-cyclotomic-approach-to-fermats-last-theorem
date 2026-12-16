"""Check small cup moments and the fixed even weight differences in the text."""

from math import comb, gcd

from flint import nmod_mat, nmod_poly
from sympy import Poly, factorint, resultant, symbols

from verify_one_deep_high_cup_determinants import reconstructed_row
from verify_restricted_cup_16843 import irregular_indices


def verify_moments(prime):
    indices = irregular_indices(prime)
    rows = []
    first_coordinates = []
    for index in indices:
        cup = reconstructed_row(prime, index)
        degree = index - 2
        coeff = [0] * (degree + 1)
        for i in range(3, index - 2, 2):
            coeff[i - 1] = comb(degree, i - 1) * cup[(i - 1) // 2] % prime
        first = next(n for n, value in enumerate(coeff) if value)
        assert first <= 2 * ((index - 3) // 9)
        first_coordinates.append(first + 1)
        polynomial = nmod_poly(coeff, prime)
        for x in range(prime):
            y = (x + 1) % prime
            mixed = sum(value * pow(x, n, prime) * pow(y, degree - n, prime)
                        for n, value in enumerate(coeff) if value)
            assert (int(polynomial(x)) - int(polynomial(y)) - mixed) % prime == 0
        rows.append(coeff + [0] * (prime - len(coeff)))
    assert nmod_mat(rows, prime).rank() == len(indices)
    return list(zip(indices, first_coordinates))


def exceptional_primes(k):
    t = symbols("t")
    f = Poly(t ** k - 1, t)
    a = Poly((1 + t) ** k - 1, t) % f
    b = Poly((1 - t) ** k - 1, t) % f
    inverse = Poly(t ** (k - 1), t)
    norm_element = (a * a.compose(inverse) + b * b.compose(inverse)) % f
    bound = abs(int(resultant(f, norm_element)))
    assert bound > 0
    for multiplier in (0, 1, -1, 2, -2, 3, 4):
        bound = gcd(bound, int(resultant(f, a + multiplier * b)))
    exceptions = []
    for prime in factorint(bound):
        if prime > k + 1:
            root_degree = f.set_modulus(prime).gcd(a.set_modulus(prime)).gcd(
                b.set_modulus(prime)).degree()
            if root_degree:
                exceptions.append((k, prime, root_degree))
    return exceptions


if __name__ == "__main__":
    for p in (37, 157, 491, 617):
        print(p, verify_moments(p))
    exceptional = [entry for k in range(2, 20, 2) for entry in exceptional_primes(k)]
    assert exceptional == [(14, 29, 4), (18, 37, 4)]
    print("Common-root exceptions:", exceptional)
