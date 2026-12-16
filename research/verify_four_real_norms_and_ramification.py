"""Check the finite calculations for the local four-norm theorem."""

from fractions import Fraction
from itertools import permutations
from math import factorial

from sympy import Rational, Symbol, bernoulli, factorint, rem


def check_exceptional_coefficients():
    z = Symbol("z")
    c = [1, z] + [
        -(2 * n - 1) * bernoulli(2 * n) / factorial(2 * n)
        for n in range(2, 7)
    ]
    h = [0]
    for n in range(1, 7):
        convolution = sum(j * h[j] * c[n - j] for j in range(1, n))
        h.append((c[n] - convolution / n).expand())
    assert [v.subs(z, 0) for v in h[2:6]] == [
        Rational(1, 240), Rational(-1, 6048),
        Rational(-1, 345600), Rational(1, 1995840),
    ]
    relation = z**2 - Rational(1, 120)
    expected = {
        3: (-Rational(1, 720), -Rational(1, 6048), 103),
        4: (Rational(1, 6048), Rational(1, 69120), 13),
        6: (Rational(1, 5322240), Rational(773, 47551795200), 8190311),
    }
    for n, (linear, constant, numerator) in expected.items():
        assert rem(h[n], relation, z) == linear * z + constant
        assert abs((constant**2 - linear**2 / 120).p) == numerator
    assert factorint(8190311) == {17: 1, 19: 1, 25357: 1}
    assert 25357 % 8 == 5


def normalized_unit(p, y, degree):
    """Compute raw coefficients in W^2 by directly inverting the sinh square."""
    sinh = [Fraction(1, 4**n * factorial(2 * n + 1)) for n in range(degree + 1)]
    square = [sum(sinh[j] * sinh[n - j] for j in range(n + 1))
              for n in range(degree + 1)]
    inverse = [Fraction(1)]
    for n in range(1, degree + 1):
        inverse.append(-sum(square[j] * inverse[n - j] for j in range(1, n + 1)))
    inverse[1] += y
    return [v.numerator * pow(v.denominator, -1, p) % p for v in inverse]


def logarithm(unit, p):
    logs = [0]
    for n in range(1, len(unit)):
        convolution = sum(j * logs[j] * unit[n - j] for j in range(1, n))
        logs.append((unit[n] - convolution * pow(n, -1, p)) % p)
    return logs


def product_difference(p, coordinates, labels, degree):
    """Cross-multiply the two raw norm ratios without using log moments."""
    a, b = coordinates
    i, j, k, l = labels
    y = a * b * pow((a + b)**2, -1, p) % p
    unit = normalized_unit(p, y, degree)

    def coefficient(u, v, n):
        return sum(unit[d] * unit[n - d] * pow(u, 2 * d, p)
                   * pow(v, 2 * (n - d), p) for d in range(n + 1))

    return [(coefficient(i, l, n) - coefficient(j, k, n)) % p
            for n in range(1, degree + 1)]


def check_all_parameters(p):
    g = (p - 1) // 2
    degree = min(6, g - 1)
    squares = [i * i % p for i in range(1, g + 1)]
    powers = {x: [pow(x, n, p) for n in range(1, degree + 1)] for x in squares}
    parameters = {t * (1 - t) % p for t in range(p)}
    assert len(parameters) == (p + 1) // 2
    exceptions = {}
    for y in sorted(parameters):
        h = logarithm(normalized_unit(p, y, degree), p)[1:]
        used = [n for n, value in enumerate(h) if value]
        signatures = {
            tuple((powers[x][n] - powers[v][n]) % p for n in used)
            for x, v in permutations(squares, 2)
        }
        assert (0,) * len(used) not in signatures
        if len(signatures) != g * (g - 1):
            exceptions[y] = len(signatures)
    assert exceptions == ({9: 48} if p == 17 else {})
    print(f"p={p}: {len(parameters)} parameters, {g * (g - 1)} ordered pairs,"
          f" collisions={exceptions}")


if __name__ == "__main__":
    check_exceptional_coefficients()
    for prime in (7, 11, 13, 17, 19, 103):
        check_all_parameters(prime)
    h17 = logarithm(normalized_unit(17, 9, 7), 17)
    assert [n for n, v in enumerate(h17) if v] == [1, 3, 4, 5, 7]
    assert product_difference(17, (1, 4), (1, 2, 8, 4), 7) == [0] * 7
    sharp = product_difference(113, (1, 32), (18, 1, 15, 44), 6)
    assert sharp[:-1] == [0] * 5 and sharp[-1] != 0
    print(f"p=113: raw even coefficients {sharp}, first degree 12, conductor 102")
