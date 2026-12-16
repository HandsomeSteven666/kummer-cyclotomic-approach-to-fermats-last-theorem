"""Check the phase formula, two-pole examples, and a split-prime detector."""

from math import isqrt

from sympy import Poly, QQ, Rational, Symbol, discriminant, isprime, resultant

from verify_restricted_cup_16843 import projected_unit, verify_prime_inputs
from verify_short_odd_state_localization import class_certificate


def check_residue_rows(exponent, prime):
    assert isprime(exponent) and isprime(prime) and (prime - 1) % exponent == 0
    power = (prime - 1) // exponent
    xi = next(
        root
        for base in range(2, prime)
        if (root := pow(base, power, prime)) != 1
    )
    powers = [pow(xi, label, prime) for label in range(exponent)]
    logs = {root: label for label, root in enumerate(powers)}

    def symbol(value):
        return logs[pow(value, power, prime)]

    even_logs = {
        label: (symbol(1 - powers[label]) * 2 - label * power)
        * pow(2, -1, exponent)
        % exponent
        for label in range(1, exponent)
    }
    coeffs = {
        weight: -sum(
            value * pow(label, -weight, exponent)
            for label, value in even_logs.items()
        ) % exponent
        for weight in range(0, exponent - 2, 2)
    }

    def circular_polynomial(label):
        return sum(
            coefficient * pow(label, weight, exponent)
            for weight, coefficient in coeffs.items()
        ) % exponent

    assert all(circular_polynomial(i) == value for i, value in even_logs.items())
    rational_two = symbol(2)
    checked = 0
    for automorphism in sorted({1, 2, exponent - 1}):
        for phase in range(exponent):
            z = -powers[automorphism * phase % exponent]
            constant = automorphism * phase * power * pow(2, -1, exponent)
            for label in range(1, exponent):
                i = automorphism * label % exponent
                shifted = automorphism * (label - phase)
                residue = (z - powers[i]) * pow(1 - powers[i], -1, prime)
                predicted = (
                    constant
                    + circular_polynomial(2 * shifted)
                    - circular_polynomial(shifted)
                    - circular_polynomial(i)
                    + rational_two * (label == phase)
                )
                assert symbol(residue) == predicted % exponent
                checked += 1
    return checked


def quartic_value(x, prime):
    return (4 * pow(x, -2, prime) + 3 * pow(x - 1, -2, prime)) % prime


def check_quartic_witnesses():
    witnesses = [
        (11, 3, 4, 7),
        (13, 6, 10, 0),
        (17, 3, 6, 13),
        (19, 6, 8, 8),
        (23, 4, 8, 14),
        (29, 3, 13, 2),
        (31, 7, 9, 27),
        (37, 9, 11, 23),
        (41, 2, 4, 4),
        (16843, 152, 158, 11364),
        (2124679, 1817, 3342, 15291),
    ]
    for prime, x, y, expected in witnesses:
        assert isprime(prime) and 2 <= x < y < prime
        assert quartic_value(x, prime) == quartic_value(y, prime) == expected
    return len(witnesses)


def check_critical_values(degree, prime):
    s = Symbol("s")
    value = Symbol("v")
    alpha = Rational(1, 2**degree) - 1
    critical_polynomial = Poly(
        resultant(s ** (degree + 1) - alpha, value + (1 - s) ** (degree + 1), s),
        value,
        domain=QQ,
    )
    assert critical_polynomial.degree() == degree + 1
    assert critical_polynomial.LC() == 1
    assert critical_polynomial.eval(0) != 0
    discriminant_value = discriminant(critical_polynomial)
    assert discriminant_value != 0
    assert isprime(prime)
    assert int(discriminant_value.p * discriminant_value.q) % prime != 0

    alpha_residue = (pow(2, -degree, prime) - 1) % prime
    seen = {}
    for x in range(2, prime):
        image = (alpha_residue * pow(x - 1, -degree, prime) - pow(x, -degree, prime)) % prime
        if image in seen:
            return seen[image], x
        seen[image] = x
    raise AssertionError(f"No collision for d={degree} in characteristic {prime}")


def check_large_split_auxiliary():
    exponent, prime, xi = 16843, 1135588747, 114140345
    verify_prime_inputs(exponent)
    relative_class_number = class_certificate(exponent, {exponent - 3})
    assert relative_class_number["relative_class_number_p_valuation"] == 1
    assert all(prime % divisor for divisor in range(2, isqrt(prime) + 1))
    power, remainder = divmod(prime - 1, exponent)
    assert remainder == 0 and power % exponent != 0
    assert xi != 1 and pow(xi, exponent, prime) == 1

    value = projected_unit(exponent, prime, xi, exponent - 3)
    assert value == 1085418631
    assert pow(value, power, prime) == 744824812
    assert 108 * (prime - 1) < (exponent - 2) ** 3
    assert 12 * (prime - 1) < prime * (exponent - 2)

    # Compare the older bound for labels (1, 2) and coefficients (-1, 4).
    assert 324 * (prime - 1) * 9 * 3 >= (exponent - 5) ** 3
    print(f"p={exponent}, ell={prime}: split-prime detector certified")


def main():
    test_fields = ((7, 29), (11, 23), (19, 191), (37, 149), (41, 83))
    rows = sum(check_residue_rows(exponent, prime) for exponent, prime in test_fields)
    witnesses = check_quartic_witnesses()
    degrees = (2, 4, 6, 8)
    for degree in degrees:
        x, y = check_critical_values(degree, prime=1009)
        print(f"d={degree}, p=1009, collision at {x} and {y}")
    print(f"{rows} exact phase readings, {witnesses} quartic witnesses, "
          f"{len(degrees)} critical-value polynomials checked")
    check_large_split_auxiliary()


if __name__ == "__main__":
    main()
