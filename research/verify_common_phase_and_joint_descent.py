"""Exact arithmetic for the detector families and the norm-one phase model."""

from itertools import combinations_with_replacement
from math import isqrt

from verify_fifth_layer_functions import irregular_indices
from verify_restricted_cup_16843 import projected_unit
from verify_short_odd_state_localization import class_certificate


def verify_prime(prime):
    assert prime > 1
    assert all(prime % divisor for divisor in range(2, isqrt(prime) + 1))


def verify_detector(exponent, indices, prime, xi, expected):
    verify_prime(prime)
    power, remainder = divmod(prime - 1, exponent)
    assert remainder == 0
    assert xi != 1 and pow(xi, exponent, prime) == 1
    assert 108 * (prime - 1) < exponent**3
    assert 12 * (prime - 1) < prime * exponent

    residues = [
        pow(projected_unit(exponent, prime, xi, weight), power, prime)
        for weight in indices
    ]
    assert residues == expected
    visible = {
        weight for weight, value in zip(indices, residues) if value != 1
    }
    assert min(visible) > (exponent - 1) // 2
    assert all(pow(2, weight, exponent) not in (1, 2) for weight in visible)
    if power % exponent == 0:
        assert 3 * (max(visible) - min(visible)) < exponent - 1
    print(f"p={exponent}, ell={prime}, e={power}, visible={sorted(visible)}")
    return visible, power


def verify_class_number_inputs(exponent, indices):
    verify_prime(exponent)
    assert irregular_indices(exponent) == indices
    relative = class_certificate(exponent, set(indices))
    assert relative["relative_class_number_p_valuation"] == len(indices)


def verify_arithmetic():
    exponent = 353
    indices = [186, 300]
    verify_class_number_inputs(exponent, indices)
    visible, power = verify_detector(
        exponent, indices, 390419, 126905, [21515, 333271]
    )
    assert visible == set(indices) and power % exponent != 0

    exponent = 1217
    indices = [784, 866, 1118]
    verify_class_number_inputs(exponent, indices)
    first, first_power = verify_detector(
        exponent, indices, 5133307, 2078224, [1, 4569806, 4821291]
    )
    second, second_power = verify_detector(
        exponent, indices, 11719711, 3268401, [3414097, 1, 2607552]
    )
    third, third_power = verify_detector(
        exponent, indices, 14810891, 9884489, [3459347, 5260562, 3930566]
    )
    fourth, fourth_power = verify_detector(
        exponent, indices, 15845341, 9509861, [11011529, 7647544, 8487114]
    )
    assert first == {866, 1118} and second == {784, 1118}
    assert first_power % exponent != 0 and second_power % exponent != 0
    assert first | second == set(indices) and first & second == {1118}
    assert third_power == 10 * exponent and third == set(indices)
    assert first | third == set(indices) and first & third == first
    assert pow(2, 1118, exponent) == 809
    assert pow(2, first_power, 5133307) != 1
    assert pow(2, fourth_power, 15845341) == 1
    assert first | fourth == set(indices) and first & fourth == first


def verify_nonconstant_phase_model():
    exponent, prime, xi = 7, 21757, 20748
    verify_prime(prime)
    power = (prime - 1) // exponent
    assert prime - 1 == exponent * power and power % exponent == 0
    assert xi != 1 and pow(xi, exponent, prime) == 1
    logs = {pow(xi, i, prime): i for i in range(exponent)}

    def symbol(value):
        return logs[pow(value, power, prime)]

    labels = range(1, exponent)
    assert symbol(2) == 0
    for i in labels:
        assert symbol(1 - pow(xi, i, prime)) == (4 + 4 * i**2) % exponent

    # Interpolate a lift W=1+p^3 H at all p roots by finite Fourier inversion.
    wanted = [1] * exponent
    for b in range(1, (exponent + 1) // 2):
        wanted[b] = -pow(xi, b**3, prime) % prime
    scale = exponent**3
    normalized = [(value - 1) * pow(scale, -1, prime) for value in wanted]
    coeffs = []
    for degree in range(exponent):
        coeff = sum(
            value * pow(xi, -b * degree, prime)
            for b, value in enumerate(normalized)
        ) * pow(exponent, -1, prime) % prime
        coeffs.append(scale * coeff + (degree == 0))

    def evaluate_w(b):
        return sum(
            coeff * pow(xi, b * degree, prime)
            for degree, coeff in enumerate(coeffs)
        ) % prime

    assert [evaluate_w(b) for b in range(exponent)] == wanted
    columns = {i: [] for i in labels}
    phases = set()
    for b in labels:
        phase = b**2 % exponent
        phases.add(phase)
        z = evaluate_w(b) * pow(evaluate_w(-b), -1, prime) % prime
        assert z == -pow(xi, b * phase, prime) % prime
        for i in labels:
            root = pow(xi, b * i, prime)
            value = symbol((z - root) * pow(1 - root, -1, prime))
            assert value == (b**2 * i**2 + 4 * b**4 * i + 1) % exponent
            columns[i].append(value)

    assert len(phases) == 3
    assert len({tuple(row) for row in columns.values()}) == exponent - 1
    paired = set()
    for i, j in combinations_with_replacement(labels, 2):
        values = tuple(
            (a + b) % exponent for a, b in zip(columns[i], columns[j])
        )
        target = ((i + j) % exponent, values)
        assert target not in paired
        paired.add(target)
    print(f"p={exponent}, ell={prime}: nonconstant phase model verified")


if __name__ == "__main__":
    verify_arithmetic()
    verify_nonconstant_phase_model()
