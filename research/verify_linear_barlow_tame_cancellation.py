"""Finite checks for oriented tame residues and the linear Barlow norm."""

from itertools import product
from math import prod

from verify_central_bernoulli_next_digit import base_circular_value, samples
from verify_rational_central_dual_phase import symmetric_selector


def check_tame_coordinates(p, sample, j):
    ell, _, xi, zeta, epsilon, weights = sample
    e = p - 1
    order = p * p
    lead = 3
    labels = {t: pow(xi, pow(pow(t, p, order), -1, order), ell) for t in range(1, p)}
    coordinate_maps = {
        t: {
            i: {pow(frame * pow(frame, p * i, ell) % ell, n, ell): n for n in range(order)}
            for i in range(p)
        }
        for t, frame in labels.items()
    }
    norm = 1
    oriented_sum = 0
    extra_base = 1
    extra_oriented = 0
    checked = 0
    for t, coefficient in enumerate(weights, start=1):
        xi_t = labels[t]
        zeta_t = pow(xi_t, p, ell)
        epsilon_t = base_circular_value(zeta_t, ell, p, weights)
        if coefficient < 1:
            unit_values = [pow(2 + t, p, ell)] * p
        elif t == 1:
            unit_values = [epsilon * lead % ell] + [epsilon] * (p - 1)
        else:
            unit_values = []
            for i in range(p):
                frame = xi_t * pow(zeta_t, i, ell) % ell
                y = xi * pow(frame, -1, ell) % ell
                selector = symmetric_selector(y, p, ell)
                assert selector != 0
                unit_values.append(-epsilon_t * pow(selector, p**j, ell) % ell)
            ordinary_index = coordinate_maps[t][0]
            extra_oriented += p * ordinary_index[pow(epsilon_t, (ell - 1) // order, ell)]
            if j == 1:
                unit = (1 - pow(zeta_t, t - 1, ell)) % ell
                extra_base = extra_base * pow(unit, e, ell) % ell
                extra_oriented += p * e * ordinary_index[pow(unit, (ell - 1) // order, ell)]
        norm = norm * prod(unit_values) % ell
        for i, value in enumerate(unit_values):
            oriented_sum += coordinate_maps[t][i][pow(value, (ell - 1) // order, ell)]
            checked += 1

    reference = coordinate_maps[1][0]
    expected = lead * pow(extra_base, p, ell) % ell
    assert reference[pow(norm, (ell - 1) // order, ell)] == (
        reference[pow(expected, (ell - 1) // order, ell)]
    )
    lead_index = reference[pow(lead, (ell - 1) // order, ell)]
    assert oriented_sum % order == (lead_index + extra_oriented) % order

    zeta_sum = 0
    lambda_sum = 0
    plus_sum = 0
    for t, frame in labels.items():
        zeta_t = pow(frame, p, ell)
        table = coordinate_maps[t][0]
        zeta_sum += table[pow(zeta_t, (ell - 1) // order, ell)]
        lambda_sum += table[pow(1 - zeta_t, (ell - 1) // order, ell)]
        plus_sum += table[pow(1 + zeta_t, (ell - 1) // order, ell)]
    assert (2 * lambda_sum - zeta_sum) % order == 0
    assert (2 * plus_sum - zeta_sum) % order == 0
    return checked


def check_centered_norm(p, h, d, c_unit):
    s = 2 * p ** (p * h - 1)
    c = c_unit * p**h
    a, b = d + s // 2, -d + s // 2
    u, v = a + c, b + c
    first, error_first = divmod(a**p + b**p, p * s)
    second, error_second = divmod(u**p + v**p, p * (s + 2 * c))
    assert error_first == error_second == 0
    modulus = p ** (2 * h + 1)
    quotient = second * pow(first, -1, modulus) % modulus
    predicted = (p - 1) * (p - 2) * c * c * pow(6 * d * d, -1, modulus)
    assert (quotient - 1 - predicted) % modulus == 0
    assert quotient % (p ** (2 * h)) == 1 and quotient != 1
    minus_norm, minus_error = divmod(u**p - v**p, u - v)
    assert minus_error == 0
    minus_modulus = p ** (2 * h + 2)
    minus_quotient = minus_norm * pow(first, -1, minus_modulus) % minus_modulus
    minus_predicted = p * (p - 1) * c * c * pow(2 * d * d, -1, minus_modulus)
    assert (minus_quotient - 1 - minus_predicted) % minus_modulus == 0
    assert minus_quotient % (p ** (2 * h + 1)) == 1 and minus_quotient != 1

    sign_ratio = -u * pow(v, -1, modulus) % modulus
    assert (sign_ratio - 1) % p**h == 0
    geometric_sum = sum(pow(sign_ratio, i, p ** (h + 1)) for i in range(p))
    assert geometric_sum % p ** (h + 1) == p


def check_antisymmetry(p, examples):
    checks = 0
    for sample_set in examples:
        primes = [sample[0] for sample in sample_set]
        modulus = p * p
        tables = [
            {pow(xi, i, ell): i for i in range(modulus)}
            for ell, _, xi, _, _, _ in sample_set
        ]
        matrix = [
            [tables[i][pow(other, (ell - 1) // modulus, ell)] if i != j else 0
             for j, other in enumerate(primes)]
            for i, ell in enumerate(primes)
        ]
        for multiplicities in product(range(1, 4), repeat=len(primes)):
            row_terms = [
                sum(w * (matrix[i][j] - matrix[j][i]) for j, w in enumerate(multiplicities))
                for i in range(len(primes))
            ]
            assert sum(w * value for w, value in zip(multiplicities, row_terms)) % modulus == 0
            checks += 1
    return checks


def main():
    residues = 0
    pairings = 0
    for p, r in product((5, 7, 11), (2, 3)):
        examples = list(samples(p, r, count=3))
        for sample, j in product(examples, (1, 2, 3)):
            residues += check_tame_coordinates(p, sample, j)
        pairings += check_antisymmetry(p, (examples,))
    norm_checks = 0
    for p, h, d, c_unit in product((5, 7, 11, 13, 17, 19), (3, 4, 6), (1, 2, 3), (1, 2, 4)):
        check_centered_norm(p, h, d, c_unit)
        norm_checks += 1
    print(f"Tame orbit residues: {residues}; antisymmetric sums: {pairings}; "
          f"pairs of centered norm congruences: {norm_checks}")


if __name__ == "__main__":
    main()
