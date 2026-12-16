"""Check the cyclic lift's residue formulas and a single-conductor genus column."""

from itertools import product
from math import comb

from flint import fq_default_ctx
from sympy import primitive_root

from verify_anchored_rational_norm import residue_prime, residue_root, valuation
from verify_central_base_change_lift import calculate_period_logs


def check_inert_digits(p, residue_degree):
    ell = residue_prime(p, 2, residue_degree)
    q = ell**residue_degree
    p2, p3, p4 = p**2, p**3, p**4
    assert valuation(q - 1, p) == 2
    field = fq_default_ctx(ell, residue_degree * p2)
    xi_four = residue_root(field, q**p2, p4, p)
    xi_three = xi_four**p
    zeta = xi_three**p2
    exponent_three = (q**p - 1) // p3
    norm_exponent = (q**p - 1) // (q - 1)
    k = (q - 1) // p2
    e = p - 1
    inv_e = pow(e, -1, p3)
    checked = 0

    phases = (0, 1, p - 1)
    for kappa, carry, higher in product((-e // 2, e // 2), phases, phases):
        artin = (kappa * k) % p + p * carry
        inverse = pow(artin, -1, p2)
        frobenius_minus_one = (pow(q, inverse, p4) - 1) % p4
        rho_index = (artin * pow(exponent_three, -1, p)) % p + p * higher
        rho = xi_four**rho_index
        alpha = rho**p
        z = rho**frobenius_minus_one
        assert alpha ** ((q**p - 1) // p) == zeta**artin
        assert z**norm_exponent == zeta
        alpha_index_two = rho_index * exponent_three % p2
        assert alpha ** ((q**p - 1) // p2) == (xi_three**p)**alpha_index_two
        z_reading = z**exponent_three
        z_index_three = next(i for i in range(p3) if xi_three**i == z_reading)
        assert z_index_three == (p * k * inverse * alpha_index_two) % p3
        for side_weight in (-p - 2, -1, 0, p, 2 * p + 1):
            weight = -2 * kappa * side_weight // e
            before = weight * z_index_three + 2 * p * inv_e * side_weight * alpha_index_two
            after = p * weight * k + 2 * p * inv_e * side_weight * artin
            assert (before - after) % p3 == 0
            checked += 1
    return checked


def check_ramified_column(p):
    p2 = p**2
    weights = (1, -2, p - 1, p + 2)
    phases = (0, 1, p - 1)
    twists = (-p, 0, p)
    checked = 0
    for weight, low, high, carry, twist in product(weights, phases, phases, phases, twists):
        unit_index = low + p * high
        artin_uniformizer = (unit_index + p * carry) % p2
        b = pow(weight, -1, p) + twist
        c = (1 - b * weight) // p
        assert b * weight + p * c == 1
        artin_norm = (artin_uniformizer - b * weight * unit_index) % p2
        assert artin_norm % p == 0
        assert (artin_norm // p - c * low) % p == carry
        checked += 1
    return checked


def check_fixed_lines_mod_p(p):
    checked = 0
    for length in range(1, 2 * p + 1):
        quotient_length = min(length, p - 1)
        moments = [
            sum(k * comb(k, j) for k in range(j, p)) % p
            for j in range(quotient_length)
        ]
        nonzero_indices = [j for j, value in enumerate(moments) if value]
        expected = [quotient_length - 1] if length >= p - 1 else []
        assert nonzero_indices == expected
        actual_fixed_line_survives = length == quotient_length
        assert actual_fixed_line_survives or nonzero_indices
        checked += 1
    return checked


def gauss_unit_genus_value(p, ell):
    """Compute the column using the tame leading terms of projected Gauss sums."""
    assert valuation(ell - 1, p) >= 3
    p2 = p**2
    e = p - 1
    cyclotomic_index = (ell - 1) // p
    xi_two = pow(int(primitive_root(ell)), (ell - 1) // p2, ell)
    assert pow(xi_two, p, ell) != 1
    coefficients = [
        pow(e, -1, p2) * pow(pow(s, p, p2), -1, p2) % p2
        for s in range(1, p)
    ]
    assert sum(s * n for s, n in enumerate(coefficients, 1)) % p2 == 1
    factorial = unit_part = 1
    for s, coefficient in enumerate(coefficients, 1):
        for value in range((s - 1) * cyclotomic_index + 1, s * cyclotomic_index + 1):
            factorial = factorial * value % ell
        unit_part = unit_part * pow(factorial, -p * coefficient, ell) % ell
    reading = pow(unit_part, (ell - 1) // p2, ell)
    unit_index = next(i for i in range(p2) if pow(xi_two, i, ell) == reading)
    assert unit_index % p == 0
    return (-e * (unit_index // p)) % p


def main():
    inert = sum(check_inert_digits(p, degree) for p, degree in product((5, 7), (1, 2)))
    primes = (5, 7, 11, 13)
    ramified = sum(check_ramified_column(p) for p in primes)
    fixed_lines = sum(check_fixed_lines_mod_p(p) for p in primes)
    print(f"{inert} inert cancellation checks, {ramified} ramified digit checks, "
          f"{fixed_lines} fixed-line checks passed")

    for ell, expected in ((251, 4), (21001, 0), (28001, 4)):
        p = 5
        h = gauss_unit_genus_value(p, ell)
        assert h == expected, (ell, h)
        _, rank = calculate_period_logs(p, ell)
        assert (h != 0) == (rank == p - 2)
        print(f"p={p} conductor={ell}: weak genus entry {h}, independent period rank {rank}")


if __name__ == "__main__":
    main()
