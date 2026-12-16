"""Finite checks of central branch isolation, the resultant, and the last digit."""

from itertools import product
from math import prod

from flint import fmpz_mod_poly_ctx

from verify_central_bernoulli_next_digit import (
    base_circular_value,
    residue_pth_root,
    samples,
)
from verify_second_case_depth_four_lift import small_prime, unit_root
from verify_shared_ratio_third_phases import inverse_teichmuller_weights


def lift_root(root, value, exponent, ell, precision):
    for level in range(1, precision):
        low = ell**level
        error = (value - pow(root, exponent, low * ell)) % (low * ell)
        assert error % low == 0
        derivative = exponent * pow(root, exponent - 1, ell) % ell
        root += low * ((error // low) * pow(derivative, -1, ell) % ell)
    assert pow(root, exponent, ell**precision) == value % ell**precision
    return root


def symmetric_selector(y, p, modulus):
    half = (p - 1) // 2
    return pow(p, -1, modulus) * sum(pow(y, j, modulus) for j in range(-half, half + 1)) % modulus


def check_fixed_selector(p, ell, weight, zeta, xi_two, y, a, j):
    modulus = ell ** (weight + 1)
    central = symmetric_selector(y, p, modulus)
    assert central == 1
    phase_checks = 0
    for i in range(p):
        y_phase = y * pow(zeta, -i, modulus) % modulus
        selector = symmetric_selector(y_phase, p, modulus)
        assert selector % ell == int(i == 0)
        factors = []
        for b in range(p):
            a_phase = a * pow(zeta, -b, modulus) % modulus
            numerator = (a_phase - pow(selector, p * p, modulus)) % modulus
            assert (numerator % ell == 0) == (i == 0 and b == 0)
            factors.append(numerator * pow(1 + a_phase, -1, modulus) % modulus)
            phase_checks += 1
        quotient = (pow(a, p, modulus) - pow(selector, p**3, modulus)) * (
            pow(pow(a, p, modulus) + 1, -1, modulus)
        ) % modulus
        assert prod(factors) % modulus == quotient
        if i == 0:
            assert quotient % ell**weight == 0 and quotient != 0
        else:
            assert quotient % ell == pow(2, -1, ell)
    assert (a - pow(central, p * p, modulus)) % modulus == j
    zeta_residue = zeta % ell
    for t, i in product(range(2, p), range(p)):
        y_other = pow(xi_two, 1 - pow(t, -1, p * p), ell) * pow(zeta_residue, -i, ell) % ell
        assert symmetric_selector(y_other, p, ell) != 0
        phase_checks += 1
    return phase_checks


def check_selected_branch(p, r, sample, weight):
    ell, primary, xi_two, zeta, epsilon, coefficients = sample
    precision = weight + 1
    modulus = ell**precision
    xi_lift = lift_root(xi_two, 1, p * p, ell, precision)
    zeta_lift = pow(xi_lift, p, modulus)
    epsilon_lift = base_circular_value(zeta_lift, modulus, p, coefficients)
    theta_residue = residue_pth_root(epsilon, primary, ell, p, r)
    theta = lift_root(theta_residue, epsilon_lift, p, ell, precision)

    x = ell**weight
    u_power = (x - zeta_lift) * pow(1 + x, -1, modulus) % modulus
    u = lift_root(-xi_two % ell, u_power, p, ell, precision)
    half = (p - 1) // 2
    g_power = (-1) ** (1 + half) * pow((x - zeta_lift) * (1 + x), half, modulus)
    for t, coefficient in enumerate(coefficients[1:], start=2):
        zeta_t = pow(zeta_lift, t, modulus)
        ratio = (zeta_t - zeta_lift) * pow(1 - zeta_t, -1, modulus) % modulus
        g_power = g_power * pow(ratio, coefficient - 1, modulus) % modulus
    g = lift_root(theta_residue, g_power, p, ell, precision)
    j = (g * pow(theta, -1, modulus) - 1) % modulus
    v = (1 + u * pow(xi_lift, -1, modulus)) % modulus
    j_lead = half * pow(p, -1, ell) * (1 - pow(zeta, -1, ell)) % ell
    v_lead = (1 + zeta) * pow(p * zeta, -1, ell) % ell
    assert j == x * j_lead and v == x * v_lead

    original_phases = [(pow(zeta, -b, ell) - 1, 1 - pow(zeta, -a, ell))
                       for a, b in product(range(p), repeat=2)]
    other_positive_phases = [
        (1 - pow(xi_two, 1 - pow(t, -1, p * p), ell) * pow(zeta, -a, ell)) % ell
        for t, coefficient in enumerate(coefficients[1:], start=2) if coefficient > 1
        for a in range(p)
    ]
    assert all(other_positive_phases)
    forbidden = {0, -j_lead * pow(v_lead, -1, ell) % ell}
    forbidden.update(-j0 * pow(v0, -1, ell) % ell
                     for j0, v0 in original_phases if j0 and v0)
    forbidden.update(pow(v0, -1, ell) for v0 in other_positive_phases)
    assert len(forbidden) <= 2 * p * p - 4 * p + 3 < ell
    k = next(residue for residue in range(ell) if residue not in forbidden)
    assert sum((j0 + k * v0) % ell == 0 for j0, v0 in original_phases) == 1
    assert all((-1 + k * v0) % ell for v0 in other_positive_phases)
    denominator = (1 + g * pow(theta, -1, modulus)) % modulus
    quotient = (j + k * v) * pow(denominator, -1, modulus) % modulus
    assert quotient % x == 0 and quotient != 0
    fixed_checks = check_fixed_selector(
        p, ell, weight, zeta_lift, xi_two, (1 - v) % modulus,
        g * pow(theta, -1, modulus) % modulus, j,
    )
    return len(original_phases) + len(other_positive_phases), fixed_checks


def check_resultant_reduction(p):
    polynomial = fmpz_mod_poly_ctx(p)
    z = polynomial([0, 1])
    e = p - 1
    modulus = z**e - 2
    f = next(power for power in range(1, p) if pow(2, power, p) == 1)
    order = p**f - 1
    coefficients = inverse_teichmuller_weights(p, precision=3)
    coefficients = [coefficients[0]] + [
        order * (coefficient * pow(order, -1, p**3) % p**3)
        for coefficient in coefficients[1:-1]
    ] + [coefficients[-1]]
    assert z.pow_mod(p, modulus) == 2 * z
    assert z.pow_mod(p**f, modulus) == z
    beta = [(1 - t - 2 * z) * pow(t, -1, p) for t in range(1, p)]
    assert all(value.gcd(modulus) == 1 for value in beta)
    factor = (2 * z - 1) * (2 * z).inverse_mod(modulus)
    reduced = factor * prod(
        value.pow_mod(coefficient % order, modulus)
        for value, coefficient in zip(beta, coefficients)
    ) % modulus
    assert (2 * reduced * (1 - z) - (2 * z - 1)) % modulus == 0
    assert (2 * reduced - 1).gcd(modulus) == 1


def check_last_digit(p):
    coefficients = inverse_teichmuller_weights(p, precision=3)
    for k in range(2, 100000, 2):
        if k % p == 0:
            continue
        ell = 1 + k * p**3
        if not small_prime(ell):
            continue
        xi_three = unit_root(ell, p**3, p)
        zeta = pow(xi_three, p * p, ell)
        epsilon = base_circular_value(zeta, ell, p, coefficients)
        if pow(p * (1 - zeta), (ell - 1) // p, ell) != 1:
            continue
        last_digit = pow(epsilon, k, ell)
        if last_digit == 1 or pow(last_digit, p, ell) != 1:
            continue
        theta = residue_pth_root(epsilon, xi_three, ell, p, 3)
        for phase in range(p):
            root = theta * pow(zeta, phase, ell) % ell
            assert pow(root, (ell - 1) // (p * p), ell) == last_digit
        return ell
    raise AssertionError(f"No last-digit sample for p={p}")


def check_conductors(p):
    smaller = p - 2
    larger = p - 1
    circle_break = smaller + p * (larger - smaller)
    first_break = circle_break + p * (p * p - 2 - circle_break)
    last_relative_break = circle_break + p * (p**3 - 2 - circle_break)
    second_break, remainder = divmod(last_relative_break - first_break, p)
    assert remainder == 0
    second_break += first_break

    e = p - 1
    first_conductor = first_break + 1
    second_conductor = second_break + 1
    assert (first_conductor, second_conductor) == (e * p * p - e * e, 2 * e * p * p - e * e)
    assert e * first_conductor + p * e * second_conductor == (
        p * e * first_conductor + e * (last_relative_break + 1)
    )
    assert 2 * p < e * e


def main():
    branch_checks = 0
    fixed_checks = 0
    precision_checks = 0
    for p, r in product((5, 7, 11), (2, 3)):
        for sample, weight in product(samples(p, r, count=3), (1, 2, 3)):
            checked, fixed = check_selected_branch(p, r, sample, weight)
            branch_checks += checked
            fixed_checks += fixed
            precision_checks += 1
    resultant_checks = (5, 7, 11, 13, 17, 19, 23, 29, 31)
    for p in resultant_checks:
        check_resultant_reduction(p)
    last_digits = [check_last_digit(p) for p in (5, 7, 11)]
    conductor_primes = (*resultant_checks, 37, 101, 691)
    for p in conductor_primes:
        check_conductors(p)
    print(f"Branch residues: {branch_checks}; fixed-selector residues: {fixed_checks}; "
          f"exact valuations per construction: {precision_checks}; "
          f"resultant reductions: {len(resultant_checks)}; last-digit primes: {last_digits}; "
          f"conductor arithmetic: {len(conductor_primes)}")


if __name__ == "__main__":
    main()
