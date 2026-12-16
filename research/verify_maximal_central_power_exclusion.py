"""Check the unit identity and the local coefficients used in the exclusion."""

from itertools import product
from math import comb, prod

from flint import fmpq

from verify_anchored_rational_norm import log_mod, residue_prime
from verify_second_case_depth_four_lift import principal_pth_root, unit_root
from verify_shared_ratio_third_phases import inverse_teichmuller_weights


def bernoulli_mod(index, p):
    value = fmpq.bernoulli(index)
    return int(value.numerator) * pow(int(value.denominator), -1, p) % p


def unit_vector(p, i, central=True):
    """Accumulate the actual exponents on the real generators indexed by ±t."""
    vector = [0] * ((p - 1) // 2)
    if not central:
        vector[0] = 1
    for t in range(2, p):
        coefficient = pow(t, -i, p)
        vector[min(t - 1, p - t + 1) - 1] += coefficient
        if central:
            vector[min(t, p - t) - 1] -= coefficient
    assert sum(vector) % p == 0
    return [coefficient % p for coefficient in vector]


def unshifted_projection(p, i):
    vector = [0] * ((p - 1) // 2)
    for t in range(1, p):
        vector[min(t, p - t) - 1] += pow(t, -i, p)
    assert sum(vector) % p == 0
    return vector


def check_unit_identity(p):
    epsilon_one = unit_vector(p, 1)
    baseline = unit_vector(p, p - 2)
    three_halves = 3 * pow(2, -1, p) % p
    combined = [three_halves * (first - second) for first, second in zip(epsilon_one, baseline)]
    even_indices = range(2, p - 2, 2)
    bernoulli = {i: bernoulli_mod(i, p) for i in even_indices}
    for i, coefficient in bernoulli.items():
        if coefficient:
            vector = unit_vector(p, i)
            combined = [value + coefficient * (first - second)
                        for value, first, second in zip(combined, vector, baseline)]
    assert [value % p for value in combined] == epsilon_one
    for l in even_indices:
        moment = sum(coefficient * pow(t, l, p)
                     for t, coefficient in enumerate(epsilon_one, start=1))
        expansion = three_halves * l - sum(bernoulli[i] * comb(l, i)
                                            for i in range(2, l, 2))
        assert (moment - l - 1) % p == 0
        assert (expansion - l - 1) % p == 0
    vanishing_coefficients = sum(coefficient == 0 for coefficient in bernoulli.values())
    return len(epsilon_one), len(even_indices), vanishing_coefficients


def check_side_identity(p):
    epsilon_one = unit_vector(p, 1, central=False)
    baseline = unit_vector(p, p - 2, central=False)
    h_plus = [-2] * len(baseline)
    h_plus[0] += p - 1
    assert all((first + second) % p == 0 for first, second in zip(baseline, h_plus))
    three_halves = 3 * pow(2, -1, p)
    combined = [three_halves * (first - second) for first, second in zip(epsilon_one, baseline)]
    inverse_e = pow(p - 1, -1, p)
    for k in range(2, p - 2, 2):
        coefficient = bernoulli_mod(k, p)
        if coefficient:
            shifted = unit_vector(p, k, central=False)
            unshifted = unshifted_projection(p, k)
            combined = [total + coefficient * (first - second + inverse_e * correction)
                        for total, first, second, correction
                        in zip(combined, shifted, baseline, unshifted)]
    assert [coefficient % p for coefficient in combined] == epsilon_one
    return len(epsilon_one)


def check_central_residue(p, r, b):
    ell = residue_prime(p, r, 1)
    zeta = unit_root(ell, p, p)
    lambdas = [1 - pow(zeta, t, ell) for t in range(1, p)]
    ratios = [left * pow(right, -1, ell) % ell for left, right in zip(lambdas, lambdas[1:])]
    conjugate_lambdas = [1 - pow(zeta, -t, ell) for t in range(1, p)]
    conjugate_ratios = [left * pow(right, -1, ell) % ell
                        for left, right in zip(conjugate_lambdas, conjugate_lambdas[1:])]
    beta = [(-zeta * b) * ratio % ell for ratio in ratios]
    one = inverse_teichmuller_weights(p)[1:]
    reference = inverse_teichmuller_weights(p, p - 2)[1:]
    u_one = prod(pow(ratio, d, ell) for ratio, d in zip(ratios, one)) % ell
    normalized = prod(pow(value, d - 1, ell) for value, d in zip(beta, one)) % ell
    assert normalized == -pow(b, 1 - p, ell) * u_one % ell
    checks = 1
    for i in (1, *range(2, p - 2, 2)):
        if i != 1 and bernoulli_mod(i, p) == 0:
            continue
        weights = inverse_teichmuller_weights(p, i)[1:]
        difference = [d - d_ref for d, d_ref in zip(weights, reference)]
        quotient = prod(pow(value, d, ell) for value, d in zip(beta, difference)) % ell
        expected = prod(pow(ratio, d, ell) for ratio, d in zip(ratios, difference)) % ell
        conjugate = prod(pow(ratio, d, ell) for ratio, d in zip(conjugate_ratios, difference)) % ell
        assert quotient == expected == conjugate
        checks += 1
    return checks


def check_side_residue(p, r, c):
    ell = residue_prime(p, r, 1)
    zeta = unit_root(ell, p, p)
    lambdas = [1 - pow(zeta, t, ell) for t in range(1, p)]
    conjugate_lambdas = [1 - pow(zeta, -t, ell) for t in range(1, p)]
    alpha = [(-zeta * c) * lam % ell for lam in lambdas[:-1]]
    weights = inverse_teichmuller_weights(p)
    normalized = prod(pow(value, d - 1, ell) for value, d in zip(alpha, weights[1:])) % ell
    side_unit = lambdas[0] * prod(pow(lam, d, ell)
                                 for lam, d in zip(lambdas[:-1], weights[1:])) % ell
    assert normalized == -pow(c, 1 - p, ell) * side_unit * pow(p, -1, ell) % ell
    checks = 1
    for i in (1, p - 2, *range(2, p - 2, 2)):
        weights = inverse_teichmuller_weights(p, i)
        units = [row[0] * prod(pow(lam, d, ell) for lam, d in zip(row[:-1], weights[1:])) % ell
                 for row in (lambdas, conjugate_lambdas)]
        phase = 0 if i == 1 else 1
        assert units[0] == units[1] * pow(zeta, phase, ell) % ell
        checks += 1
    return checks


def check_v_log(p, h, c_unit):
    a = 1 + p ** (h + 1)
    b = -a + p ** (p * h - 1)
    c = p**h * c_unit
    precision = h + 2
    modulus = p**precision
    root = principal_pth_root(-(b + c), p, precision)
    logarithm = log_mod(pow(root, p - 1, modulus), p, precision)
    expected = (p - 1) * c_unit * pow(b, -1, p) % p
    assert logarithm % p**h == expected * p ** (h - 1)
    assert expected != 0


def main():
    coordinates = 0
    side_coordinates = 0
    moment_checks = 0
    zero_bernoulli = 0
    for p in (5, 7, 11, 13, 17, 19, 37, 59, 67, 101, 103, 131, 157, 233, 691):
        slots, moments, zeros = check_unit_identity(p)
        coordinates += slots
        side_coordinates += check_side_identity(p)
        moment_checks += moments
        zero_bernoulli += zeros
    assert zero_bernoulli
    residues = sum(check_central_residue(p, r, b)
                   for p, r, b in product((5, 7, 11, 13, 17, 37, 59, 67), (2, 3), (1, 2, 3)))
    side_residues = sum(check_side_residue(p, r, c)
                        for p, r, c in product((5, 7, 11, 13, 17, 37, 59, 67), (2, 3), (1, 2, 3)))
    local_logs = 0
    for p, h, c_unit in product((5, 7, 11, 13, 17), (4, 5, 8), (1, 2, 3, 4)):
        check_v_log(p, h, c_unit)
        local_logs += 1
    print(f"Real-unit coordinates: {coordinates}; Bernoulli moments: {moment_checks}; "
          f"vanishing coefficients: {zero_bernoulli}; residue formulas: {residues}; "
          f"local logarithms: {local_logs}")
    print(f"Side real-unit coordinates: {side_coordinates}; side residue checks: {side_residues}")


if __name__ == "__main__":
    main()
