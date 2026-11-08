"""Check the two support kernels and two actual irregular-index examples."""

import hashlib
import json
from math import comb
from pathlib import Path

from flint import nmod_poly

from teichmuller_depth_scan import is_prime, primitive_root, transform


ROOT = Path(__file__).resolve().parent


def kernels(p, length):
    assert length < p
    inverse_factorials = [1] * (length + 1)
    factorial = 1
    for n in range(1, length + 1):
        factorial = factorial * n % p
    inverse_factorials[length] = pow(factorial, -1, p)
    for n in range(length, 0, -1):
        inverse_factorials[n-1] = n * inverse_factorials[n] % p
    bernoulli = nmod_poly(inverse_factorials[1:], p).inverse_series_trunc(length)
    sinh_over_x = nmod_poly([inverse_factorials[n+1] if n % 2 == 0 else 0
                            for n in range(length)], p)
    cosh = nmod_poly([inverse_factorials[n] if n % 2 == 0 else 0
                     for n in range(length)], p)
    c = sinh_over_x.inverse_series_trunc(length)
    h = (c * cosh).truncate(length)
    for n in range(0, length, 2):
        power = pow(2, n, p)
        assert int(c[n]) == (2-power)*int(bernoulli[n]) % p
        assert int(h[n]) == power*int(bernoulli[n]) % p
    return bernoulli, c, h, inverse_factorials


def check_shift_basis(p):
    _, c, h, inverse_factorials = kernels(p, p-2)
    factorials = [pow(a, -1, p) for a in inverse_factorials]
    count = 0
    for degree in range(2, p-2, 2):
        # D(X)=X^degree-1 and B(X)=(X-1)^degree-1.
        shifted = [(-1)**(degree-j)*comb(degree, j) % p for j in range(degree+1)]
        shifted[0] = 0
        for k in range(2, degree+1, 2):
            indices = range(k-1, degree, 2)
            odd = [factorials[j]*shifted[j] % p for j in indices]
            actual_d = -sum(int(c[j-k+1])*y for j, y in zip(indices, odd)) % p
            actual_b = -sum(int(h[j-k+1])*y for j, y in zip(indices, odd)) % p
            assert actual_d == (factorials[k] if degree == k else 0)
            assert actual_b == factorials[k]*shifted[k] % p
            count += 1
    return count


def polylog_coefficients(p, k):
    g = primitive_root(p)
    order = p - 1
    coefficients = [0] * order
    a = weight = 1
    step = pow(g, -k, p)
    for _ in range(order):
        coefficients[a % order] = weight
        a = a*g % p
        weight = weight*step % p
    assert a == weight == 1
    return g, coefficients


def polynomial_value(coefficients, v, p):
    value = 0
    for coefficient in reversed(coefficients):
        value = (value*v+coefficient) % p
    return value


def polylog_check(p, k, cumulant_target):
    g, coefficients = polylog_coefficients(p, k)
    values = transform(coefficients, g, p)
    a = 1
    matches = []
    checked_values = {v: None for v in (1, 2, 3, p-1)}
    for value in values:
        if a != 1 and value == (a-1)*cumulant_target % p:
            matches.append(a)
        if a in checked_values:
            checked_values[a] = value
        a = a*g % p
    for v, value in checked_values.items():
        assert polynomial_value(coefficients, v, p) == value

    polynomial = nmod_poly(coefficients, p) - nmod_poly([-cumulant_target, cumulant_target], p)
    multiplicative_group = nmod_poly([-1] + [0]*(p-2) + [1], p)
    common = multiplicative_group.gcd(polynomial)
    expected = nmod_poly([-1, 1], p)
    for v in matches:
        expected *= nmod_poly([-v, 1], p)
    assert common == expected
    return sorted(matches), checked_values, [int(a) for a in common.coeffs()]


def actual_example(p, k, s, expected_irregular, expected_propagation, expected_target):
    assert is_prime(p)
    bernoulli, c, h, inverse_factorials = kernels(p, p-2)
    irregular = [j for j in range(2, p-2, 2) if bernoulli[j] == 0]
    assert irregular == expected_irregular
    m = p - k
    cutoff = m+1
    assert [j for j in irregular if 4 <= j <= cutoff] == [s]
    assert k in irregular
    d = m+1-s
    assert d > 0 and c[d] == 0

    # For one low index, any C=0, H nonzero row makes the pointwise rank full
    # if the corresponding plus class component is zero.
    propagating_weights = [s+r-1 for r in range(0, d+1, 2) if c[r] == 0 and h[r] != 0]
    assert propagating_weights == expected_propagation
    regular_witnesses = [weight for weight in propagating_weights if p-weight not in irregular]
    if p == 91367:
        assert regular_witnesses[0] == 16035
    zeros, values, zero_gcd = polylog_check(p, k, 0)
    assert zeros == [p-1] and values[2] != 0
    last_irregular = irregular[-1]
    k0 = p-last_irregular+1
    target = int(bernoulli[k0])*pow(inverse_factorials[k0]*k0, -1, p) % p
    assert k0 not in irregular and target == expected_target
    candidates, samples, target_gcd = polylog_check(p, last_irregular-1, target)
    assert not candidates
    return {"p": p, "k": k, "m": m, "cutoff": cutoff, "low_indices": [s],
            "all_irregular_indices": irregular, "kernel_index": d,
            "odd_inversion_coefficient": int(c[d]), "even_derivative_coefficient": int(h[d]),
            "propagating_weights_under_plus_vanishing": propagating_weights,
            "propagating_weights_with_regular_reflected_index": regular_witnesses,
            "polylog_nonzero_arguments_checked": p-1, "polylog_zeros_except_one": zeros,
            "direct_polylog_values": values, "polylog_zero_gcd": zero_gcd,
            "regular_row_test": {"low_index": last_irregular, "even_index": k0,
                                 "cumulant_target": target, "candidates": candidates,
                                 "direct_polylog_values": samples, "gcd": target_gcd}}


def main():
    basis_checks = {p: check_shift_basis(p) for p in (7, 13, 37, 67, 103)}
    examples = [actual_example(91367, 58720, 11882, [11882, 58720], [16035, 24341, 32647], 29384),
                actual_example(465173, 155058, 155058, [155058], [], 418184)]
    sources = ("FIRST_CASE_SUPPORT_BERNOULLI_KERNEL.md", Path(__file__).name,
               "FIRST_CASE_SUPPORT_TRANSLATION_AND_CLASS_ORDERS.md", "teichmuller_depth_scan.py")
    result = {"basis_coefficient_checks": basis_checks, "actual_examples": examples,
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT/"first_case_support_bernoulli_kernel_checks.json").write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    print(f"Verified {sum(basis_checks.values())} basis coefficients and {len(examples)} actual examples")


if __name__ == "__main__":
    main()
