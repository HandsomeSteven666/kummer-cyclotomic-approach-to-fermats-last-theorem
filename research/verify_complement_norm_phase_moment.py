"""Finite checks of the complement resultant, residue phases and norm loss."""

from itertools import product
from math import comb, prod

from flint import fmpq_poly, fmpz_mod_poly_ctx, fq_default_ctx

from verify_rational_central_dual_phase import symmetric_selector
from verify_second_case_depth_four_lift import small_prime, unit_root


def split_prime(p, depth):
    return next(
        1 + k * p**depth for k in range(2, 2000, 2)
        if k % p != 0 and small_prime(1 + k * p**depth)
    )


def check_split_field(p, depth, selector_power):
    ell = split_prime(p, depth)
    xi = unit_root(ell, p * p, p)
    zeta = pow(xi, p, ell)
    poly = fmpz_mod_poly_ctx(ell)
    y_variable = poly([0, 1])
    exponent = p**selector_power
    norm_tests = 0
    phase_tests = 0
    for y in range(2, 17):
        u = pow(y, p, ell)
        if u == 1:
            continue
        roots = [y * pow(zeta, i, ell) % ell for i in range(p)]
        selectors = [symmetric_selector(root, p, ell) for root in roots]
        h_values = [pow(selector, exponent, ell) for selector in selectors]
        selector_norm = pow(1 - u, p - 1, ell) * pow(p, -p, ell) * (
            pow(u, -((p - 1) // 2), ell)
        ) % ell
        assert prod(selectors) % ell == selector_norm
        base_poly = y_variable**p - u
        coefficient = pow((1 - u) * pow(p, -1, ell), exponent, ell)
        u_exponent = exponent // p * ((p - 1) // 2)
        coefficient = coefficient * pow(u, -u_exponent, ell) % ell
        single_power = (1 - y_variable).pow_mod(exponent, base_poly)
        for a in sorted(set(h_values + [1, 2, ell - 1])):
            equation = a * single_power - coefficient
            common = base_poly.gcd(equation)
            active = [root for root, h in zip(roots, h_values) if h == a]
            assert common == prod((y_variable - root for root in active), start=poly(1))
            phase_tests += p
            if a != ell - 1:
                direct = prod((a - h) * pow(a + 1, -1, ell) % ell for h in h_values) % ell
                denominator = pow(a + 1, p, ell) * pow(1 - u, exponent, ell) % ell
                resultant = int(base_poly.resultant(equation))
                assert resultant * pow(denominator, -1, ell) % ell == direct
                norm_tests += 1

    frames = [pow(xi, pow(1 + p, -i, p * p), ell) for i in range(p)]
    indices = [{pow(frame, j, ell): j for j in range(p * p)} for frame in frames]
    group_tests = 0
    for unit in range(2, 17):
        value = pow(unit, (ell - 1) // (p * p), ell)
        weights = [unit ** 2 - 3 * i + (i % 3) * unit for i in range(p)]
        direct = sum(weight * index[value] for weight, index in zip(weights, indices))
        index_at_reference = indices[0][value]
        predicted = sum(weights) * index_at_reference + p * index_at_reference * sum(
            i * weight for i, weight in enumerate(weights)
        )
        assert direct % (p * p) == predicted % (p * p)
        assert sum(i * (weight - unit) for i, weight in enumerate(weights)) % p == sum(
            i * weight for i, weight in enumerate(weights)
        ) % p
        group_tests += 1
    return norm_tests, phase_tests, group_tests


def check_inert_field(p):
    ell = split_prime(p, 1)
    zeta = unit_root(ell, p, p)
    poly = fmpz_mod_poly_ctx(ell)
    x = poly([0, 1])
    field = fq_default_ctx(modulus=x**p - zeta)
    xi = field.gen()
    modulus = p * p
    assert xi**p == field(zeta)
    assert ((ell**p - 1) // (ell - 1)) % modulus == p
    for value in range(1, min(ell, 21)):
        first_symbol = pow(value, (ell - 1) // p, ell)
        index = next(i for i in range(p) if pow(zeta, i, ell) == first_symbol)
        assert field(value) ** ((ell**p - 1) // modulus) == xi ** (p * index)
    return min(ell, 21) - 1


def check_scaled_fibers(p):
    zeta = fmpq_poly([0, 1])
    phi = sum((zeta**j for j in range(p)), start=fmpq_poly(0))
    lam = 1 - zeta
    gcd, inverse, _ = lam.xgcd(phi)
    assert gcd == 1
    coefficient_checks = 0
    for unit in (0, 1, 2, p - 1):
        s = (-zeta + unit * lam ** (p - 1)) % phi
        for j in range(p + 1):
            if j == 0:
                coefficient = (s**p + 1) % phi
            elif j == p:
                coefficient = fmpq_poly(-1)
            else:
                coefficient = (-1) ** j * comb(p, j) * (s ** (p - j) + 1) % phi
            normalized = coefficient * (inverse ** (p - j) % phi) % phi
            at_one = normalized(1)
            residue = int(at_one.numerator) * pow(int(at_one.denominator), -1, p) % p
            assert residue == ({1: 2, p: -1}.get(j, 0) % p)
            coefficient_checks += 1
    return coefficient_checks


def check_denominator_separation(p):
    poly = fmpz_mod_poly_ctx(p)
    w = poly([0, 1])
    modulus = w ** (p - 1) - 2
    betas = [(1 - j - 2 * w) * pow(j, -1, p) for j in range(2, p)]
    product_beta = prod(betas) % modulus
    assert ((2 * w - 1) * product_beta) % modulus == 1
    reduced = -2 * (product_beta * betas[-1]).inverse_mod(modulus) % modulus
    assert (reduced * (1 - w) - (2 * w - 1)) % modulus == 0
    assert (reduced + 1).gcd(modulus) == 1
    at_zero = prod(int(beta(0)) for beta in betas) * int(betas[-1](0)) % p
    assert -2 * pow(at_zero, -1, p) % p == 1


def main():
    norm_tests = phase_tests = split_tests = 0
    for p, depth, selector_power in product((5, 7, 11, 13), (2, 3), (1, 3)):
        norms, phases, moments = check_split_field(p, depth, selector_power)
        norm_tests += norms
        phase_tests += phases
        split_tests += moments
    primes = (5, 7, 11, 13, 17, 19, 23)
    inert_tests = sum(check_inert_field(p) for p in primes)
    coefficient_tests = sum(check_scaled_fibers(p) for p in primes)
    for p in primes:
        check_denominator_separation(p)
    print(f"Resultants: {norm_tests}; phase roots: {phase_tests}; "
          f"split/inert moments: {split_tests}/{inert_tests}; "
          f"scaled coefficients: {coefficient_tests}; denominator reductions: {len(primes)}")


if __name__ == "__main__":
    main()
